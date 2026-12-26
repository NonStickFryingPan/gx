"""Local system resource probe (psutil, Linux cgroups, WSL2, disk, and local binaries)."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import psutil

from gx.paths import GxPaths, get_paths

_GB = 1024**3


@dataclass(frozen=True)
class LocalProbe:
    """Snapshot of local machine compute, memory, disk, and environment."""

    total_ram_gb: float
    available_ram_gb: float
    usable_ram_gb: float
    cgroup_limit_gb: float | None
    cpu_cores: int
    staging_free_gb: float
    output_free_gb: float
    is_wsl2: bool
    slow_mnt_warning: bool
    local_kraken2: str | None
    memory_pressure_avg10: float | None = None
    swap_used_gb: float = 0.0
    swap_total_gb: float = 0.0
    uplink_mbps: float | None = None
    local_metaphlan: str | None = None


_PSI_AVG10_RE = re.compile(r"\bavg10=([0-9]+(?:\.[0-9]+)?)")
_UPLINK_TTL_SECONDS = 86400


def _read_int(path: Path) -> int | None:
    try:
        raw = path.read_text(encoding="utf-8").strip()
        if raw == "max":
            return None
        return int(raw)
    except (OSError, ValueError):
        return None


def _read_cgroup_memory() -> tuple[int | None, int | None]:
    """Return tightest (limit_bytes, available_bytes) from Linux cgroup v2 or v1, if bounded."""
    root = Path("/sys/fs/cgroup")
    cg_dirs: list[Path] = []
    try:
        for line in Path("/proc/self/cgroup").read_text(encoding="utf-8").splitlines():
            if line.startswith("0::"):
                rel = Path(line[3:].strip("/"))
                cur = root / rel if str(rel) != "." else root
                while True:
                    if cur not in cg_dirs:
                        cg_dirs.append(cur)
                    if cur == root or cur.parent == cur:
                        break
                    cur = cur.parent
    except OSError:
        pass
    if root not in cg_dirs:
        cg_dirs.append(root)

    limits_v2: list[tuple[int, int]] = []
    for cg_dir in cg_dirs:
        max_v2 = _read_int(cg_dir / "memory.max")
        cur_v2 = _read_int(cg_dir / "memory.current")
        if max_v2 is not None and cur_v2 is not None and 0 < max_v2 < (1 << 60) and cur_v2 >= 0:
            limits_v2.append((max_v2, max(0, max_v2 - cur_v2)))
    if limits_v2:
        return min(x[0] for x in limits_v2), min(x[1] for x in limits_v2)

    # cgroup v1
    max_v1 = _read_int(Path("/sys/fs/cgroup/memory/memory.limit_in_bytes"))
    cur_v1 = _read_int(Path("/sys/fs/cgroup/memory/memory.usage_in_bytes"))
    if max_v1 is not None and cur_v1 is not None and 0 < max_v1 < (1 << 60) and cur_v1 >= 0:
        return max_v1, max(0, max_v1 - cur_v1)

    return None, None


def _parse_psi_some_avg10(text: str) -> float | None:
    """Extract `some avg10=<float>` from Linux PSI memory.pressure output."""
    for line in text.splitlines():
        if line.startswith("some "):
            m = _PSI_AVG10_RE.search(line)
            if m:
                val = float(m.group(1))
                return round(val, 2) if val >= 0.0 else None
    return None


def _read_memory_pressure_avg10() -> float | None:
    """Read highest Linux cgroup v2 or host PSI memory pressure `some avg10` percentage."""
    candidates: list[Path] = []
    root = Path("/sys/fs/cgroup")
    try:
        for line in Path("/proc/self/cgroup").read_text(encoding="utf-8").splitlines():
            if line.startswith("0::"):
                rel = Path(line[3:].strip("/"))
                cur = root / rel if str(rel) != "." else root
                while True:
                    p = cur / "memory.pressure"
                    if p not in candidates:
                        candidates.append(p)
                    if cur == root or cur.parent == cur:
                        break
                    cur = cur.parent
    except OSError:
        pass
    candidates.append(Path("/proc/pressure/memory"))

    values: list[float] = []
    for path in candidates:
        try:
            val = _parse_psi_some_avg10(path.read_text(encoding="utf-8"))
        except OSError:
            continue
        if val is not None:
            values.append(val)
    return max(values) if values else None


def _read_swap_gb() -> tuple[float, float]:
    """Return (swap_used_gb, swap_total_gb), tolerating restricted OS environments."""
    try:
        sw = psutil.swap_memory()
        return round(sw.used / _GB, 2), round(sw.total / _GB, 2)
    except (OSError, RuntimeError):
        return 0.0, 0.0


def load_cached_uplink_mbps(paths: GxPaths | None = None, *, ttl_seconds: int = _UPLINK_TTL_SECONDS) -> float | None:
    """Read a recent cached client uplink speed (Mbps), returning None when missing or stale."""
    paths = paths or get_paths()
    cache_file = paths.cache_dir / "uplink.json"
    if not cache_file.exists():
        return None
    try:
        data = json.loads(cache_file.read_text(encoding="utf-8"))
        ts = float(data.get("measured_at") or 0)
        mbps = float(data.get("uplink_mbps") or 0)
        if mbps <= 0.0 or (time.time() - ts) > ttl_seconds:
            return None
        return round(mbps, 2)
    except (OSError, ValueError, TypeError):
        return None


def save_cached_uplink_mbps(mbps: float, paths: GxPaths | None = None) -> None:
    """Persist measured client uplink speed (Mbps) atomically in cache_dir."""
    if mbps <= 0.0:
        raise ValueError("uplink_mbps must be positive.")
    paths = paths or get_paths()
    paths.ensure_dirs()
    target = paths.cache_dir / "uplink.json"
    tmp = paths.cache_dir / f".uplink.{os.getpid()}.json"
    tmp.write_text(json.dumps({"uplink_mbps": round(mbps, 2), "measured_at": int(time.time())}) + "\n", encoding="utf-8")
    os.replace(tmp, target)


def measure_uplink_mbps(
    endpoint_url: str,
    *,
    sample_bytes: int = 256 * 1024,
    timeout: float = 5.0,
    paths: GxPaths | None = None,
) -> float | None:
    """Actively estimate HTTP uplink Mbps with a small payload; never call eagerly on offline runs."""
    import requests

    if sample_bytes <= 0:
        return None
    payload = b"0" * sample_bytes
    t0 = time.perf_counter()
    try:
        resp = requests.post(endpoint_url, data=payload, timeout=timeout)
        elapsed = time.perf_counter() - t0
        if resp.status_code >= 500 or elapsed <= 0.0:
            return None
    except requests.RequestException:
        return None
    mbps = round((sample_bytes * 8) / (elapsed * 1_000_000), 2)
    if paths is not None and mbps > 0.0:
        save_cached_uplink_mbps(mbps, paths=paths)
    return mbps if mbps > 0.0 else None


def _detect_wsl2() -> bool:
    try:
        rel = Path("/proc/sys/kernel/osrelease").read_text(encoding="utf-8")
        return "microsoft" in rel.lower()
    except OSError:
        return False


def _detect_cpu_cores() -> int:
    if hasattr(os, "sched_getaffinity"):
        try:
            return max(1, len(os.sched_getaffinity(0)))
        except OSError:
            pass
    return psutil.cpu_count(logical=True) or os.cpu_count() or 1


def _detect_working_binary(name: str) -> str | None:
    path = shutil.which(name)
    if not path:
        return None
    try:
        res = subprocess.run([path, "--version"], capture_output=True, timeout=3, check=False)
        return path if res.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def is_slow_wsl_path(path: Path, is_wsl2: bool) -> bool:
    """Return True when path sits on a Windows DrvFs /mnt/<drive> mount under WSL2."""
    if not is_wsl2:
        return False
    resolved = str(path.expanduser().resolve()) if os.name == "posix" else path.as_posix()
    parts = resolved.split("/")
    return len(parts) >= 3 and parts[0] == "" and parts[1] == "mnt" and len(parts[2]) == 1 and parts[2].isalpha()


def probe_system(
    *,
    output_dir: Path | None = None,
    input_paths: list[Path] | None = None,
    check_cwd_fallback: bool = True,
    uplink_mbps: float | None = None,
    paths: GxPaths | None = None,
) -> LocalProbe:
    """Probe live local RAM, Linux cgroup ceilings, PSI, swap, disk space, WSL2, and local tools."""
    paths = paths or get_paths()
    paths.ensure_dirs()

    vm = psutil.virtual_memory()
    cg_limit, cg_avail = _read_cgroup_memory()
    psi_avg10 = _read_memory_pressure_avg10()
    swap_used_gb, swap_total_gb = _read_swap_gb()
    eff_uplink = uplink_mbps if uplink_mbps is not None else load_cached_uplink_mbps(paths)

    eff_total_bytes = min(vm.total, cg_limit) if cg_limit is not None else vm.total
    eff_avail_bytes = min(vm.available, cg_avail) if cg_avail is not None else vm.available

    total_gb = eff_total_bytes / _GB
    avail_gb = eff_avail_bytes / _GB
    reserve_gb = max(1.5, 0.15 * total_gb)
    usable_gb = max(0.0, avail_gb - reserve_gb)

    staging_free_gb = shutil.disk_usage(paths.staging_dir).free / _GB
    out_target = (output_dir or Path.cwd()).expanduser()
    while not out_target.exists() and out_target.parent != out_target:
        out_target = out_target.parent
    try:
        output_free_gb = shutil.disk_usage(out_target).free / _GB
    except OSError:
        output_free_gb = staging_free_gb

    is_wsl2 = _detect_wsl2()
    wsl_targets = input_paths if input_paths is not None else ([Path.cwd()] if check_cwd_fallback else [])
    slow_mnt = any(is_slow_wsl_path(p, is_wsl2) for p in wsl_targets)

    return LocalProbe(
        total_ram_gb=round(total_gb, 2),
        available_ram_gb=round(avail_gb, 2),
        usable_ram_gb=round(usable_gb, 2),
        cgroup_limit_gb=round(cg_limit / _GB, 2) if cg_limit is not None else None,
        cpu_cores=_detect_cpu_cores(),
        staging_free_gb=round(staging_free_gb, 2),
        output_free_gb=round(output_free_gb, 2),
        is_wsl2=is_wsl2,
        slow_mnt_warning=slow_mnt,
        local_kraken2=_detect_working_binary("kraken2"),
        memory_pressure_avg10=psi_avg10,
        swap_used_gb=swap_used_gb,
        swap_total_gb=swap_total_gb,
        uplink_mbps=eff_uplink,
        local_metaphlan=_detect_working_binary("metaphlan"),
    )
