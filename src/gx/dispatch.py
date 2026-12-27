"""Deterministic resource-aware local-vs-cloud dispatch engine."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from gx.probe import LocalProbe

_SAFETY_FACTOR = 1.5
_DEFAULT_UNKNOWN_DB_RAM_GB = 137.3
_GB = 1024**3

# Linear Peak RSS / cgroup v2 memory.peak models: Peak_GB ~ a * DB_GB + b * Input_GB + c
# kraken2, metaphlan, fasterq_dump, fastp, and megahit calibrated against live usegalaxy.eu
# cgroup v2 memory.peak traces (benchmarks/galaxy_cgroup_traces.json, 2026-12-26/27).
# Other tools retain initial priors pending live AMR/MAG job completion.
_TOOL_RAM_MODELS: dict[str, tuple[float, float, float, float]] = {
    # tool_name: (db_coeff_a, input_coeff_b, base_overhead_c, default_db_gb)
    "kraken2": (1.20, 0.05, 3.8, 109.4),
    "metaphlan": (1.80, 0.25, 0.5, 26.3),
    "fasterq_dump": (0.0, 4.14, 0.2, 0.0),
    "humann": (0.85, 0.5, 4.0, 37.1),
    "fastp": (0.0, 2.87, 0.25, 0.0),
    "megahit": (0.0, 6.06, 6.23, 0.0),
    "quast": (0.0, 2.0, 2.0, 0.0),
    "amrfinderplus": (1.0, 0.5, 2.0, 0.4),
    "abricate": (1.0, 0.3, 1.0, 0.2),
    "plasmidfinder": (1.0, 0.3, 1.0, 0.2),
    "bowtie2": (0.0, 2.0, 2.0, 0.0),
    "jgi_depths": (0.0, 1.0, 1.0, 0.0),
    "metabat2": (0.0, 3.0, 2.0, 0.0),
    "checkm2": (1.0, 1.0, 4.0, 8.0),
}
_PSI_HIGH_AVG10 = 10.0


@dataclass(frozen=True)
class TimeEstimate:
    """Predicted upload, queue, and compute durations (None when not measured)."""

    t_local_s: float | None
    t_upload_s: float | None
    t_queue_s: float | None
    t_server_s: float | None

    @property
    def t_cloud_s(self) -> float | None:
        if self.t_upload_s is None or self.t_queue_s is None or self.t_server_s is None:
            return None
        return round(self.t_upload_s + self.t_queue_s + self.t_server_s, 1)


@dataclass(frozen=True)
class StepDecision:
    """Decision record for one pipeline step."""

    step: str
    location: str  # "local" or "cloud"
    est_ram_gb: float
    safe_ram_gb: float
    usable_ram_gb: float
    reasons: tuple[str, ...]
    warning: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class DispatchPlan:
    """Complete explainable execution plan for a command."""

    command: str
    target_db: str
    steps: tuple[StepDecision, ...]
    fits_local_hardware: bool = False
    should_prompt_local_faster: bool = False
    primary_step: str = "kraken2"
    time_estimate: TimeEstimate | None = None

    @property
    def tool_location(self) -> str:
        for s in self.steps:
            if s.step == self.primary_step:
                return s.location
        return "cloud"

    @property
    def kraken2_location(self) -> str:
        return self.tool_location

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "command": self.command,
            "target_db": self.target_db,
            "steps": [s.to_dict() for s in self.steps],
        }
        if self.time_estimate is not None:
            out["time_estimate"] = asdict(self.time_estimate)
        return out


def estimate_kraken2_ram_gb(est_disk_gb: float | None, est_ram_gb: float | None) -> float:
    """Apply Nextflow/Snakemake-style index footprint + overhead formula."""
    if est_ram_gb is not None:
        return round(est_ram_gb, 1)
    if est_disk_gb is not None:
        return round(1.25 * est_disk_gb + 0.5, 1)
    return _DEFAULT_UNKNOWN_DB_RAM_GB


def estimate_tool_ram_gb(
    tool_name: str,
    *,
    est_disk_gb: float | None = None,
    est_ram_gb: float | None = None,
    input_bytes: int = 0,
) -> float:
    """Estimate peak RSS (GB) via tool-specific linear model: a*DB_GB + b*Input_GB + c."""
    key = tool_name.lower()
    input_gb = max(0, input_bytes) / _GB
    if key not in _TOOL_RAM_MODELS:
        return estimate_kraken2_ram_gb(est_disk_gb, est_ram_gb)

    a, b, c, default_db_gb = _TOOL_RAM_MODELS[key]
    if key == "megahit":
        return round(max(4.0, b * input_gb + c), 1)
    if key == "metaphlan" and est_disk_gb is not None:
        # Never allow wiki-minimum est_ram_gb to underpredict measured cgroup v2 peak.
        return round(max((est_ram_gb or 0.0) + b * input_gb, a * est_disk_gb + b * input_gb + c), 1)
    if est_ram_gb is not None:
        return round(est_ram_gb + b * input_gb, 1)
    if est_disk_gb is not None:
        return round(a * est_disk_gb + b * input_gb + c, 1)
    if key == "kraken2":
        return round(_DEFAULT_UNKNOWN_DB_RAM_GB + b * input_gb, 1)
    return round(a * default_db_gb + b * input_gb + c, 1)


def estimate_execution_times(
    probe: LocalProbe,
    *,
    input_mode: str,
    local_input_bytes: int = 0,
    queue_wait_s: float | None = None,
) -> TimeEstimate:
    """Estimate transfer duration honestly (None when uplink or queue depth is unknown)."""
    if input_mode != "local":
        t_upload_s: float | None = 0.0
    elif probe.uplink_mbps is not None and probe.uplink_mbps > 0.0:
        t_upload_s = round((max(0, local_input_bytes) * 8) / (probe.uplink_mbps * 1_000_000), 1)
    else:
        t_upload_s = None
    return TimeEstimate(
        t_local_s=None,
        t_upload_s=t_upload_s,
        t_queue_s=round(queue_wait_s, 1) if queue_wait_s is not None else None,
        t_server_s=None,
    )


def plan_tool_dispatch(
    probe: LocalProbe,
    *,
    tool_name: str,
    command_label: str,
    db_label: str,
    est_disk_gb: float | None,
    est_ram_gb: float | None,
    input_mode: str,  # "local", "ena_sra", "galaxy_id"
    local_input_bytes: int = 0,
    local_db_path: Path | None = None,
    has_local_binary: bool | None = None,
    force_cloud: bool = False,
    force_local: bool = False,
    queue_wait_s: float | None = None,
) -> DispatchPlan:
    """Evaluate ordered dispatch rules for a metagenomics tool and build an explainable plan."""
    if force_cloud and force_local:
        raise ValueError("Cannot pass both --force-cloud and --force-local.")
    if force_local and input_mode != "local":
        raise ValueError("Cannot use --force-local with cloud-resident --sra/--ena or --gx-id inputs.")

    steps: list[StepDecision] = []
    if tool_name == "kraken2":
        req_ram = estimate_kraken2_ram_gb(est_disk_gb, est_ram_gb)
    else:
        req_ram = estimate_tool_ram_gb(
            tool_name,
            est_disk_gb=est_disk_gb,
            est_ram_gb=est_ram_gb,
            input_bytes=local_input_bytes,
        )
    safe_ram = round(req_ram * _SAFETY_FACTOR, 1)
    need_disk = (est_disk_gb if est_disk_gb is not None else _TOOL_RAM_MODELS.get(tool_name, (0, 0, 0, 109.4))[3]) + 0.5
    reasons: list[str] = []
    warning: str | None = None

    if has_local_binary is None:
        has_local_binary = bool(probe.local_kraken2) if tool_name == "kraken2" else bool(getattr(probe, f"local_{tool_name}", None))
    has_local_runner = bool(has_local_binary and local_db_path and local_db_path.exists())
    fits_ram = probe.usable_ram_gb >= safe_ram
    fits_disk = has_local_runner or (probe.staging_free_gb >= need_disk)
    fits_local_hw = (input_mode == "local") and fits_ram and fits_disk
    should_prompt_local_faster = False

    psi = probe.memory_pressure_avg10
    if psi is not None and psi >= _PSI_HIGH_AVG10:
        warning = f"High Linux PSI memory pressure (some avg10={psi:.1f}%); local runs may swap or stall."
    elif probe.swap_used_gb >= 1.0 and fits_ram:
        warning = f"Active swap usage ({probe.swap_used_gb:.1f} GB used); local performance may degrade."

    if force_cloud:
        location = "cloud"
        reasons.append("User override (--force-cloud)")
    elif input_mode != "local":
        location = "cloud"
        reasons.append(f"Cloud-resident input ({input_mode})")
    elif force_local:
        location = "local"
        reasons.append("User override (--force-local)")
        if not has_local_runner:
            warning = f"Local {tool_name} binary or --local-db directory not found; execution may fail."
        elif not fits_ram:
            warning = f"OOM risk: needs {safe_ram:.1f} GB safe RAM, only {probe.usable_ram_gb:.1f} GB usable."
    else:
        if fits_ram and fits_disk and has_local_runner:
            location = "local"
            reasons.append(
                f"Local {tool_name} + DB fit within {probe.usable_ram_gb:.1f} GB usable RAM (faster than cloud queue)"
            )
        else:
            location = "cloud"
            if not has_local_runner:
                if fits_ram and fits_disk and input_mode == "local":
                    should_prompt_local_faster = True
                    reasons.append(
                        f"Fits local RAM ({probe.usable_ram_gb:.1f} GB >= {safe_ram:.1f} GB), "
                        f"but local {tool_name}/DB not installed; would run faster locally"
                    )
                else:
                    reasons.append(f"No local {tool_name} binary + local DB; CVMFS DB hosted on Galaxy")
            if not fits_ram:
                reasons.append(
                    f"Needs {safe_ram:.1f} GB safe RAM ({req_ram:.1f} GB x 1.5); {probe.usable_ram_gb:.1f} GB usable"
                )
            if not fits_disk:
                reasons.append(f"Free disk ({probe.staging_free_gb:.1f} GB) below local DB requirement")

    time_est = estimate_execution_times(
        probe,
        input_mode=input_mode,
        local_input_bytes=local_input_bytes,
        queue_wait_s=queue_wait_s,
    )
    if location == "cloud" and time_est.t_upload_s is not None and input_mode == "local":
        reasons.append(f"Est. upload ~{time_est.t_upload_s:.0f}s at {probe.uplink_mbps:.1f} Mbps")

    if input_mode == "local":
        steps.append(
            StepDecision(
                step="preflight_fastq",
                location="local",
                est_ram_gb=0.05,
                safe_ram_gb=0.1,
                usable_ram_gb=probe.usable_ram_gb,
                reasons=("Sequence pre-flight (4 KB-2 MB sample)",),
            )
        )
        stage_reason = (
            "Direct local read input (0 MB upload)"
            if location == "local"
            else "Compress if plain/bz2, 4 MiB SHA-256 hash, resumable Tus upload"
        )
        steps.append(
            StepDecision(
                step="stage_inputs",
                location="local",
                est_ram_gb=0.1,
                safe_ram_gb=0.2,
                usable_ram_gb=probe.usable_ram_gb,
                reasons=(stage_reason,),
            )
        )
    else:
        steps.append(
            StepDecision(
                step="stage_inputs",
                location="cloud",
                est_ram_gb=0.0,
                safe_ram_gb=0.0,
                usable_ram_gb=probe.usable_ram_gb,
                reasons=("Cloud-resident ingestion (0 MB client upload)",),
            )
        )

    steps.append(
        StepDecision(
            step=tool_name,
            location=location,
            est_ram_gb=req_ram,
            safe_ram_gb=safe_ram,
            usable_ram_gb=probe.usable_ram_gb,
            reasons=tuple(reasons),
            warning=warning,
        )
    )

    steps.append(
        StepDecision(
            step="report_summary",
            location="local",
            est_ram_gb=0.1,
            safe_ram_gb=0.2,
            usable_ram_gb=probe.usable_ram_gb,
            reasons=("Parse report & alpha diversity",),
        )
    )

    return DispatchPlan(
        command=command_label,
        target_db=db_label,
        steps=tuple(steps),
        fits_local_hardware=fits_local_hw,
        should_prompt_local_faster=should_prompt_local_faster,
        primary_step=tool_name,
        time_estimate=time_est,
    )


def plan_kraken2_dispatch(
    probe: LocalProbe,
    *,
    db_label: str,
    est_disk_gb: float | None,
    est_ram_gb: float | None,
    input_mode: str,  # "local", "ena_sra", "galaxy_id"
    local_input_bytes: int = 0,
    local_db_path: Path | None = None,
    force_cloud: bool = False,
    force_local: bool = False,
) -> DispatchPlan:
    """Evaluate ordered Kraken2 dispatch rules and build an explainable plan."""
    return plan_tool_dispatch(
        probe,
        tool_name="kraken2",
        command_label="gx kraken2",
        db_label=db_label,
        est_disk_gb=est_disk_gb,
        est_ram_gb=est_ram_gb,
        input_mode=input_mode,
        local_input_bytes=local_input_bytes,
        local_db_path=local_db_path,
        has_local_binary=bool(probe.local_kraken2),
        force_cloud=force_cloud,
        force_local=force_local,
    )


def plan_metaphlan_dispatch(
    probe: LocalProbe,
    *,
    db_label: str,
    est_disk_gb: float | None,
    est_ram_gb: float | None,
    input_mode: str,
    local_input_bytes: int = 0,
    local_db_path: Path | None = None,
    force_cloud: bool = False,
    force_local: bool = False,
) -> DispatchPlan:
    """Evaluate ordered MetaPhlAn 4 dispatch rules and build an explainable plan."""
    return plan_tool_dispatch(
        probe,
        tool_name="metaphlan",
        command_label="gx metaphlan",
        db_label=db_label,
        est_disk_gb=est_disk_gb,
        est_ram_gb=est_ram_gb,
        input_mode=input_mode,
        local_input_bytes=local_input_bytes,
        local_db_path=local_db_path,
        has_local_binary=bool(probe.local_metaphlan),
        force_cloud=force_cloud,
        force_local=force_local,
    )


def render_dispatch_plan(
    plan: DispatchPlan,
    *,
    server_label: str = "usegalaxy.eu",
    console: Any | None = None,
) -> None:
    """Print an explainable decision table via rich (defaults to stderr-safe override if passed)."""
    from rich.console import Console
    from rich.table import Table

    con = console if console is not None else Console()
    table = Table(title="Dispatch Plan")
    table.add_column("Step", style="bold")
    table.add_column("Where", justify="center")
    table.add_column("Safe RAM", justify="right")
    table.add_column("Usable RAM", justify="right")
    table.add_column("Reason")

    for s in plan.steps:
        where = "[green]LOCAL[/green]" if s.location == "local" else f"[cyan]CLOUD ({server_label})[/cyan]"
        safe = f"{s.safe_ram_gb:.1f} GB" if s.safe_ram_gb > 0 else "-"
        table.add_row(s.step, where, safe, f"{s.usable_ram_gb:.1f} GB", "; ".join(s.reasons))
    con.print(table)
    for s in plan.steps:
        if s.warning:
            con.print(f"[yellow]Warning ({s.step}):[/yellow] {s.warning}")
