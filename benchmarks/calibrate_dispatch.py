"""Empirical dispatch calibration script using real Galaxy cgroup v2 memory.peak traces."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from gx.dispatch import estimate_kraken2_ram_gb, estimate_tool_ram_gb

_GIB = 1024**3
_DEFAULT_TRACES = Path(__file__).parent / "galaxy_cgroup_traces.json"
_SAFETY = 1.5


def _ols_simple(xs: list[float], ys: list[float]) -> tuple[float, float]:
    """Fit y = a*x + c using stdlib ordinary least squares."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    denom = sum((x - mx) ** 2 for x in xs)
    if denom <= 0.0:
        return 0.0, my
    a = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom
    c = my - a * mx
    return a, c


def _metrics(rows: list[dict[str, Any]], pred_fn) -> dict[str, float]:
    abs_errs: list[float] = []
    sq_errs: list[float] = []
    pct_errs: list[float] = []
    under_est = 0
    oom_miss = 0
    for r in rows:
        actual = r["memory_peak_bytes"] / _GIB
        pred = pred_fn(r)
        err = pred - actual
        abs_errs.append(abs(err))
        sq_errs.append(err * err)
        if actual > 0:
            pct_errs.append(abs(err) / actual * 100.0)
        if pred < actual:
            under_est += 1
        if pred * _SAFETY < actual:
            oom_miss += 1
    n = len(rows)
    return {
        "n": float(n),
        "mae_gib": round(sum(abs_errs) / n, 2),
        "rmse_gib": round(math.sqrt(sum(sq_errs) / n), 2),
        "mape_pct": round(sum(pct_errs) / n, 1),
        "under_est": float(under_est),
        "oom_miss_safe_1_5x": float(oom_miss),
    }


def main() -> None:
    traces = json.loads(_DEFAULT_TRACES.read_text(encoding="utf-8"))
    k2 = [r for r in traces if r["tool"] == "kraken2"]
    fq = [r for r in traces if r["tool"] == "fasterq_dump"]
    eval_rows = [r for r in traces if r.get("old_prior_gb") is not None]

    print("=== Real Galaxy Europe cgroup v2 memory.peak Traces ===")
    for r in traces:
        actual = r["memory_peak_bytes"] / _GIB
        old = f"{r['old_prior_gb']:.1f}" if r["old_prior_gb"] is not None else "-"
        print(
            f"{r['sample']:<12} {r['tool']:<13} db={str(r['db'] or '-'):<11} "
            f"disk={r['db_disk_gb']:>5.1f} GB  in={r['input_gz_gb']:>5.2f} GB  "
            f"peak={actual:>6.2f} GiB  t={r['runtime_seconds']:>5}s  slots={r['galaxy_slots']:>2}  old_est={old}"
        )

    # Fit Kraken2 cgroup peak vs DB disk (GB)
    a_k2, c_k2 = _ols_simple([r["db_disk_gb"] for r in k2], [r["memory_peak_bytes"] / _GIB for r in k2])
    print(f"\nOLS fit kraken2 (n={len(k2)}): memory.peak_GiB = {a_k2:.3f} * DB_GB + {c_k2:.2f}")

    # Fit input-scaled tools vs compressed input (GB)
    for tool_name in ("fasterq_dump", "fastp", "megahit"):
        sub = [r for r in traces if r["tool"] == tool_name]
        if len(sub) >= 2:
            a_t, c_t = _ols_simple([r["input_gz_gb"] for r in sub], [r["memory_peak_bytes"] / _GIB for r in sub])
            print(f"OLS fit {tool_name} (n={len(sub)}): memory.peak_GiB = {a_t:.3f} * Input_GB + {c_t:.2f}")

    # Compare old static priors vs newly calibrated dispatch.py linear models
    old_m = _metrics(eval_rows, lambda r: float(r["old_prior_gb"]))
    cal_m = _metrics(
        eval_rows,
        lambda r: estimate_tool_ram_gb(
            r["tool"],
            est_disk_gb=r["db_disk_gb"],
            est_ram_gb=r["old_prior_gb"] if r["tool"] == "metaphlan" else None,
            input_bytes=int(r["input_gz_gb"] * _GIB),
        ),
    )
    print("\n=== Accuracy vs Real cgroup v2 memory.peak (incl. page cache) ===")
    print("Old static priors :", old_m)
    print("Calibrated model  :", cal_m)
    recall_old = (old_m["n"] - old_m["oom_miss_safe_1_5x"]) / old_m["n"] * 100.0
    recall_cal = (cal_m["n"] - cal_m["oom_miss_safe_1_5x"]) / cal_m["n"] * 100.0
    print(f"OOM-guard recall (1.5x safety): {recall_old:.1f}% -> {recall_cal:.1f}%")


if __name__ == "__main__":
    main()
