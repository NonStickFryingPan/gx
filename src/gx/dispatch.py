"""Deterministic resource-aware local-vs-cloud dispatch engine."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from gx.probe import LocalProbe

_SAFETY_FACTOR = 1.5
_DEFAULT_UNKNOWN_DB_RAM_GB = 137.3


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

    @property
    def kraken2_location(self) -> str:
        for s in self.steps:
            if s.step == "kraken2":
                return s.location
        return "cloud"

    def to_dict(self) -> dict[str, Any]:
        return {
            "command": self.command,
            "target_db": self.target_db,
            "steps": [s.to_dict() for s in self.steps],
        }


def estimate_kraken2_ram_gb(est_disk_gb: float | None, est_ram_gb: float | None) -> float:
    """Apply Nextflow/Snakemake-style index footprint + overhead formula."""
    if est_ram_gb is not None:
        return round(est_ram_gb, 1)
    if est_disk_gb is not None:
        return round(1.25 * est_disk_gb + 0.5, 1)
    return _DEFAULT_UNKNOWN_DB_RAM_GB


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
    """Evaluate ordered dispatch rules and build an explainable plan."""
    if force_cloud and force_local:
        raise ValueError("Cannot pass both --force-cloud and --force-local.")
    if force_local and input_mode != "local":
        raise ValueError("Cannot use --force-local with cloud-resident --sra/--ena or --gx-id inputs.")

    steps: list[StepDecision] = []

    req_ram = estimate_kraken2_ram_gb(est_disk_gb, est_ram_gb)
    safe_ram = round(req_ram * _SAFETY_FACTOR, 1)
    need_disk = (est_disk_gb or 109.4) + 0.5
    reasons: list[str] = []
    warning: str | None = None

    has_local_runner = bool(probe.local_kraken2 and local_db_path and local_db_path.exists())
    fits_ram = probe.usable_ram_gb >= safe_ram
    fits_disk = has_local_runner or (probe.staging_free_gb >= need_disk)
    fits_local_hw = (input_mode == "local") and fits_ram and fits_disk
    should_prompt_local_faster = False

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
            warning = "Local kraken2 binary or --local-db directory not found; execution may fail."
        elif not fits_ram:
            warning = f"OOM risk: needs {safe_ram:.1f} GB safe RAM, only {probe.usable_ram_gb:.1f} GB usable."
    else:
        # Ordered dispatch rules: hardware fit -> runner/DB -> local vs cloud
        if fits_ram and fits_disk and has_local_runner:
            location = "local"
            reasons.append(
                f"Local kraken2 + DB fit within {probe.usable_ram_gb:.1f} GB usable RAM (faster than cloud queue)"
            )
        else:
            location = "cloud"
            if not has_local_runner:
                if fits_ram and fits_disk and input_mode == "local":
                    should_prompt_local_faster = True
                    reasons.append(
                        f"Fits local RAM ({probe.usable_ram_gb:.1f} GB >= {safe_ram:.1f} GB), "
                        "but local kraken2/DB not installed; would run faster locally"
                    )
                else:
                    reasons.append("No local kraken2 binary + local DB; CVMFS DB hosted on Galaxy")
            if not fits_ram:
                reasons.append(
                    f"Needs {safe_ram:.1f} GB safe RAM ({req_ram:.1f} GB x 1.5); {probe.usable_ram_gb:.1f} GB usable"
                )
            if not fits_disk:
                reasons.append(f"Free disk ({probe.staging_free_gb:.1f} GB) below local DB requirement")

    if input_mode == "local":
        steps.append(
            StepDecision(
                step="preflight_fastq",
                location="local",
                est_ram_gb=0.05,
                safe_ram_gb=0.1,
                usable_ram_gb=probe.usable_ram_gb,
                reasons=("FASTQ pre-flight (4 KB-2 MB sample)",),
            )
        )
        stage_reason = (
            "Direct local FASTQ read (0 MB upload)"
            if location == "local"
            else "Compress if plain FASTQ, 4 MiB SHA-256 hash, resumable Tus upload"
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
            step="kraken2",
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
        command="gx kraken2",
        target_db=db_label,
        steps=tuple(steps),
        fits_local_hardware=fits_local_hw,
        should_prompt_local_faster=should_prompt_local_faster,
    )


def render_dispatch_plan(plan: DispatchPlan, *, server_label: str = "usegalaxy.eu") -> None:
    """Print an explainable decision table via rich."""
    from rich.console import Console
    from rich.table import Table

    console = Console()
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
    console.print(table)
    for s in plan.steps:
        if s.warning:
            console.print(f"[yellow]Warning ({s.step}):[/yellow] {s.warning}")
