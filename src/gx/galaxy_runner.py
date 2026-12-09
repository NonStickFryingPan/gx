"""Galaxy Europe execution, paired collection builder, adaptive poller, atomic download, and consent purge."""

from __future__ import annotations

import os
import shutil
import time
from pathlib import Path
from typing import Any

from gx import state
from gx.auth import load_config, retry_galaxy_call, save_config
from gx.paths import GxPaths, get_paths
from gx.picker import is_interactive_tty


class GalaxyRunError(RuntimeError):
    """Raised when a remote Galaxy run fails or quota is exceeded."""


def get_or_create_inputs_history(gi: Any, name: str = "gx-inputs") -> str:
    """Find or create the shared deduplicated inputs history."""
    histories = retry_galaxy_call(lambda: gi.histories.get_histories(name=name, deleted=False))
    if histories:
        return str(histories[0]["id"])
    created = retry_galaxy_call(lambda: gi.histories.create_history(name=name))
    return str(created["id"])


def create_run_history(gi: Any, run_id: str, tool_name: str = "kraken2") -> str:
    """Create a dedicated per-run Galaxy history."""
    created = retry_galaxy_call(lambda: gi.histories.create_history(name=f"gx-run-{run_id}-{tool_name}"))
    return str(created["id"])


def check_quota_before_run(gi: Any, *, ignore_warn: bool = False) -> tuple[float | None, str]:
    """Inspect user disk usage and quota percentage via get_current_user."""
    user = retry_galaxy_call(gi.users.get_current_user)
    pct = user.get("quota_percent")
    nice = str(user.get("nice_total_disk_usage", "unknown"))
    if pct is not None:
        pct_f = float(pct)
        if pct_f >= 95.0 and not ignore_warn:
            raise GalaxyRunError(
                f"Galaxy quota critically full ({pct_f:.0f}%, {nice}). Run `gx clean` or pass --ignore-quota-warn."
            )
        return pct_f, nice
    return None, nice


def build_paired_collection(gi: Any, history_id: str, r1_id: str, r2_id: str, name: str) -> str:
    """Create a Galaxy 'paired' Dataset Collection required by iuc/kraken2."""
    from bioblend.galaxy.dataset_collections import CollectionDescription, HistoryDatasetElement

    desc = CollectionDescription(
        name=name,
        type="paired",
        elements=[
            HistoryDatasetElement(name="forward", id=r1_id),
            HistoryDatasetElement(name="reverse", id=r2_id),
        ],
    )
    col = retry_galaxy_call(lambda: gi.histories.create_dataset_collection(history_id, desc))
    return str(col["id"])


def submit_kraken2_job(
    gi: Any,
    *,
    history_id: str,
    kraken2_tool_id: str,
    db_id: str,
    input_ref_id: str,
    is_paired: bool,
    use_names: bool = True,
    confidence: float = 0.0,
    min_base_quality: int = 0,
    minimum_hit_groups: int = 2,
    quick: bool = False,
    use_mpa_style: bool = False,
    report_zero_counts: bool = False,
    report_minimizer_data: bool = False,
) -> str:
    """Submit iuc/kraken2 job with report_output enabled; return Galaxy job ID."""
    inputs: dict[str, Any] = {
        "single_paired|single_paired_selector": "collection" if is_paired else "no",
        "use_names": bool(use_names),
        "confidence": str(confidence),
        "min_base_quality": int(min_base_quality),
        "minimum_hit_groups": int(minimum_hit_groups),
        "quick": bool(quick),
        "split_reads": False,
        "report|create_report": "true",
        "report|use_mpa_style": bool(use_mpa_style),
        "report|report_zero_counts": bool(report_zero_counts),
        "report|report_minimizer_data": bool(report_minimizer_data),
        "kraken2_database": db_id,
    }
    if is_paired:
        inputs["single_paired|input_pair"] = {"src": "hdca", "id": input_ref_id}
    else:
        inputs["single_paired|input_sequences"] = {"src": "hda", "id": input_ref_id}

    res = retry_galaxy_call(lambda: gi.tools.run_tool(history_id, kraken2_tool_id, inputs))
    jobs = res.get("jobs") or []
    if not jobs:
        raise GalaxyRunError(f"Galaxy run_tool returned no job for {kraken2_tool_id}.")
    return str(jobs[0]["id"])


def poll_job_until_done(
    gi: Any,
    *,
    run_id: str,
    job_id: str,
    history_id: str,
    server_url: str,
    paths: GxPaths,
    update_run_record: bool = True,
) -> dict[str, Any]:
    """Poll Galaxy job with adaptive backoff and clean Ctrl+C detach."""
    from rich.console import Console

    console = Console(stderr=True)
    delay = 2.0
    started = time.monotonic()
    last_state = ""
    queued_since: float | None = None
    hinted_detach = False
    stdout_pos = 0
    stderr_pos = 0

    try:
        with console.status(f"Job {job_id} starting on Galaxy...") as status:
            while True:
                job = retry_galaxy_call(lambda: gi.jobs.show_job(job_id))
                st = str(job.get("state", "unknown"))
                if st != last_state:
                    if update_run_record:
                        state.record_run(paths.state_db, run_id, "gx kraken2", server_url, status=st, history_id=history_id, job_id=job_id)
                    last_state = st
                    if st == "running":
                        delay = 5.0
                        queued_since = None
                        console.print(f"[cyan]Galaxy job {job_id} is now running on worker node.[/cyan]")
                    elif st in {"new", "queued"} and queued_since is None:
                        queued_since = time.monotonic()

                if st == "running" and hasattr(gi, "make_get_request") and hasattr(gi, "url"):
                    try:
                        resp = gi.make_get_request(
                            f"{gi.url}/jobs/{job_id}/console_output",
                            params={
                                "stdout_position": stdout_pos,
                                "stdout_length": 4096,
                                "stderr_position": stderr_pos,
                                "stderr_length": 4096,
                            },
                        )
                        if getattr(resp, "status_code", 0) == 200:
                            payload = resp.json()
                            for stream_key, is_err in (("stdout", False), ("stderr", True)):
                                chunk = str(payload.get(stream_key) or "")
                                if chunk:
                                    if is_err:
                                        stderr_pos += len(chunk)
                                    else:
                                        stdout_pos += len(chunk)
                                    for ln in chunk.splitlines():
                                        if ln.strip():
                                            console.print(f"[dim][Galaxy] {ln.strip()}[/dim]")
                    except Exception:
                        pass

                elapsed = int(time.monotonic() - started)
                queue_note = " (cluster hides queue #)" if st == "queued" else ""
                status.update(
                    f"Galaxy job [cyan]{job_id}[/cyan] state: [bold]{st}[/bold]{queue_note} | "
                    f"{elapsed // 60:02d}:{elapsed % 60:02d} (Ctrl+C to detach)"
                )

                if st == "ok":
                    return job
                if st in {"error", "deleted", "failed"}:
                    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
                    stderr = str(detail.get("stderr") or detail.get("info") or "").strip()
                    raise GalaxyRunError(
                        f"Remote Galaxy job {job_id} failed (history {history_id} preserved for debugging).\n{stderr[:600]}"
                    )

                if queued_since and not hinted_detach and (time.monotonic() - queued_since) > 300:
                    console.print(
                        f"[dim]Queue wait >5m. View live in browser: {server_url}/histories/view?id={history_id}\n"
                        f"Or press Ctrl+C anytime to detach and reattach with `gx attach {run_id}`.[/dim]"
                    )
                    hinted_detach = True

                time.sleep(delay)
                if st in {"new", "queued"}:
                    delay = min(30.0, delay * 1.6)
    except KeyboardInterrupt:
        if update_run_record:
            state.record_run(paths.state_db, run_id, "gx kraken2", server_url, status=last_state or "detached", history_id=history_id, job_id=job_id)
        console.print(
            f"\n[yellow]Detached cleanly.[/yellow] Remote job stays running ({server_url}/histories/view?id={history_id}).\n"
            f"Check live progress with [bold]gx status --live[/bold] or reconnect via [bold]gx attach {run_id}[/bold]"
        )
        raise SystemExit(130)


def download_dataset_atomic(gi: Any, history_id: str, dataset_id: str, target_path: Path) -> None:
    """Wait for dataset ok state, verify disk space, and download atomically via .part."""
    from rich.console import Console

    part_path = target_path.parent / f".{target_path.name}.{os.getpid()}.part"
    try:
        with Console(stderr=True).status(f"Preparing output {target_path.name}...") as status:
            while True:
                ds = retry_galaxy_call(lambda: gi.histories.show_dataset(history_id, dataset_id))
                st = str(ds.get("state") or "queued")
                if st == "ok":
                    break
                if st in {"error", "failed_metadata"}:
                    raise GalaxyRunError(f"Dataset {dataset_id} entered error state.")
                status.update(f"Waiting for output {target_path.name} (state: [bold]{st}[/bold])...")
                time.sleep(2.0)

            file_size = int(ds.get("file_size") or 0)
            if file_size <= 0:
                raise GalaxyRunError(f"Dataset {dataset_id} is empty (0 bytes).")

            target_path.parent.mkdir(parents=True, exist_ok=True)
            free_bytes = shutil.disk_usage(target_path.parent).free
            need_bytes = int(1.2 * file_size) + 500 * 1024 * 1024
            if free_bytes < need_bytes:
                raise GalaxyRunError(f"Insufficient disk space in {target_path.parent} to download output.")

            size_label = f"{file_size / (1024**2):.1f} MB" if file_size >= 1024 * 1024 else f"{file_size / 1024:.1f} KB"
            status.update(f"Downloading {target_path.name} ({size_label})...")
            retry_galaxy_call(
                lambda: gi.datasets.download_dataset(
                    dataset_id,
                    file_path=str(part_path),
                    use_default_filename=False,
                    require_ok_state=True,
                )
            )
        os.replace(part_path, target_path)
    finally:
        part_path.unlink(missing_ok=True)


def extract_and_download_report(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    target_path: Path,
    save_classifications_path: Path | None = None,
) -> tuple[str, str | None]:
    """Download compact report_output (and optional per-read output); return (report_hda_id, per_read_hda_id)."""
    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
    outputs = detail.get("outputs") or {}
    report_info = outputs.get("report_output")
    if not report_info or not report_info.get("id"):
        raise GalaxyRunError(f"Galaxy job {job_id} did not expose a 'report_output' dataset.")
    report_id = str(report_info["id"])
    per_read_info = outputs.get("output")
    per_read_id = str(per_read_info["id"]) if isinstance(per_read_info, dict) and per_read_info.get("id") else None

    download_dataset_atomic(gi, history_id, report_id, target_path)
    if save_classifications_path and per_read_id:
        download_dataset_atomic(gi, history_id, per_read_id, save_classifications_path)

    return report_id, per_read_id


def submit_bracken_job(
    gi: Any,
    *,
    history_id: str,
    bracken_tool_id: str,
    report_hda_id: str,
    kmer_distr_id: str,
    level: str = "S",
    threshold: int = 10,
) -> str:
    """Chain Bracken abundance estimation from Kraken2 report inside the same Galaxy history."""
    inputs: dict[str, Any] = {
        "input": {"src": "hda", "id": report_hda_id},
        "kmer_distr": kmer_distr_id,
        "level": level,
        "threshold": int(threshold),
        "out_report": False,
        "logfile_output": False,
    }
    res = retry_galaxy_call(lambda: gi.tools.run_tool(history_id, bracken_tool_id, inputs))
    jobs = res.get("jobs") or []
    if not jobs:
        raise GalaxyRunError(f"Bracken run_tool returned no job for {bracken_tool_id}.")
    return str(jobs[0]["id"])


def extract_bracken_output(gi: Any, *, history_id: str, job_id: str, target_path: Path) -> str:
    """Download Bracken abundance TSV output atomically."""
    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
    outputs = detail.get("outputs") or {}
    rep = outputs.get("report")
    if not rep or not rep.get("id"):
        raise GalaxyRunError(f"Bracken job {job_id} did not produce a 'report' dataset.")
    out_id = str(rep["id"])
    download_dataset_atomic(gi, history_id, out_id, target_path)
    return out_id


def handle_cleanup_consent(
    gi: Any,
    *,
    run_id: str,
    server_url: str,
    history_id: str,
    per_read_id: str | None,
    purge_flag: bool | None,
    no_interactive: bool = False,
    paths: GxPaths | None = None,
) -> str:
    """Enforce consent-gated purge=True policy ('Yes', 'No', 'Don't ask again', 'Remind later')."""
    if not per_read_id:
        return "nothing_to_purge"

    paths = paths or get_paths()
    config = load_config(paths)
    policy = str(config.get("purge_policy", "ask"))

    ds = retry_galaxy_call(lambda: gi.histories.show_dataset(history_id, per_read_id))
    if ds.get("deleted") or ds.get("purged"):
        return "already_purged"
    size_bytes = int(ds.get("file_size") or 0)
    size_gb = size_bytes / (1024**3)
    user = retry_galaxy_call(gi.users.get_current_user)
    quota_pct = user.get("quota_percent")
    quota_note = f" | Quota: {quota_pct}%" if quota_pct is not None else ""

    from rich.console import Console

    console = Console(stderr=True)
    prompted = False
    decision = "keep"
    if purge_flag is True:
        decision = "purge"
    elif purge_flag is False:
        decision = "keep"
    elif policy == "always":
        decision = "purge"
    elif policy == "never":
        decision = "keep"
    elif is_interactive_tty(no_interactive=no_interactive):
        import typer

        prompted = True
        console.print(
            f"\n[bold]Remote Cleanup[/bold]: Per-read classification file uses [cyan]{size_gb:.2f} GB[/cyan]{quota_note}."
        )
        console.print("  [1] Yes, purge now (Recommended)")
        console.print("  [2] No, keep in Galaxy history")
        console.print("  [3] Yes, and don't ask me again (auto-purge future runs)")
        console.print("  [4] Remind me later")
        while True:
            choice = typer.prompt("Select option [1-4]", default="1", err=True).strip().lower()
            if choice in {"1", "y", "yes"}:
                decision = "purge"
                break
            if choice in {"2", "n", "no"}:
                decision = "keep"
                break
            if choice in {"3", "always"}:
                decision = "purge"
                config["purge_policy"] = "always"
                save_config(config, paths)
                console.print("[dim]Saved purge_policy = 'always' in config.toml.[/dim]")
                break
            if choice in {"4", "r", "remind"}:
                decision = "remind"
                state.add_reminder(
                    paths.state_db,
                    run_id,
                    server_url,
                    f"Purge {size_gb:.2f} GB remote classification output in history {history_id}",
                    history_id=history_id,
                )
                break
            console.print("[yellow]Invalid choice. Please enter 1, 2, 3, or 4.[/yellow]")
    else:
        console.print(
            f"[dim]Non-interactive mode: kept {size_gb:.2f} GB remote output in history {history_id} "
            "(pass --purge or --keep-remote to decide explicitly).[/dim]"
        )

    if decision == "purge":
        retry_galaxy_call(lambda: gi.histories.delete_dataset(history_id, per_read_id, purge=True))
        console.print(f"[green]Purged {size_gb:.2f} GB from Galaxy history {history_id}.[/green]")
        return "purged"
    if decision == "remind":
        console.print("[yellow]Reminder saved.[/yellow] Run [bold]gx status[/bold] or [bold]gx clean[/bold] later.")
        return "reminded"
    if prompted:
        console.print(f"[dim]Kept {size_gb:.2f} GB in Galaxy history {history_id}.[/dim]")
    return "kept"
