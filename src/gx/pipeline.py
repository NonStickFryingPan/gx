"""Reproducible metagenomics DAG orchestrator, manifests, and FAIR RO-Crate 1.1 exporter."""

from __future__ import annotations

import hashlib
import json
import os
import tomllib
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

from gx import __version__, state
from gx.dispatch import StepDecision, estimate_tool_ram_gb
from gx.galaxy_runner import (
    GalaxyRunError,
    build_paired_collection,
    export_history_rocrate,
    extract_abricate_outputs,
    extract_amrfinderplus_outputs,
    extract_and_download_report,
    extract_bracken_output,
    extract_checkm2_outputs,
    extract_fastp_outputs,
    extract_humann_outputs,
    extract_megahit_outputs,
    extract_metaphlan_output,
    extract_plasmidfinder_outputs,
    extract_quast_outputs,
    list_collection_hda_ids,
    poll_job_until_done,
    submit_abricate_job,
    submit_amrfinderplus_job,
    submit_bowtie2_job,
    submit_bracken_job,
    submit_checkm2_job,
    submit_fastp_job,
    submit_humann_job,
    submit_jgi_depths_job,
    submit_kraken2_job,
    submit_megahit_job,
    submit_metabat2_job,
    submit_metaphlan_job,
    submit_plasmidfinder_job,
    submit_quast_job,
    _extract_job_outputs,
)
from gx.local_runner import (
    parse_abricate_tsv,
    parse_amrfinder_tsv,
    parse_checkm2_quality,
    parse_fastp_json,
    parse_kraken2_report,
    parse_metaphlan_profile,
    parse_quast_tabular,
    write_metaphlan_summary_tsv,
    write_summary_tsv,
)
from gx.paths import GxPaths, get_paths
from gx.probe import LocalProbe

PIPELINE_PRESETS: dict[str, tuple[str, ...]] = {
    "qc": ("fastp",),
    "profile": ("fastp", "kraken2", "bracken", "metaphlan"),
    "functional": ("fastp", "metaphlan", "humann"),
    "amr": ("fastp", "megahit", "quast", "amrfinderplus", "abricate", "plasmidfinder", "contig_kraken2"),
    "mag": ("fastp", "megahit", "quast", "bowtie2", "jgi_depths", "metabat2", "checkm2"),
    "full": (
        "fastp",
        "kraken2",
        "bracken",
        "metaphlan",
        "megahit",
        "quast",
        "amrfinderplus",
        "abricate",
        "plasmidfinder",
        "contig_kraken2",
        "bowtie2",
        "jgi_depths",
        "metabat2",
        "checkm2",
    ),
}

STEP_TOOL_MAP: dict[str, str] = {
    "fastp": "fastp",
    "kraken2": "kraken2",
    "bracken": "bracken",
    "metaphlan": "metaphlan",
    "humann": "humann",
    "megahit": "megahit",
    "quast": "quast",
    "amrfinderplus": "amrfinderplus",
    "abricate": "abricate",
    "plasmidfinder": "plasmidfinder",
    "contig_kraken2": "kraken2",
    "bowtie2": "bowtie2",
    "jgi_depths": "jgi_depths",
    "metabat2": "metabat2",
    "checkm2": "checkm2",
}

ALL_STEPS: frozenset[str] = frozenset(STEP_TOOL_MAP)


def resolve_pipeline_steps(
    preset: str,
    *,
    with_humann: bool = False,
    custom_steps: list[str] | None = None,
) -> tuple[str, ...]:
    """Return ordered, validated pipeline steps from a preset name or explicit list."""
    if custom_steps is not None:
        cleaned = [s.strip().lower() for s in custom_steps if s.strip()]
        bad = [s for s in cleaned if s not in ALL_STEPS]
        if bad:
            raise ValueError(f"Unknown pipeline step(s): {', '.join(bad)}. Valid: {', '.join(sorted(ALL_STEPS))}.")
        if not cleaned:
            raise ValueError("Pipeline must contain at least one step.")
        return tuple(cleaned)

    key = preset.strip().lower()
    if key not in PIPELINE_PRESETS:
        raise ValueError(f"Unknown preset {preset!r}. Choose from: {', '.join(PIPELINE_PRESETS)}.")
    steps = list(PIPELINE_PRESETS[key])
    if with_humann and "humann" not in steps:
        insert_at = steps.index("metaphlan") + 1 if "metaphlan" in steps else (1 if steps and steps[0] == "fastp" else 0)
        steps.insert(insert_at, "humann")
    return tuple(steps)


def load_pipeline_config(config_path: Path) -> dict[str, Any]:
    """Load declarative TOML pipeline config (stdlib tomllib)."""
    try:
        data = tomllib.loads(config_path.read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise ValueError(f"Invalid pipeline config {config_path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError("Pipeline config must be a TOML table.")
    return data


def plan_pipeline_steps(
    probe: LocalProbe,
    steps: tuple[str, ...],
    *,
    input_bytes: int = 0,
    db_disks_gb: dict[str, float | None] | None = None,
    db_rams_gb: dict[str, float | None] | None = None,
) -> tuple[StepDecision, ...]:
    """Build explainable per-step RAM/placement decisions for a metagenomics DAG."""
    db_disks_gb = db_disks_gb or {}
    db_rams_gb = db_rams_gb or {}
    decisions: list[StepDecision] = []
    for step in steps:
        tool_key = STEP_TOOL_MAP[step]
        req_ram = estimate_tool_ram_gb(
            tool_key,
            est_disk_gb=db_disks_gb.get(step) or db_disks_gb.get(tool_key),
            est_ram_gb=db_rams_gb.get(step) or db_rams_gb.get(tool_key),
            input_bytes=input_bytes,
        )
        safe_ram = round(req_ram * 1.5, 1)
        reason = (
            f"Needs {safe_ram:.1f} GB safe RAM ({req_ram:.1f} GB x 1.5); {probe.usable_ram_gb:.1f} GB usable"
            if probe.usable_ram_gb < safe_ram
            else f"Fits RAM ({probe.usable_ram_gb:.1f} GB >= {safe_ram:.1f} GB); runs inside Galaxy pipeline history"
        )
        decisions.append(
            StepDecision(
                step=step,
                location="cloud",
                est_ram_gb=req_ram,
                safe_ram_gb=safe_ram,
                usable_ram_gb=probe.usable_ram_gb,
                reasons=(reason,),
            )
        )
    return tuple(decisions)


def _sha256_file(path: Path) -> str:
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def write_manifest_and_checksums(out_dir: Path, manifest: dict[str, Any]) -> tuple[Path, Path]:
    """Atomically write manifest.json and SHA256SUMS for downloaded pipeline artifacts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = out_dir / "manifest.json"
    checksums_path = out_dir / "SHA256SUMS"

    artifact_hashes: dict[str, str] = {}
    sum_lines: list[str] = []
    for key, rel_or_abs in sorted((manifest.get("artifacts") or {}).items()):
        p = Path(rel_or_abs)
        if p.is_file():
            digest = _sha256_file(p)
            artifact_hashes[key] = digest
            sum_lines.append(f"{digest}  {p.name}")
    manifest["artifact_sha256"] = artifact_hashes

    tmp_m = out_dir / f".manifest.{os.getpid()}.json"
    tmp_m.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_m, manifest_path)

    tmp_c = out_dir / f".SHA256SUMS.{os.getpid()}"
    tmp_c.write_text("\n".join(sum_lines) + ("\n" if sum_lines else ""), encoding="utf-8")
    os.replace(tmp_c, checksums_path)
    return manifest_path, checksums_path


def _default_poll(
    gi: Any,
    *,
    run_id: str,
    job_id: str,
    history_id: str,
    server_url: str,
    paths: GxPaths,
    step_name: str,
) -> dict[str, Any]:
    return poll_job_until_done(
        gi,
        run_id=run_id,
        job_id=job_id,
        history_id=history_id,
        server_url=server_url,
        paths=paths,
        update_run_record=False,
        command_label=f"gx pipeline:{step_name}",
    )


def execute_galaxy_pipeline(
    gi: Any,
    *,
    run_id: str,
    server_url: str,
    history_id: str,
    sample_label: str,
    steps: tuple[str, ...],
    reads_ref_id: str,
    is_paired_collection: bool,
    r2_hda_id: str | None,
    resolved_tools: dict[str, str],
    resolved_dbs: dict[str, str],
    out_dir: Path,
    paths: GxPaths,
    params: dict[str, Any] | None = None,
    probe_snapshot: dict[str, Any] | None = None,
    resume_state: dict[str, Any] | None = None,
    download_contigs: bool = False,
    abricate_db: str = "ncbi",
    poll_fn: Callable[..., dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Execute a checkpointed, resumable metagenomics pipeline inside one Galaxy history."""
    out_dir.mkdir(parents=True, exist_ok=True)
    poller = poll_fn or _default_poll
    params = params or {}

    pstate: dict[str, Any] = dict(resume_state or {})
    pstate.setdefault("sample_label", sample_label)
    pstate.setdefault("steps", list(steps))
    pstate.setdefault("completed_steps", [])
    pstate.setdefault("job_ids", {})
    pstate.setdefault("refs", {})
    pstate.setdefault("artifacts", {})
    pstate.setdefault("summaries", {})
    pstate.setdefault("warnings", [])

    refs: dict[str, Any] = pstate["refs"]
    refs.setdefault("reads_ref_id", reads_ref_id)
    refs.setdefault("reads_is_paired_col", is_paired_collection)
    refs.setdefault("reads_r2_id", r2_hda_id)
    completed: list[str] = pstate["completed_steps"]

    def _checkpoint(status: str = "running") -> None:
        state.record_run(
            paths.state_db,
            run_id,
            "gx pipeline",
            server_url,
            status=status,
            history_id=history_id,
            job_id=pstate.get("last_job_id"),
            dispatch={
                "sample_label": sample_label,
                "target_db": resolved_dbs.get("kraken2") or resolved_dbs.get("metaphlan") or "pipeline",
                "output_dir": str(out_dir),
                "pipeline_state": pstate,
                "params": params,
                "probe": probe_snapshot or {},
            },
        )

    def _require_tool(step: str) -> str:
        tkey = STEP_TOOL_MAP[step]
        tid = resolved_tools.get(tkey)
        if not tid:
            raise GalaxyRunError(f"Tool '{tkey}' (for step '{step}') is not available on {server_url}.")
        return tid

    def _paired_hdca_for_reads() -> str:
        if refs.get("reads_is_paired_col"):
            return str(refs["reads_ref_id"])
        if refs.get("reads_r2_id"):
            if not refs.get("paired_hdca_id"):
                refs["paired_hdca_id"] = build_paired_collection(
                    gi, history_id, str(refs["reads_ref_id"]), str(refs["reads_r2_id"]), f"{sample_label}_paired"
                )
            return str(refs["paired_hdca_id"])
        return ""

    def _single_hda_for_reads() -> str:
        if refs.get("reads_is_paired_col"):
            if "forward_hda_id" not in refs:
                elem_ids = list_collection_hda_ids(gi, str(refs["reads_ref_id"]))
                if not elem_ids:
                    raise GalaxyRunError("Paired collection is empty; cannot extract read HDA.")
                refs["forward_hda_id"] = elem_ids[0]
            return str(refs["forward_hda_id"])
        return str(refs["reads_ref_id"])

    _checkpoint("running")

    for step in steps:
        if step in completed:
            continue

        if step == "fastp":
            tid = _require_tool(step)
            hdca = _paired_hdca_for_reads()
            is_pc = bool(hdca)
            in_ref = hdca if is_pc else str(refs["reads_ref_id"])
            jid = submit_fastp_job(gi, history_id=history_id, fastp_tool_id=tid, input_ref_id=in_ref, is_paired_collection=is_pc)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            jpath = out_dir / f"{sample_label}.fastp.json"
            hpath = out_dir / f"{sample_label}.fastp.html"
            trim_id, trim_is_pc = extract_fastp_outputs(gi, history_id=history_id, job_id=jid, report_json_path=jpath, report_html_path=hpath)
            refs["reads_ref_id"] = trim_id
            refs["reads_is_paired_col"] = trim_is_pc
            refs["reads_r2_id"] = None
            refs.pop("forward_hda_id", None)
            if jpath.exists():
                pstate["artifacts"]["fastp_json"] = str(jpath)
                pstate["summaries"]["fastp"] = parse_fastp_json(jpath)
            if hpath.exists():
                pstate["artifacts"]["fastp_html"] = str(hpath)

        elif step == "kraken2":
            tid = _require_tool(step)
            db_id = resolved_dbs.get("kraken2")
            if not db_id:
                raise GalaxyRunError("Missing Kraken2 DB ID for pipeline step 'kraken2'.")
            hdca = _paired_hdca_for_reads()
            is_paired = bool(hdca)
            jid = submit_kraken2_job(
                gi,
                history_id=history_id,
                kraken2_tool_id=tid,
                db_id=db_id,
                input_ref_id=hdca if is_paired else str(refs["reads_ref_id"]),
                is_paired=is_paired,
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            rpath = out_dir / f"{sample_label}.kraken2.report"
            spath = out_dir / f"{sample_label}.kraken2.summary.tsv"
            rep_hda, _ = extract_and_download_report(gi, history_id=history_id, job_id=jid, target_path=rpath)
            refs["kraken2_report_hda_id"] = rep_hda
            summary = parse_kraken2_report(rpath)
            write_summary_tsv(summary, spath)
            pstate["artifacts"]["kraken2_report"] = str(rpath)
            pstate["artifacts"]["kraken2_summary"] = str(spath)
            pstate["summaries"]["kraken2"] = {
                "classified_pct": summary.classified_pct,
                "unclassified_pct": summary.unclassified_pct,
                "species_richness": summary.species_richness,
                "shannon_index": summary.shannon_index,
            }

        elif step == "bracken":
            rep_hda = refs.get("kraken2_report_hda_id")
            brk_db = resolved_dbs.get("bracken")
            if not rep_hda or not brk_db:
                pstate["warnings"].append("Skipped bracken (missing Kraken2 report or matching Bracken DB).")
                completed.append(step)
                _checkpoint("running")
                continue
            tid = _require_tool(step)
            jid = submit_bracken_job(gi, history_id=history_id, bracken_tool_id=tid, report_hda_id=str(rep_hda), kmer_distr_id=brk_db)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            bpath = out_dir / f"{sample_label}.bracken.tsv"
            extract_bracken_output(gi, history_id=history_id, job_id=jid, target_path=bpath)
            pstate["artifacts"]["bracken_tsv"] = str(bpath)

        elif step == "metaphlan":
            tid = _require_tool(step)
            mpa_db = resolved_dbs.get("metaphlan")
            if not mpa_db:
                raise GalaxyRunError("Missing MetaPhlAn DB ID for pipeline step 'metaphlan'.")
            jid = submit_metaphlan_job(
                gi,
                history_id=history_id,
                metaphlan_tool_id=tid,
                db_id=mpa_db,
                input_ref_id=str(refs["reads_ref_id"]),
                input_r2_id=refs.get("reads_r2_id"),
                is_paired_collection=bool(refs.get("reads_is_paired_col")),
                sample_id=sample_label,
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            mpath = out_dir / f"{sample_label}.metaphlan.tsv"
            spath = out_dir / f"{sample_label}.metaphlan.summary.tsv"
            extract_metaphlan_output(gi, history_id=history_id, job_id=jid, target_path=mpath)
            summary = parse_metaphlan_profile(mpath)
            write_metaphlan_summary_tsv(summary, spath)
            pstate["artifacts"]["metaphlan_tsv"] = str(mpath)
            pstate["artifacts"]["metaphlan_summary"] = str(spath)
            pstate["summaries"]["metaphlan"] = {
                "classified_pct": summary.classified_pct,
                "species_richness": summary.species_richness,
                "shannon_index": summary.shannon_index,
            }

        elif step == "humann":
            tid = _require_tool(step)
            mpa_db = resolved_dbs.get("metaphlan")
            nuc_db = resolved_dbs.get("humann")
            prot_db = resolved_dbs.get("humann_protein")
            if not (mpa_db and nuc_db and prot_db):
                raise GalaxyRunError("HUMAnN 3 requires explicit metaphlan, humann (ChocoPhlAn), and humann_protein (UniRef) DB IDs.")
            if refs.get("reads_is_paired_col") or refs.get("reads_r2_id"):
                pstate["warnings"].append("HUMAnN 3 Galaxy wrapper accepts one FASTQ dataset; using forward/R1 reads.")
            jid = submit_humann_job(
                gi,
                history_id=history_id,
                humann_tool_id=tid,
                reads_hda_id=_single_hda_for_reads(),
                metaphlan_db_id=mpa_db,
                nucleotide_db_id=nuc_db,
                protein_db_id=prot_db,
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            saved = extract_humann_outputs(gi, history_id=history_id, job_id=jid, out_prefix=out_dir / f"{sample_label}.humann")
            for k, p in saved.items():
                pstate["artifacts"][f"humann_{k}"] = str(p)

        elif step == "megahit":
            tid = _require_tool(step)
            jid = submit_megahit_job(
                gi,
                history_id=history_id,
                megahit_tool_id=tid,
                input_ref_id=str(refs["reads_ref_id"]),
                input_r2_id=refs.get("reads_r2_id"),
                is_paired_collection=bool(refs.get("reads_is_paired_col")),
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            cpath = out_dir / f"{sample_label}.contigs.fa" if download_contigs else None
            contigs_id, _ = extract_megahit_outputs(gi, history_id=history_id, job_id=jid, contigs_path=cpath)
            refs["contigs_hda_id"] = contigs_id
            if cpath and cpath.exists():
                pstate["artifacts"]["megahit_contigs"] = str(cpath)

        elif step == "quast":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'quast' requires assembled contigs from 'megahit'.")
            tid = _require_tool(step)
            jid = submit_quast_job(gi, history_id=history_id, quast_tool_id=tid, contigs_hda_id=str(refs["contigs_hda_id"]), metagenome=True)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            tpath = out_dir / f"{sample_label}.metaquast.tsv"
            hpath = out_dir / f"{sample_label}.metaquast.html"
            extract_quast_outputs(gi, history_id=history_id, job_id=jid, tabular_path=tpath, html_path=hpath)
            pstate["artifacts"]["metaquast_tsv"] = str(tpath)
            if hpath.exists():
                pstate["artifacts"]["metaquast_html"] = str(hpath)
            pstate["summaries"]["metaquast"] = parse_quast_tabular(tpath)

        elif step == "amrfinderplus":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'amrfinderplus' requires assembled contigs from 'megahit'.")
            tid = _require_tool(step)
            db_id = resolved_dbs.get("amrfinderplus")
            if not db_id:
                raise GalaxyRunError("Missing AMRFinderPlus DB ID.")
            jid = submit_amrfinderplus_job(gi, history_id=history_id, amrfinder_tool_id=tid, contigs_hda_id=str(refs["contigs_hda_id"]), db_id=db_id)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            apath = out_dir / f"{sample_label}.amrfinderplus.tsv"
            extract_amrfinderplus_outputs(gi, history_id=history_id, job_id=jid, report_path=apath)
            pstate["artifacts"]["amrfinderplus_tsv"] = str(apath)
            pstate["summaries"]["amrfinderplus"] = parse_amrfinder_tsv(apath)

        elif step == "abricate":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'abricate' requires assembled contigs from 'megahit'.")
            tid = _require_tool(step)
            jid = submit_abricate_job(gi, history_id=history_id, abricate_tool_id=tid, contigs_hda_id=str(refs["contigs_hda_id"]), db=abricate_db)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            apath = out_dir / f"{sample_label}.abricate.{abricate_db}.tsv"
            extract_abricate_outputs(gi, history_id=history_id, job_id=jid, report_path=apath)
            pstate["artifacts"][f"abricate_{abricate_db}_tsv"] = str(apath)
            pstate["summaries"]["abricate"] = parse_abricate_tsv(apath)

        elif step == "plasmidfinder":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'plasmidfinder' requires assembled contigs from 'megahit'.")
            tid = _require_tool(step)
            db_id = resolved_dbs.get("plasmidfinder")
            if not db_id:
                raise GalaxyRunError("Missing PlasmidFinder DB ID.")
            jid = submit_plasmidfinder_job(gi, history_id=history_id, plasmidfinder_tool_id=tid, contigs_hda_id=str(refs["contigs_hda_id"]), db_id=db_id)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            ppath = out_dir / f"{sample_label}.plasmidfinder.tsv"
            extract_plasmidfinder_outputs(gi, history_id=history_id, job_id=jid, report_path=ppath)
            pstate["artifacts"]["plasmidfinder_tsv"] = str(ppath)

        elif step == "contig_kraken2":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'contig_kraken2' requires assembled contigs from 'megahit'.")
            tid = _require_tool(step)
            db_id = resolved_dbs.get("kraken2")
            if not db_id:
                raise GalaxyRunError("Missing Kraken2 DB ID for contig host tagging.")
            jid = submit_kraken2_job(
                gi,
                history_id=history_id,
                kraken2_tool_id=tid,
                db_id=db_id,
                input_ref_id=str(refs["contigs_hda_id"]),
                is_paired=False,
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            rpath = out_dir / f"{sample_label}.contigs.kraken2.report"
            extract_and_download_report(gi, history_id=history_id, job_id=jid, target_path=rpath)
            pstate["artifacts"]["contig_kraken2_report"] = str(rpath)

        elif step == "bowtie2":
            if not refs.get("contigs_hda_id"):
                raise GalaxyRunError("Pipeline step 'bowtie2' requires assembled contigs from 'megahit'.")
            hdca = _paired_hdca_for_reads()
            if not hdca:
                raise GalaxyRunError("Pipeline step 'bowtie2' requires paired reads for MAG coverage mapping.")
            tid = _require_tool(step)
            jid = submit_bowtie2_job(gi, history_id=history_id, bowtie2_tool_id=tid, contigs_hda_id=str(refs["contigs_hda_id"]), paired_hdca_id=hdca)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            outputs, _ = _extract_job_outputs(gi, jid)
            bam_info = outputs.get("output")
            if not isinstance(bam_info, dict) or not bam_info.get("id"):
                raise GalaxyRunError(f"bowtie2 job {jid} did not expose 'output' sorted BAM.")
            refs["sorted_bam_hda_id"] = str(bam_info["id"])

        elif step == "jgi_depths":
            if not refs.get("sorted_bam_hda_id"):
                raise GalaxyRunError("Pipeline step 'jgi_depths' requires sorted BAM from 'bowtie2'.")
            tid = _require_tool(step)
            jid = submit_jgi_depths_job(gi, history_id=history_id, jgi_tool_id=tid, sorted_bam_hda_id=str(refs["sorted_bam_hda_id"]))
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            outputs, _ = _extract_job_outputs(gi, jid)
            d_info = outputs.get("outputDepth")
            if not isinstance(d_info, dict) or not d_info.get("id"):
                raise GalaxyRunError(f"jgi_depths job {jid} did not expose 'outputDepth'.")
            refs["depth_hda_id"] = str(d_info["id"])

        elif step == "metabat2":
            if not refs.get("contigs_hda_id") or not refs.get("depth_hda_id"):
                raise GalaxyRunError("Pipeline step 'metabat2' requires contigs and coverage depth file.")
            tid = _require_tool(step)
            jid = submit_metabat2_job(
                gi,
                history_id=history_id,
                metabat2_tool_id=tid,
                contigs_hda_id=str(refs["contigs_hda_id"]),
                depth_hda_id=str(refs["depth_hda_id"]),
            )
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            _, collections = _extract_job_outputs(gi, jid)
            bins_col = collections.get("bins")
            if not isinstance(bins_col, dict) or not bins_col.get("id"):
                raise GalaxyRunError(f"metabat2 job {jid} did not expose 'bins' collection.")
            refs["bins_collection_id"] = str(bins_col["id"])
            refs["bin_hda_ids"] = list_collection_hda_ids(gi, str(bins_col["id"]))

        elif step == "checkm2":
            bin_ids = list(refs.get("bin_hda_ids") or [])
            if not bin_ids:
                pstate["warnings"].append("Skipped checkm2 (metabat2 produced 0 bins).")
                completed.append(step)
                _checkpoint("running")
                continue
            tid = _require_tool(step)
            db_id = resolved_dbs.get("checkm2") or "1.0.2"
            jid = submit_checkm2_job(gi, history_id=history_id, checkm2_tool_id=tid, bin_hda_ids=bin_ids, db_id=db_id)
            poller(gi, run_id=run_id, job_id=jid, history_id=history_id, server_url=server_url, paths=paths, step_name=step)
            qpath = out_dir / f"{sample_label}.checkm2.tsv"
            extract_checkm2_outputs(gi, history_id=history_id, job_id=jid, quality_path=qpath)
            pstate["artifacts"]["checkm2_tsv"] = str(qpath)
            pstate["summaries"]["checkm2"] = parse_checkm2_quality(qpath)

        else:
            raise ValueError(f"Unsupported pipeline step: {step}")

        pstate["job_ids"][step] = jid
        pstate["last_job_id"] = jid
        completed.append(step)
        state.log_step(paths.state_db, run_id, step, "cloud", tool_id=resolved_tools.get(STEP_TOOL_MAP[step]), details={"job_id": jid})
        _checkpoint("running")

    manifest = {
        "schema_version": "gx-manifest/1.0",
        "gx_version": __version__,
        "run_id": run_id,
        "sample_label": sample_label,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "server_url": server_url,
        "history_id": history_id,
        "steps": list(steps),
        "completed_steps": list(completed),
        "job_ids": pstate["job_ids"],
        "tool_ids": {STEP_TOOL_MAP[s]: resolved_tools.get(STEP_TOOL_MAP[s]) for s in steps if STEP_TOOL_MAP[s] in resolved_tools},
        "db_ids": resolved_dbs,
        "params": params,
        "probe": probe_snapshot or {},
        "artifacts": pstate["artifacts"],
        "summaries": pstate["summaries"],
        "warnings": pstate["warnings"],
    }
    manifest_path, checksums_path = write_manifest_and_checksums(out_dir, manifest)
    pstate["artifacts"]["manifest"] = str(manifest_path)
    pstate["artifacts"]["checksums"] = str(checksums_path)
    _checkpoint("ok")
    return manifest


def build_rocrate_zip(
    run_id: str,
    out_zip: Path,
    *,
    paths: GxPaths | None = None,
    gi: Any | None = None,
    include_galaxy_crate: bool = False,
    include_local_artifacts: bool = True,
) -> Path:
    """Package run provenance, tool/DB versions, step logs, and optional Galaxy RO-Crate into rocrate.zip."""
    paths = paths or get_paths()
    run = state.get_run(paths.state_db, run_id)
    if not run:
        raise ValueError(f"Run {run_id!r} not found in local state.db.")

    dispatch_meta = json.loads(run.get("dispatch_json") or "{}")
    with state.connect_state(paths.state_db) as conn:
        step_rows = [
            dict(r)
            for r in conn.execute(
                "SELECT step_name, location, tool_id, details_json, started_at, ended_at FROM step_logs WHERE run_id = ? ORDER BY id",
                (run_id,),
            ).fetchall()
        ]

    pstate = dispatch_meta.get("pipeline_state") or {}
    out_dir_str = dispatch_meta.get("output_dir")
    manifest_data: dict[str, Any] = {}
    if out_dir_str and (Path(out_dir_str) / "manifest.json").is_file():
        manifest_data = json.loads((Path(out_dir_str) / "manifest.json").read_text(encoding="utf-8"))

    has_parts: list[dict[str, str]] = [
        {"@id": "manifest.json"},
        {"@id": "step_logs.json"},
        {"@id": "SHA256SUMS"},
    ]
    bundled_files: list[tuple[str, Path]] = []
    seen_arc: set[str] = {"ro-crate-metadata.json", "manifest.json", "step_logs.json", "SHA256SUMS"}

    if include_local_artifacts:
        candidate_paths = list((pstate.get("artifacts") or {}).values())
        if dispatch_meta.get("output_path"):
            candidate_paths.append(str(dispatch_meta["output_path"]))
        for raw_p in candidate_paths:
            p = Path(raw_p)
            if p.is_file() and p.name not in seen_arc:
                arc_name = f"artifacts/{p.name}"
                seen_arc.add(p.name)
                bundled_files.append((arc_name, p))
                has_parts.append({"@id": arc_name})

    galaxy_crate_tmp: Path | None = None
    if include_galaxy_crate and gi is not None and run.get("history_id"):
        galaxy_crate_tmp = paths.staging_dir / f".galaxy_{run_id}_{os.getpid()}.rocrate.zip"
        export_history_rocrate(gi, history_id=str(run["history_id"]), target_zip=galaxy_crate_tmp, include_files=False)
        bundled_files.append(("galaxy_history_rocrate.zip", galaxy_crate_tmp))
        has_parts.append({"@id": "galaxy_history_rocrate.zip"})

    manifest_payload = manifest_data or {
        "schema_version": "gx-manifest/1.0",
        "gx_version": __version__,
        "run_id": run_id,
        "command": run.get("command"),
        "server_url": run.get("server_url"),
        "history_id": run.get("history_id"),
        "job_id": run.get("job_id"),
        "status": run.get("status"),
        "dispatch": dispatch_meta,
    }
    manifest_bytes = (json.dumps(manifest_payload, indent=2) + "\n").encode("utf-8")
    step_bytes = (json.dumps(step_rows, indent=2) + "\n").encode("utf-8")

    checksum_lines = [
        f"{hashlib.sha256(manifest_bytes).hexdigest()}  manifest.json",
        f"{hashlib.sha256(step_bytes).hexdigest()}  step_logs.json",
    ]
    for arc_name, fpath in bundled_files:
        checksum_lines.append(f"{_sha256_file(fpath)}  {arc_name}")
    checksum_bytes = ("\n".join(checksum_lines) + "\n").encode("utf-8")

    ro_metadata = {
        "@context": "https://w3id.org/ro/crate/1.1/context",
        "@graph": [
            {
                "@id": "ro-crate-metadata.json",
                "@type": "CreativeWork",
                "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
                "about": {"@id": "./"},
            },
            {
                "@id": "./",
                "@type": "Dataset",
                "name": f"gx reproducible metagenomics run {run_id}",
                "datePublished": datetime.now(timezone.utc).isoformat(),
                "description": f"Provenance bundle for {run.get('command')} on {run.get('server_url')}",
                "hasPart": has_parts,
            },
            {
                "@id": f"#gx-cli-{__version__}",
                "@type": "SoftwareApplication",
                "name": "gx-cli",
                "version": __version__,
            },
            {
                "@id": f"#action-{run_id}",
                "@type": "CreateAction",
                "name": str(run.get("command") or "gx run"),
                "instrument": {"@id": f"#gx-cli-{__version__}"},
                "result": has_parts,
            },
        ],
    }
    meta_bytes = (json.dumps(ro_metadata, indent=2) + "\n").encode("utf-8")

    out_zip.parent.mkdir(parents=True, exist_ok=True)
    part_zip = out_zip.parent / f".{out_zip.name}.{os.getpid()}.part"
    try:
        with zipfile.ZipFile(part_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("ro-crate-metadata.json", meta_bytes)
            zf.writestr("manifest.json", manifest_bytes)
            zf.writestr("step_logs.json", step_bytes)
            zf.writestr("SHA256SUMS", checksum_bytes)
            for arc_name, fpath in bundled_files:
                zf.write(fpath, arcname=arc_name)
        os.replace(part_zip, out_zip)
    finally:
        part_zip.unlink(missing_ok=True)
        if galaxy_crate_tmp is not None:
            galaxy_crate_tmp.unlink(missing_ok=True)
    return out_zip
