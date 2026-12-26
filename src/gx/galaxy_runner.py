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
    split_reads: bool = False,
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
        "split_reads": bool(split_reads),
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


def submit_metaphlan_job(
    gi: Any,
    *,
    history_id: str,
    metaphlan_tool_id: str,
    db_id: str,
    input_ref_id: str,
    input_r2_id: str | None = None,
    is_paired_collection: bool = False,
    sample_id: str = "Metaphlan_Analysis",
    analysis_type: str = "rel_ab",
    tax_lev: str = "a",
    read_type: str = "short",
    read_min_len: int = 70,
    bt2_ps: str = "very-sensitive",
    min_mapq_val: int = 5,
    stat: str = "tavg_g",
    stat_q: float = 0.2,
    profile_vsc: bool = False,
    skip_unclassified: bool = False,
) -> str:
    """Submit iuc/metaphlan/metaphlan/4.3+galaxy0 job; always passes cached_db explicitly."""
    inputs: dict[str, Any] = {
        "inputs|in|selector": "raw",
        "inputs|in|read_min_len": int(read_min_len),
        "inputs|in|read_type|selector": read_type,
        "inputs|db|db_selector": "cached",
        "inputs|db|cached_db": str(db_id),
        "inputs|db|viral_analysis|profile_vsc": "--profile_vsc" if profile_vsc else "",
        "analysis|analysis_type|t": analysis_type,
        "analysis|stat": stat,
        "analysis|stat_q": str(stat_q),
        "out|sample_id": sample_id,
        "out|skip_unclassified_estimation": bool(skip_unclassified),
    }
    if is_paired_collection:
        inputs["inputs|in|raw_in|selector"] = "paired_collection"
        inputs["inputs|in|raw_in|in"] = {"src": "hdca", "id": input_ref_id}
    elif input_r2_id is not None:
        inputs["inputs|in|raw_in|selector"] = "paired"
        inputs["inputs|in|raw_in|in_f"] = {"src": "hda", "id": input_ref_id}
        inputs["inputs|in|raw_in|in_r"] = {"src": "hda", "id": input_r2_id}
    else:
        inputs["inputs|in|raw_in|selector"] = "single"
        inputs["inputs|in|raw_in|in"] = {"src": "hda", "id": input_ref_id}

    if read_type == "short":
        inputs["inputs|in|read_type|mapping|bt2_ps"] = bt2_ps
        inputs["inputs|in|read_type|mapping|min_mapq_val"] = int(min_mapq_val)
    elif read_type == "long":
        inputs["inputs|in|read_type|mapping|min_mapq_val"] = int(min_mapq_val)

    if analysis_type in {"rel_ab", "rel_ab_w_read_stats"}:
        inputs["analysis|analysis_type|tax_lev|tax_lev"] = tax_lev

    res = retry_galaxy_call(lambda: gi.tools.run_tool(history_id, metaphlan_tool_id, inputs))
    jobs = res.get("jobs") or []
    if not jobs:
        raise GalaxyRunError(f"Galaxy run_tool returned no job for {metaphlan_tool_id}.")
    return str(jobs[0]["id"])


def _run_tool_and_get_job_id(gi: Any, history_id: str, tool_id: str, inputs: dict[str, Any]) -> str:
    res = retry_galaxy_call(lambda: gi.tools.run_tool(history_id, tool_id, inputs))
    jobs = res.get("jobs") or []
    if not jobs:
        raise GalaxyRunError(f"Galaxy run_tool returned no job for {tool_id}.")
    return str(jobs[0]["id"])


def _extract_job_outputs(gi: Any, job_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
    return (detail.get("outputs") or {}), (detail.get("output_collections") or {})


def submit_fastp_job(
    gi: Any,
    *,
    history_id: str,
    fastp_tool_id: str,
    input_ref_id: str,
    is_paired_collection: bool,
) -> str:
    """Submit iuc/fastp/fastp/1.4.0+galaxy1 QC and adapter trimming job."""
    inputs: dict[str, Any] = {
        "output_options|report_html": True,
        "output_options|report_json": True,
    }
    if is_paired_collection:
        inputs["single_paired|single_paired_selector"] = "paired_collection"
        inputs["single_paired|paired_input"] = {"src": "hdca", "id": input_ref_id}
    else:
        inputs["single_paired|single_paired_selector"] = "single"
        inputs["single_paired|in1"] = {"src": "hda", "id": input_ref_id}
    return _run_tool_and_get_job_id(gi, history_id, fastp_tool_id, inputs)


def extract_fastp_outputs(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    report_json_path: Path | None = None,
    report_html_path: Path | None = None,
) -> tuple[str, bool]:
    """Return (trimmed_reads_ref_id, is_paired_collection) and download optional QC reports."""
    outputs, collections = _extract_job_outputs(gi, job_id)
    if report_json_path and isinstance(outputs.get("report_json"), dict) and outputs["report_json"].get("id"):
        download_dataset_atomic(gi, history_id, str(outputs["report_json"]["id"]), report_json_path)
    if report_html_path and isinstance(outputs.get("report_html"), dict) and outputs["report_html"].get("id"):
        download_dataset_atomic(gi, history_id, str(outputs["report_html"]["id"]), report_html_path)
    col_info = collections.get("output_paired_coll") or outputs.get("output_paired_coll")
    if isinstance(col_info, dict) and col_info.get("id"):
        return str(col_info["id"]), True
    out1 = outputs.get("out1")
    if isinstance(out1, dict) and out1.get("id"):
        return str(out1["id"]), False
    raise GalaxyRunError(f"fastp job {job_id} exposed neither 'output_paired_coll' nor 'out1'.")


def submit_humann_job(
    gi: Any,
    *,
    history_id: str,
    humann_tool_id: str,
    reads_hda_id: str,
    metaphlan_db_id: str,
    nucleotide_db_id: str,
    protein_db_id: str,
    bypass_translated_search: bool = False,
) -> str:
    """Submit iuc/humann/humann/3.9+galaxy2 with explicit full DB IDs (avoids DEMO default)."""
    inputs: dict[str, Any] = {
        "input_conditional|selector": "raw",
        "input_conditional|input": {"src": "hda", "id": reads_hda_id},
        "wf|selector": "bypass_translated_search" if bypass_translated_search else "none",
        "wf|prescreen|metaphlan_db|selector": "cached",
        "wf|prescreen|metaphlan_db|cached_db": str(metaphlan_db_id),
        "wf|nucleotide_search|nucleotide_db|selector": "cached",
        "wf|nucleotide_search|nucleotide_db|nucleotide_database": str(nucleotide_db_id),
        "out|output_format": "tsv",
    }
    if not bypass_translated_search:
        inputs["wf|translated_search|protein_db|selector"] = "cached"
        inputs["wf|translated_search|protein_db|protein_database"] = str(protein_db_id)
    return _run_tool_and_get_job_id(gi, history_id, humann_tool_id, inputs)


def extract_humann_outputs(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    out_prefix: Path,
) -> dict[str, Path]:
    """Download HUMAnN 3 gene_families, pathcoverage, and pathabundance TSV tables."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    saved: dict[str, Path] = {}
    for key, suffix in (
        ("gene_families_tsv", ".genefamilies.tsv"),
        ("pathcoverage_tsv", ".pathcoverage.tsv"),
        ("pathabundance_tsv", ".pathabundance.tsv"),
    ):
        info = outputs.get(key)
        if isinstance(info, dict) and info.get("id"):
            target = Path(f"{out_prefix}{suffix}")
            download_dataset_atomic(gi, history_id, str(info["id"]), target)
            saved[key] = target
    if not saved:
        raise GalaxyRunError(f"HUMAnN job {job_id} did not expose any TSV outputs.")
    return saved


def submit_megahit_job(
    gi: Any,
    *,
    history_id: str,
    megahit_tool_id: str,
    input_ref_id: str,
    input_r2_id: str | None = None,
    is_paired_collection: bool = False,
    min_contig_len: int = 200,
    min_count: int = 2,
    k_list: str = "21,29,39,59,79,99,119,141",
) -> str:
    """Submit iuc/megahit/megahit assembly job (supports paired HDCA, flat paired, or single)."""
    inputs: dict[str, Any] = {
        "k_mer|k_list": k_list,
        "min_count": int(min_count),
        "output_section|min_contig_len": int(min_contig_len),
    }
    if is_paired_collection:
        inputs["input_option|choice"] = "paired_collection"
        inputs["input_option|batchmode|processmode"] = "individual"
        inputs["input_option|batchmode|pair_input"] = {"src": "hdca", "id": input_ref_id}
    elif input_r2_id is not None:
        inputs["input_option|choice"] = "paired"
        inputs["input_option|fastq_input1"] = {"src": "hda", "id": input_ref_id}
        inputs["input_option|fastq_input2"] = {"src": "hda", "id": input_r2_id}
    else:
        inputs["input_option|choice"] = "single"
        inputs["input_option|single_input"] = {"src": "hda", "id": input_ref_id}
    return _run_tool_and_get_job_id(gi, history_id, megahit_tool_id, inputs)


def extract_megahit_outputs(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    contigs_path: Path | None = None,
) -> tuple[str, tuple[str, ...]]:
    """Return (contigs_hda_id, intermediate_ids) and optionally download final contigs FASTA."""
    outputs, collections = _extract_job_outputs(gi, job_id)
    out_info = outputs.get("output")
    if not isinstance(out_info, dict) or not out_info.get("id"):
        raise GalaxyRunError(f"MEGAHIT job {job_id} did not expose 'output' contigs FASTA.")
    contigs_id = str(out_info["id"])
    if contigs_path is not None:
        download_dataset_atomic(gi, history_id, contigs_id, contigs_path)
    inter = collections.get("intermediate_contigs")
    scratch_ids = (str(inter["id"]),) if isinstance(inter, dict) and inter.get("id") else ()
    return contigs_id, scratch_ids


def submit_quast_job(
    gi: Any,
    *,
    history_id: str,
    quast_tool_id: str,
    contigs_hda_id: str,
    metagenome: bool = True,
) -> str:
    """Submit iuc/quast/quast/5.3.0+galaxy3 (MetaQUAST mode by default)."""
    inputs: dict[str, Any] = {
        "mode|mode": "individual",
        "mode|in|custom": "false",
        "mode|in|inputs": {"src": "hda", "id": contigs_hda_id},
        "output_files": ["html", "tabular", "summary", "log"],
    }
    if metagenome:
        inputs["assembly|type"] = "metagenome"
        inputs["assembly|ref|origin"] = "silva"
    return _run_tool_and_get_job_id(gi, history_id, quast_tool_id, inputs)


def extract_quast_outputs(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    tabular_path: Path,
    html_path: Path | None = None,
) -> str:
    """Download MetaQUAST/QUAST tabular report and optional HTML report."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    tab_info = outputs.get("report_tabular_meta") or outputs.get("report_tabular")
    if not isinstance(tab_info, dict) or not tab_info.get("id"):
        raise GalaxyRunError(f"QUAST job {job_id} did not expose a tabular report.")
    tab_id = str(tab_info["id"])
    download_dataset_atomic(gi, history_id, tab_id, tabular_path)
    html_info = outputs.get("report_html_meta") or outputs.get("report_html")
    if html_path is not None and isinstance(html_info, dict) and html_info.get("id"):
        download_dataset_atomic(gi, history_id, str(html_info["id"]), html_path)
    return tab_id


def submit_amrfinderplus_job(
    gi: Any,
    *,
    history_id: str,
    amrfinder_tool_id: str,
    contigs_hda_id: str,
    db_id: str,
    plus: bool = True,
) -> str:
    """Submit iuc/amrfinderplus/amrfinderplus/4.2.7+galaxy0 on nucleotide contigs."""
    inputs: dict[str, Any] = {
        "input_option|amrfinder_db_select": str(db_id),
        "input_option|input_mode|input_select": "nucleotide",
        "input_option|input_mode|nucleotide_input": {"src": "hda", "id": contigs_hda_id},
        "options|plus": bool(plus),
    }
    return _run_tool_and_get_job_id(gi, history_id, amrfinder_tool_id, inputs)


def extract_amrfinderplus_outputs(gi: Any, *, history_id: str, job_id: str, report_path: Path) -> str:
    """Download AMRFinderPlus tabular report."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    info = outputs.get("amrfinderplus_report")
    if not isinstance(info, dict) or not info.get("id"):
        raise GalaxyRunError(f"AMRFinderPlus job {job_id} did not expose 'amrfinderplus_report'.")
    out_id = str(info["id"])
    download_dataset_atomic(gi, history_id, out_id, report_path)
    return out_id


def submit_abricate_job(
    gi: Any,
    *,
    history_id: str,
    abricate_tool_id: str,
    contigs_hda_id: str,
    db: str = "ncbi",
    min_dna_id: float = 80.0,
    min_cov: float = 80.0,
) -> str:
    """Submit iuc/abricate/abricate/1.4.0+galaxy1 on assembled contigs."""
    inputs: dict[str, Any] = {
        "file_input": {"src": "hda", "id": contigs_hda_id},
        "adv|db": db,
        "adv|min_dna_id": str(min_dna_id),
        "adv|min_cov": str(min_cov),
    }
    return _run_tool_and_get_job_id(gi, history_id, abricate_tool_id, inputs)


def extract_abricate_outputs(gi: Any, *, history_id: str, job_id: str, report_path: Path) -> str:
    """Download ABRicate tabular report."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    info = outputs.get("report")
    if not isinstance(info, dict) or not info.get("id"):
        raise GalaxyRunError(f"ABRicate job {job_id} did not expose 'report'.")
    out_id = str(info["id"])
    download_dataset_atomic(gi, history_id, out_id, report_path)
    return out_id


def submit_plasmidfinder_job(
    gi: Any,
    *,
    history_id: str,
    plasmidfinder_tool_id: str,
    contigs_hda_id: str,
    db_id: str,
) -> str:
    """Submit iuc/plasmidfinder/plasmidfinder/3.0.3+galaxy1 on assembled contigs."""
    inputs: dict[str, Any] = {
        "input|reads|type": "single",
        "input|reads|input_file": {"src": "hda", "id": contigs_hda_id},
        "input|database_name": str(db_id),
    }
    return _run_tool_and_get_job_id(gi, history_id, plasmidfinder_tool_id, inputs)


def extract_plasmidfinder_outputs(gi: Any, *, history_id: str, job_id: str, report_path: Path) -> str:
    """Download PlasmidFinder tabular result_file."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    info = outputs.get("result_file")
    if not isinstance(info, dict) or not info.get("id"):
        raise GalaxyRunError(f"PlasmidFinder job {job_id} did not expose 'result_file'.")
    out_id = str(info["id"])
    download_dataset_atomic(gi, history_id, out_id, report_path)
    return out_id


def submit_bowtie2_job(
    gi: Any,
    *,
    history_id: str,
    bowtie2_tool_id: str,
    contigs_hda_id: str,
    paired_hdca_id: str,
) -> str:
    """Submit devteam/bowtie2/bowtie2/2.5.5+galaxy0 (emits coordinate-sorted BAM directly)."""
    inputs: dict[str, Any] = {
        "library|type": "paired_collection",
        "library|input_1": {"src": "hdca", "id": paired_hdca_id},
        "reference_genome|source": "history",
        "reference_genome|own_file": {"src": "hda", "id": contigs_hda_id},
    }
    return _run_tool_and_get_job_id(gi, history_id, bowtie2_tool_id, inputs)


def submit_jgi_depths_job(
    gi: Any,
    *,
    history_id: str,
    jgi_tool_id: str,
    sorted_bam_hda_id: str,
) -> str:
    """Submit iuc/metabat2_jgi_summarize_bam_contig_depths/2.18.23+galaxy0."""
    inputs: dict[str, Any] = {
        "mode|type": "individual",
        "mode|bam_indiv_input": {"src": "hda", "id": sorted_bam_hda_id},
        "mode|use_reference_cond|use_reference": "no",
    }
    return _run_tool_and_get_job_id(gi, history_id, jgi_tool_id, inputs)


def submit_metabat2_job(
    gi: Any,
    *,
    history_id: str,
    metabat2_tool_id: str,
    contigs_hda_id: str,
    depth_hda_id: str,
) -> str:
    """Submit iuc/metabat2/metabat2/2.18.23+galaxy0 producing a 'bins' list collection."""
    inputs: dict[str, Any] = {
        "inFile": {"src": "hda", "id": contigs_hda_id},
        "advanced|base_coverage_depth_cond|base_coverage_depth": "yes",
        "advanced|base_coverage_depth_cond|abdFile": {"src": "hda", "id": depth_hda_id},
    }
    return _run_tool_and_get_job_id(gi, history_id, metabat2_tool_id, inputs)


def list_collection_hda_ids(gi: Any, collection_id: str) -> list[str]:
    """Unwrap dataset collection elements into ordered HDA IDs."""
    detail = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(collection_id))
    return [
        str((e.get("object") or {})["id"])
        for e in (detail.get("elements") or [])
        if (e.get("object") or {}).get("id")
    ]


def submit_checkm2_job(
    gi: Any,
    *,
    history_id: str,
    checkm2_tool_id: str,
    bin_hda_ids: list[str],
    db_id: str = "1.0.2",
) -> str:
    """Submit iuc/checkm2/checkm2/1.1.0+galaxy1 (expects multi-dataset HDA values, not bare HDCA)."""
    if not bin_hda_ids:
        raise GalaxyRunError("CheckM2 requires at least one metagenomic bin FASTA.")
    inputs: dict[str, Any] = {
        "input": {"values": [{"src": "hda", "id": bid} for bid in bin_hda_ids]},
        "database": str(db_id),
    }
    return _run_tool_and_get_job_id(gi, history_id, checkm2_tool_id, inputs)


def extract_checkm2_outputs(gi: Any, *, history_id: str, job_id: str, quality_path: Path) -> str:
    """Download CheckM2 quality_report tabular output."""
    outputs, _ = _extract_job_outputs(gi, job_id)
    info = outputs.get("quality")
    if not isinstance(info, dict) or not info.get("id"):
        raise GalaxyRunError(f"CheckM2 job {job_id} did not expose 'quality' output.")
    out_id = str(info["id"])
    download_dataset_atomic(gi, history_id, out_id, quality_path)
    return out_id


def export_history_rocrate(
    gi: Any,
    *,
    history_id: str,
    target_zip: Path,
    include_files: bool = False,
    timeout_s: float = 300.0,
) -> Path:
    """Export a Galaxy history as rocrate.zip via async short-term storage API."""
    payload = {
        "model_store_format": "rocrate.zip",
        "include_files": bool(include_files),
        "include_deleted": False,
        "include_hidden": False,
    }
    res = retry_galaxy_call(
        lambda: gi.make_post_request(f"{gi.url}/histories/{history_id}/prepare_store_download", payload=payload)
    )
    if not isinstance(res, dict) or not res.get("storage_request_id"):
        raise GalaxyRunError(f"prepare_store_download did not return storage_request_id: {res}")
    req_id = str(res["storage_request_id"])
    task_id = str((res.get("task") or {}).get("id") or "")

    deadline = time.monotonic() + timeout_s
    delay = 2.0
    while True:
        ready_resp = retry_galaxy_call(lambda: gi.make_get_request(f"{gi.url}/short_term_storage/{req_id}/ready"))
        if getattr(ready_resp, "status_code", 0) == 200 and ready_resp.json() is True:
            break
        if task_id:
            try:
                t_resp = gi.make_get_request(f"{gi.url}/tasks/{task_id}/state")
                if getattr(t_resp, "status_code", 0) == 200 and str(t_resp.json()).upper() == "FAILURE":
                    raise GalaxyRunError(f"Galaxy RO-Crate task {task_id} failed on server.")
            except GalaxyRunError:
                raise
            except Exception:
                pass
        if time.monotonic() >= deadline:
            raise GalaxyRunError(
                f"Timed out waiting for Galaxy RO-Crate export ({req_id}); "
                "use local `gx export <run_id>` (instant) or retry when Galaxy task queue clears."
            )
        time.sleep(delay)
        delay = min(15.0, delay * 1.5)

    dl_resp = retry_galaxy_call(lambda: gi.make_get_request(f"{gi.url}/short_term_storage/{req_id}", stream=True))
    if getattr(dl_resp, "status_code", 0) != 200:
        raise GalaxyRunError(f"RO-Crate download failed (HTTP {getattr(dl_resp, 'status_code', '?')}).")
    target_zip.parent.mkdir(parents=True, exist_ok=True)
    part = target_zip.parent / f".{target_zip.name}.{os.getpid()}.part"
    try:
        with part.open("wb") as fh:
            for chunk in dl_resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
        os.replace(part, target_zip)
    finally:
        part.unlink(missing_ok=True)
    return target_zip


def poll_job_until_done(
    gi: Any,
    *,
    run_id: str,
    job_id: str,
    history_id: str,
    server_url: str,
    paths: GxPaths,
    update_run_record: bool = True,
    command_label: str = "gx kraken2",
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
                        state.record_run(paths.state_db, run_id, command_label, server_url, status=st, history_id=history_id, job_id=job_id)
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
            state.record_run(paths.state_db, run_id, command_label, server_url, status=last_state or "detached", history_id=history_id, job_id=job_id)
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


def _expand_split_target(template: str, mate: str | None) -> Path:
    """Expand native Kraken2 '#' placeholder into _1/_2 paths (or suffix when absent)."""
    if "#" in template:
        return Path(template.replace("#", f"_{mate}" if mate else ""))
    if mate is None:
        return Path(template)
    p = Path(template)
    suffixes = "".join(p.suffixes)
    stem = p.name[: -len(suffixes)] if suffixes else p.name
    return p.parent / f"{stem}_{mate}{suffixes}"


def extract_split_reads_outputs(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    is_paired: bool,
    classified_out: str | None = None,
    unclassified_out: str | None = None,
) -> list[Path]:
    """Download iuc/kraken2 split_reads FASTQ/FASTA outputs for single or paired runs."""
    if not classified_out and not unclassified_out:
        return []
    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
    outputs = detail.get("outputs") or {}
    collections = detail.get("output_collections") or {}
    saved: list[Path] = []

    specs = (
        ("classified", classified_out, "classified_out_s", "out_classified_paired"),
        ("unclassified", unclassified_out, "unclassified_out_s", "out_unclassified_paired"),
    )
    for label, template, single_key, paired_key in specs:
        if not template:
            continue
        if not is_paired:
            info = outputs.get(single_key)
            if not isinstance(info, dict) or not info.get("id"):
                raise GalaxyRunError(f"Galaxy job {job_id} did not expose {single_key!r} ({label} reads).")
            target = _expand_split_target(template, None)
            download_dataset_atomic(gi, history_id, str(info["id"]), target)
            saved.append(target)
        else:
            col_info = collections.get(paired_key) or outputs.get(paired_key)
            if not isinstance(col_info, dict) or not col_info.get("id"):
                raise GalaxyRunError(f"Galaxy job {job_id} did not expose {paired_key!r} ({label} paired reads).")
            col_detail = retry_galaxy_call(lambda _cid=str(col_info["id"]): gi.dataset_collections.show_dataset_collection(_cid))
            elem_map = {
                str(e.get("element_identifier")): str((e.get("object") or {}).get("id"))
                for e in (col_detail.get("elements") or [])
                if (e.get("object") or {}).get("id")
            }
            for elem_key, mate in (("forward", "1"), ("reverse", "2")):
                if elem_key not in elem_map:
                    raise GalaxyRunError(f"Paired collection {paired_key!r} missing {elem_key!r} element.")
                target = _expand_split_target(template, mate)
                download_dataset_atomic(gi, history_id, elem_map[elem_key], target)
                saved.append(target)
    return saved


def extract_metaphlan_output(
    gi: Any,
    *,
    history_id: str,
    job_id: str,
    target_path: Path,
) -> tuple[str, tuple[str, ...]]:
    """Download MetaPhlAn profile TSV and return (output_hda_id, scratch_hda_ids for cleanup)."""
    detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
    outputs = detail.get("outputs") or {}
    out_info = outputs.get("output_file") or outputs.get("biom_output_file")
    if not isinstance(out_info, dict) or not out_info.get("id"):
        raise GalaxyRunError(f"MetaPhlAn job {job_id} did not expose 'output_file'.")
    out_id = str(out_info["id"])
    download_dataset_atomic(gi, history_id, out_id, target_path)
    scratch_ids = tuple(
        str(outputs[k]["id"])
        for k in ("sam_output_file", "mapout")
        if isinstance(outputs.get(k), dict) and outputs[k].get("id")
    )
    return out_id, scratch_ids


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
    extra_dataset_ids: tuple[str, ...] = (),
    label: str = "Per-read classification file",
) -> str:
    """Enforce consent-gated purge=True policy ('Yes', 'No', 'Don't ask again', 'Remind later')."""
    target_ids: list[str] = []
    if per_read_id:
        target_ids.append(per_read_id)
    for eid in extra_dataset_ids:
        if eid and eid not in target_ids:
            target_ids.append(eid)
    if not target_ids:
        return "nothing_to_purge"

    paths = paths or get_paths()
    config = load_config(paths)
    policy = str(config.get("purge_policy", "ask"))

    live_ids: list[str] = []
    size_bytes = 0
    for tid in target_ids:
        ds = retry_galaxy_call(lambda _tid=tid: gi.histories.show_dataset(history_id, _tid))
        if ds.get("deleted") or ds.get("purged"):
            continue
        live_ids.append(tid)
        size_bytes += int(ds.get("file_size") or 0)
    if not live_ids:
        return "already_purged"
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
            f"\n[bold]Remote Cleanup[/bold]: {label} uses [cyan]{size_gb:.2f} GB[/cyan]{quota_note}."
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
                    f"Purge {size_gb:.2f} GB remote output in history {history_id}",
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
        for tid in live_ids:
            retry_galaxy_call(lambda _tid=tid: gi.histories.delete_dataset(history_id, _tid, purge=True))
        console.print(f"[green]Purged {size_gb:.2f} GB from Galaxy history {history_id}.[/green]")
        return "purged"
    if decision == "remind":
        console.print("[yellow]Reminder saved.[/yellow] Run [bold]gx status[/bold] or [bold]gx clean[/bold] later.")
        return "reminded"
    if prompted:
        console.print(f"[dim]Kept {size_gb:.2f} GB in Galaxy history {history_id}.[/dim]")
    return "kept"
