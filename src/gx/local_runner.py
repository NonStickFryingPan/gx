"""Tier 1 pure-Python local post-processing (Kraken2 report parser, alpha diversity, TSV & rich summary)."""

from __future__ import annotations

import math
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class TaxonEntry:
    """One taxon row from a Kraken2 standard report."""

    pct: float
    clade_reads: int
    taxon_reads: int
    rank_code: str
    taxid: int
    name: str


@dataclass(frozen=True)
class Kraken2Summary:
    """Parsed summary metrics and top taxa from a Kraken2 report."""

    total_reads: int
    classified_reads: int
    unclassified_reads: int
    classified_pct: float
    unclassified_pct: float
    species_richness: int
    shannon_index: float
    simpson_index: float
    top_species: tuple[TaxonEntry, ...]
    top_genera: tuple[TaxonEntry, ...]
    high_unclassified_warning: bool
    is_mpa: bool = False


def parse_kraken2_report(report_path: Path, *, top_n: int | None = 10) -> Kraken2Summary:
    """Parse a 6-col, 8-col minimizer, or 2-col MPA Kraken2 report and compute alpha diversity."""
    if not report_path.exists():
        raise FileNotFoundError(f"Kraken2 report not found: {report_path}")
    if top_n is not None and top_n < 0:
        raise ValueError("top_n must be non-negative or None.")

    unclassified_reads = 0
    unclassified_pct = 0.0
    classified_reads = 0
    classified_pct = 0.0
    species: list[TaxonEntry] = []
    genera: list[TaxonEntry] = []
    mpa_rows: list[tuple[str, int]] = []
    std_rows_seen = False

    for raw_line in report_path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = raw_line.split("\t")
        if len(parts) == 2:
            try:
                mpa_reads = int(parts[1].strip())
            except ValueError:
                continue
            if mpa_reads >= 0:
                mpa_rows.append((parts[0].strip(), mpa_reads))
            continue
        if len(parts) < 6:
            continue
        try:
            pct = float(parts[0].strip())
            clade_reads = int(parts[1].strip())
            taxon_reads = int(parts[2].strip())
            if len(parts) >= 8 and parts[3].strip().lstrip("-").isdigit() and parts[4].strip().lstrip("-").isdigit():
                rank_code = parts[5].strip()
                taxid = int(parts[6].strip())
                name = parts[7].strip()
            else:
                rank_code = parts[3].strip()
                taxid = int(parts[4].strip())
                name = parts[5].strip()
        except ValueError:
            continue
        if not math.isfinite(pct) or clade_reads < 0 or taxon_reads < 0:
            continue
        std_rows_seen = True

        entry = TaxonEntry(pct, clade_reads, taxon_reads, rank_code, taxid, name)
        if rank_code == "U" or taxid == 0:
            unclassified_reads = clade_reads
            unclassified_pct = pct
        elif rank_code == "R" or taxid == 1:
            classified_reads = clade_reads
            classified_pct = pct
        elif rank_code == "S" and clade_reads > 0:
            species.append(entry)
        elif rank_code == "G" and clade_reads > 0:
            genera.append(entry)

    is_mpa = bool(mpa_rows) and not std_rows_seen
    if is_mpa:
        for taxon_path, mpa_reads in mpa_rows:
            if mpa_reads <= 0:
                continue
            leaf = taxon_path.rsplit("|", 1)[-1].strip()
            if leaf.startswith("s__"):
                species.append(TaxonEntry(0.0, mpa_reads, mpa_reads, "S", 0, leaf[3:].replace("_", " ")))
        classified_reads = sum(r for _, r in mpa_rows if "|" not in _ and not _.startswith("unclassified")) or sum(
            e.clade_reads for e in species
        )

    total_reads = unclassified_reads + classified_reads
    if total_reads > 0:
        classified_pct = (100.0 * classified_reads) / total_reads
        unclassified_pct = (100.0 * unclassified_reads) / total_reads
    else:
        classified_pct = 0.0
        unclassified_pct = 0.0

    species.sort(key=lambda e: e.clade_reads, reverse=True)
    genera.sort(key=lambda e: e.clade_reads, reverse=True)

    species_total = sum(e.clade_reads for e in species)
    shannon = 0.0
    simpson = 0.0
    if species_total > 0:
        sum_sq = 0.0
        for e in species:
            p = e.clade_reads / species_total
            shannon -= p * math.log(p)
            sum_sq += p * p
        shannon = 0.0 if shannon <= 0.0 else shannon
        simpson = 0.0 if (1.0 - sum_sq) <= 0.0 else (1.0 - sum_sq)

    sp_slice = species if top_n is None else species[:top_n]
    gn_slice = genera if top_n is None else genera[:top_n]

    return Kraken2Summary(
        total_reads=total_reads,
        classified_reads=classified_reads,
        unclassified_reads=unclassified_reads,
        classified_pct=round(classified_pct, 2),
        unclassified_pct=round(unclassified_pct, 2),
        species_richness=len(species),
        shannon_index=round(shannon, 4),
        simpson_index=round(simpson, 4),
        top_species=tuple(sp_slice),
        top_genera=tuple(gn_slice),
        high_unclassified_warning=unclassified_pct > 50.0,
        is_mpa=is_mpa,
    )


def write_summary_tsv(summary: Kraken2Summary, out_path: Path) -> None:
    """Write a clean species summary TSV alongside the untouched raw Kraken2 report."""
    lines = ["rank\ttaxid\tname\tclade_reads\tpct_total"]
    for sp in summary.top_species:
        lines.append(f"{sp.rank_code}\t{sp.taxid}\t{sp.name}\t{sp.clade_reads}\t{sp.pct:.2f}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_kraken2_summary(
    summary: Kraken2Summary,
    *,
    sample_label: str = "",
    console: Any | None = None,
) -> None:
    """Render Kraken2 classification and alpha-diversity summary via rich."""
    from rich.console import Console
    from rich.table import Table

    con = console if console is not None else Console()
    header = f"Kraken2 Summary ({sample_label})" if sample_label else "Kraken2 Summary"
    con.print(
        f"\n[bold]{header}[/bold] | Total: {summary.total_reads:,} | "
        f"Classified: [green]{summary.classified_pct:.2f}%[/green] ({summary.classified_reads:,}) | "
        f"Unclassified: {summary.unclassified_pct:.2f}% | "
        f"Richness (S): {summary.species_richness} | Shannon H': {summary.shannon_index:.3f} | Simpson 1-D: {summary.simpson_index:.3f}"
    )
    if summary.high_unclassified_warning:
        con.print(
            "[yellow]Diagnostic Warning:[/yellow] >50% reads unclassified. Check database scope (e.g., Standard vs Viral) or host DNA."
        )

    if not summary.top_species:
        con.print("[yellow]No species-level hits reported.[/yellow]")
        return

    table = Table()
    table.add_column("% Reads", justify="right", style="cyan")
    table.add_column("Clade Reads", justify="right")
    table.add_column("TaxID", justify="right")
    table.add_column("Species")
    for sp in summary.top_species:
        table.add_row(f"{sp.pct:.2f}%", f"{sp.clade_reads:,}", str(sp.taxid), sp.name)
    con.print(table)


def run_local_kraken2(
    kraken2_bin: str,
    *,
    local_db: Path,
    r1: Path,
    r2: Path | None,
    report_out: Path,
    threads: int = 2,
    use_names: bool = True,
    confidence: float = 0.0,
    min_base_quality: int = 0,
    minimum_hit_groups: int = 2,
    quick: bool = False,
    memory_mapping: bool = False,
    gzip_compressed: bool = False,
    use_mpa_style: bool = False,
    report_zero_counts: bool = False,
    report_minimizer_data: bool = False,
    classifications_out: Path | None = None,
) -> None:
    """Execute local kraken2 binary when local resources fit or --force-local is set."""
    report_out.parent.mkdir(parents=True, exist_ok=True)
    if classifications_out is not None:
        classifications_out.parent.mkdir(parents=True, exist_ok=True)

    cmd = [kraken2_bin, "--db", str(local_db), "--threads", str(threads), "--report", str(report_out)]
    if use_names:
        cmd.append("--use-names")
    if confidence > 0.0:
        cmd.extend(["--confidence", str(confidence)])
    if min_base_quality > 0:
        cmd.extend(["--minimum-base-quality", str(min_base_quality)])
    if minimum_hit_groups != 2:
        cmd.extend(["--minimum-hit-groups", str(minimum_hit_groups)])
    if quick:
        cmd.append("--quick")
    if memory_mapping:
        cmd.append("--memory-mapping")
    if use_mpa_style:
        cmd.append("--use-mpa-style")
    if report_zero_counts:
        cmd.append("--report-zero-counts")
    if report_minimizer_data:
        cmd.append("--report-minimizer-data")
    if gzip_compressed or r1.name.lower().endswith(".gz"):
        cmd.append("--gzip-compressed")
    if r2 is not None:
        cmd.extend(["--paired", str(r1), str(r2)])
    else:
        cmd.append(str(r1))
    cmd.extend(["--output", str(classifications_out) if classifications_out is not None else os.devnull])
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"Local kraken2 failed (exit {res.returncode}): {res.stderr.strip()[:400]}")


@dataclass(frozen=True)
class MetaphlanTaxon:
    """One taxon row from a MetaPhlAn 4 relative-abundance profile."""

    clade_name: str
    ncbi_tax_id: str
    relative_abundance: float
    name: str
    rank: str


@dataclass(frozen=True)
class MetaphlanSummary:
    """Parsed summary metrics and top species/SGBs from a MetaPhlAn 4 profile."""

    classified_pct: float
    unclassified_pct: float
    species_richness: int
    shannon_index: float
    simpson_index: float
    top_species: tuple[MetaphlanTaxon, ...]
    high_unclassified_warning: bool


def parse_metaphlan_profile(profile_path: Path, *, top_n: int | None = 10) -> MetaphlanSummary:
    """Parse a MetaPhlAn 4 TSV profile and compute species alpha diversity (excludes SGB double-counting)."""
    if not profile_path.exists():
        raise FileNotFoundError(f"MetaPhlAn profile not found: {profile_path}")
    if top_n is not None and top_n < 0:
        raise ValueError("top_n must be non-negative or None.")

    unclassified_pct = 0.0
    species: list[MetaphlanTaxon] = []
    sgbs: list[MetaphlanTaxon] = []

    for raw_line in profile_path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = raw_line.split("\t")
        if len(parts) < 3:
            continue
        clade = parts[0].strip()
        taxid = parts[1].strip()
        try:
            rel_ab = float(parts[2].strip())
        except ValueError:
            continue
        if not math.isfinite(rel_ab) or rel_ab < 0.0:
            continue
        if clade.upper() == "UNCLASSIFIED":
            unclassified_pct = rel_ab
            continue
        if rel_ab <= 0.0:
            continue
        leaf = clade.rsplit("|", 1)[-1].strip()
        if leaf.startswith("s__"):
            species.append(MetaphlanTaxon(clade, taxid, rel_ab, leaf[3:].replace("_", " "), "S"))
        elif leaf.startswith("t__"):
            sgbs.append(MetaphlanTaxon(clade, taxid, rel_ab, leaf[3:].replace("_", " "), "T"))

    target_rows = species if species else sgbs
    target_rows.sort(key=lambda e: e.relative_abundance, reverse=True)
    ab_total = sum(e.relative_abundance for e in target_rows)
    if unclassified_pct > 0.0:
        classified_pct = max(0.0, 100.0 - unclassified_pct)
    else:
        classified_pct = min(100.0, ab_total)
        unclassified_pct = max(0.0, 100.0 - classified_pct)

    shannon = 0.0
    simpson = 0.0
    if ab_total > 0.0:
        sum_sq = 0.0
        for e in target_rows:
            p = e.relative_abundance / ab_total
            shannon -= p * math.log(p)
            sum_sq += p * p
        shannon = 0.0 if shannon <= 0.0 else shannon
        simpson = 0.0 if (1.0 - sum_sq) <= 0.0 else (1.0 - sum_sq)

    sp_slice = target_rows if top_n is None else target_rows[:top_n]
    return MetaphlanSummary(
        classified_pct=round(classified_pct, 2),
        unclassified_pct=round(unclassified_pct, 2),
        species_richness=len(target_rows),
        shannon_index=round(shannon, 4),
        simpson_index=round(simpson, 4),
        top_species=tuple(sp_slice),
        high_unclassified_warning=unclassified_pct > 50.0,
    )


def write_metaphlan_summary_tsv(summary: MetaphlanSummary, out_path: Path) -> None:
    """Write a compact species summary TSV alongside the raw MetaPhlAn profile."""
    lines = ["rank\tncbi_tax_id\tname\trelative_abundance"]
    for sp in summary.top_species:
        lines.append(f"{sp.rank}\t{sp.ncbi_tax_id}\t{sp.name}\t{sp.relative_abundance:.5f}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_metaphlan_summary(
    summary: MetaphlanSummary,
    *,
    sample_label: str = "",
    console: Any | None = None,
) -> None:
    """Render MetaPhlAn 4 profile and alpha-diversity summary via rich."""
    from rich.console import Console
    from rich.table import Table

    con = console if console is not None else Console()
    header = f"MetaPhlAn Summary ({sample_label})" if sample_label else "MetaPhlAn Summary"
    con.print(
        f"\n[bold]{header}[/bold] | Classified: [green]{summary.classified_pct:.2f}%[/green] | "
        f"Unclassified: {summary.unclassified_pct:.2f}% | "
        f"Richness (S): {summary.species_richness} | Shannon H': {summary.shannon_index:.3f} | Simpson 1-D: {summary.simpson_index:.3f}"
    )
    if summary.high_unclassified_warning:
        con.print(
            "[yellow]Diagnostic Warning:[/yellow] >50% unclassified. Check read length, sequencing depth, or database version."
        )
    if not summary.top_species:
        con.print("[yellow]No species-level hits reported.[/yellow]")
        return

    table = Table()
    table.add_column("Rel. Abund.", justify="right", style="cyan")
    table.add_column("Rank", justify="center")
    table.add_column("NCBI TaxID", justify="right")
    table.add_column("Species / SGB")
    for sp in summary.top_species:
        table.add_row(f"{sp.relative_abundance:.3f}%", sp.rank, sp.ncbi_tax_id or "-", sp.name)
    con.print(table)


def run_local_metaphlan(
    metaphlan_bin: str,
    *,
    r1: Path,
    r2: Path | None,
    output_path: Path,
    db_dir: Path | None = None,
    index: str | None = None,
    nproc: int = 2,
    analysis_type: str = "rel_ab",
    tax_lev: str = "a",
    read_min_len: int = 70,
    bt2_ps: str = "very-sensitive",
    skip_unclassified: bool = False,
) -> None:
    """Execute local MetaPhlAn 4 binary when local hardware fits or --force-local is set."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    input_arg = f"{r1},{r2}" if r2 is not None else str(r1)
    mapout = output_path.with_suffix(".bowtie2.bz2")
    cmd = [
        metaphlan_bin,
        input_arg,
        "--input_type",
        "fastq",
        "--nproc",
        str(max(1, nproc)),
        "--read_min_len",
        str(read_min_len),
        "--bt2_ps",
        bt2_ps,
        "-t",
        analysis_type,
        "--tax_lev",
        tax_lev,
        "--mapout",
        str(mapout),
        "-o",
        str(output_path),
    ]
    if db_dir is not None:
        cmd.extend(["--db_dir", str(db_dir)])
    if index:
        cmd.extend(["-x", index])
    if skip_unclassified:
        cmd.append("--skip_unclassified_estimation")
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"Local metaphlan failed (exit {res.returncode}): {res.stderr.strip()[:400]}")


def parse_fastp_json(json_path: Path) -> dict[str, Any]:
    """Extract read/base counts, Q30 rate, GC, and duplication rate from a fastp JSON report."""
    import json

    data = json.loads(json_path.read_text(encoding="utf-8"))
    summary = data.get("summary") or {}
    before = summary.get("before_filtering") or {}
    after = summary.get("after_filtering") or {}
    dup = data.get("duplication") or {}
    return {
        "reads_before": int(before.get("total_reads") or 0),
        "reads_after": int(after.get("total_reads") or 0),
        "bases_after": int(after.get("total_bases") or 0),
        "q30_rate_after": round(float(after.get("q30_rate") or 0.0) * 100.0, 2),
        "gc_pct_after": round(float(after.get("gc_content") or 0.0) * 100.0, 2),
        "duplication_pct": round(float(dup.get("rate") or 0.0) * 100.0, 2),
    }


def parse_quast_tabular(tabular_path: Path) -> dict[str, Any]:
    """Parse MetaQUAST/QUAST report.tsv into key assembly quality metrics."""
    metrics: dict[str, Any] = {}
    for line in tabular_path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        key, val = parts[0].strip(), parts[1].strip()
        if key in {"# contigs", "# contigs (>= 0 bp)", "Total length", "Largest contig", "N50", "L50", "GC (%)"}:
            try:
                metrics[key] = float(val) if "." in val else int(val)
            except ValueError:
                metrics[key] = val
    return metrics


def parse_amrfinder_tsv(report_path: Path) -> dict[str, Any]:
    """Summarize AMRFinderPlus hits (total count, unique genes, drug classes, contigs)."""
    lines = [ln for ln in report_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) <= 1:
        return {"hits": 0, "genes": [], "classes": [], "contigs": []}
    headers = [h.strip() for h in lines[0].split("\t")]
    idx_gene = headers.index("Gene symbol") if "Gene symbol" in headers else (headers.index("Element symbol") if "Element symbol" in headers else -1)
    idx_class = headers.index("Class") if "Class" in headers else -1
    idx_ctg = headers.index("Contig id") if "Contig id" in headers else -1
    genes: set[str] = set()
    classes: set[str] = set()
    contigs: set[str] = set()
    hits = 0
    for ln in lines[1:]:
        cols = ln.split("\t")
        hits += 1
        if 0 <= idx_gene < len(cols) and cols[idx_gene].strip():
            genes.add(cols[idx_gene].strip())
        if 0 <= idx_class < len(cols) and cols[idx_class].strip():
            classes.add(cols[idx_class].strip())
        if 0 <= idx_ctg < len(cols) and cols[idx_ctg].strip():
            contigs.add(cols[idx_ctg].strip())
    return {"hits": hits, "genes": sorted(genes), "classes": sorted(classes), "contigs": sorted(contigs)}


def parse_abricate_tsv(report_path: Path) -> dict[str, Any]:
    """Summarize ABRicate hits (total count, unique genes, databases, resistance classes)."""
    lines = [ln for ln in report_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) <= 1:
        return {"hits": 0, "genes": [], "databases": [], "resistance": []}
    headers = [h.strip().lstrip("#") for h in lines[0].split("\t")]
    idx_gene = headers.index("GENE") if "GENE" in headers else -1
    idx_db = headers.index("DATABASE") if "DATABASE" in headers else -1
    idx_res = headers.index("RESISTANCE") if "RESISTANCE" in headers else -1
    genes: set[str] = set()
    dbs: set[str] = set()
    res_set: set[str] = set()
    hits = 0
    for ln in lines[1:]:
        cols = ln.split("\t")
        hits += 1
        if 0 <= idx_gene < len(cols) and cols[idx_gene].strip():
            genes.add(cols[idx_gene].strip())
        if 0 <= idx_db < len(cols) and cols[idx_db].strip():
            dbs.add(cols[idx_db].strip())
        if 0 <= idx_res < len(cols) and cols[idx_res].strip():
            res_set.add(cols[idx_res].strip())
    return {"hits": hits, "genes": sorted(genes), "databases": sorted(dbs), "resistance": sorted(res_set)}


def parse_checkm2_quality(quality_path: Path) -> dict[str, Any]:
    """Count total, high-quality (MIMAG >=90% comp / <=5% cont), and medium-quality MAGs."""
    lines = [ln for ln in quality_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) <= 1:
        return {"total_bins": 0, "hq_mags": 0, "mq_mags": 0, "lq_bins": 0}
    headers = [h.strip() for h in lines[0].split("\t")]
    idx_comp = headers.index("Completeness") if "Completeness" in headers else 1
    idx_cont = headers.index("Contamination") if "Contamination" in headers else 2
    total = hq = mq = lq = 0
    for ln in lines[1:]:
        cols = ln.split("\t")
        if max(idx_comp, idx_cont) >= len(cols):
            continue
        try:
            comp = float(cols[idx_comp])
            cont = float(cols[idx_cont])
        except ValueError:
            continue
        if not (math.isfinite(comp) and math.isfinite(cont)):
            continue
        total += 1
        if comp >= 90.0 and cont <= 5.0:
            hq += 1
        elif comp >= 50.0 and cont <= 10.0:
            mq += 1
        else:
            lq += 1
    return {"total_bins": total, "hq_mags": hq, "mq_mags": mq, "lq_bins": lq}
