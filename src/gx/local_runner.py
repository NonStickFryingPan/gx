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


def render_kraken2_summary(summary: Kraken2Summary, *, sample_label: str = "") -> None:
    """Render Kraken2 classification and alpha-diversity summary via rich."""
    from rich.console import Console
    from rich.table import Table

    console = Console()
    header = f"Kraken2 Summary ({sample_label})" if sample_label else "Kraken2 Summary"
    console.print(
        f"\n[bold]{header}[/bold] | Total: {summary.total_reads:,} | "
        f"Classified: [green]{summary.classified_pct:.2f}%[/green] ({summary.classified_reads:,}) | "
        f"Unclassified: {summary.unclassified_pct:.2f}% | "
        f"Richness (S): {summary.species_richness} | Shannon H': {summary.shannon_index:.3f} | Simpson 1-D: {summary.simpson_index:.3f}"
    )
    if summary.high_unclassified_warning:
        console.print(
            "[yellow]Diagnostic Warning:[/yellow] >50% reads unclassified. Check database scope (e.g., Standard vs Viral) or host DNA."
        )

    if not summary.top_species:
        console.print("[yellow]No species-level hits reported.[/yellow]")
        return

    table = Table()
    table.add_column("% Reads", justify="right", style="cyan")
    table.add_column("Clade Reads", justify="right")
    table.add_column("TaxID", justify="right")
    table.add_column("Species")
    for sp in summary.top_species:
        table.add_row(f"{sp.pct:.2f}%", f"{sp.clade_reads:,}", str(sp.taxid), sp.name)
    console.print(table)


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
