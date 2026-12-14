"""Score Kraken2 (.report) and Bracken (.tsv) runs against ZymoBIOMICS D6300 truth."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from gx.local_runner import parse_kraken2_report

# Published genomic DNA theoretical proportions (%) — Nicholls et al. 2019 (GigaScience giz043)
ZYMO_D6300_GENUS_PCT: dict[str, float] = {
    "Pseudomonas": 12.0,
    "Escherichia": 12.0,
    "Salmonella": 12.0,
    "Limosilactobacillus": 12.0,
    "Enterococcus": 12.0,
    "Staphylococcus": 12.0,
    "Listeria": 12.0,
    "Bacillus": 12.0,
    "Saccharomyces": 2.0,
    "Cryptococcus": 2.0,
}

ZYMO_D6300_SPECIES_PCT: dict[str, float] = {
    "Pseudomonas aeruginosa": 12.0,
    "Escherichia coli": 12.0,
    "Salmonella enterica": 12.0,
    "Limosilactobacillus fermentum": 12.0,
    "Enterococcus faecalis": 12.0,
    "Staphylococcus aureus": 12.0,
    "Listeria monocytogenes": 12.0,
    "Bacillus subtilis": 12.0,
    "Saccharomyces cerevisiae": 2.0,
    "Cryptococcus neoformans": 2.0,
}


def compute_accuracy_metrics(truth: dict[str, float], observed: dict[str, float]) -> dict[str, float]:
    """Compute Recall, L1 Error (%), Bray-Curtis similarity, and Pearson correlation."""
    tp = sum(1 for k in truth if observed.get(k, 0.0) > 0.0)
    l1 = sum(abs(truth[k] - observed.get(k, 0.0)) for k in truth)
    den = sum(truth[k] + observed.get(k, 0.0) for k in truth)
    bc_sim = 1.0 - (l1 / den) if den > 0 else 0.0
    mx = sum(truth.values()) / len(truth)
    my = sum(observed.get(k, 0.0) for k in truth) / len(truth)
    cov = sum((truth[k] - mx) * (observed.get(k, 0.0) - my) for k in truth)
    sx = math.sqrt(sum((truth[k] - mx) ** 2 for k in truth))
    sy = math.sqrt(sum((observed.get(k, 0.0) - my) ** 2 for k in truth))
    pearson_r = cov / (sx * sy) if sx and sy else 0.0
    return {
        "tp": float(tp),
        "total": float(len(truth)),
        "recall_pct": (100.0 * tp / len(truth)),
        "l1_error": l1,
        "bray_curtis_sim": bc_sim,
        "pearson_r": pearson_r,
    }


def load_kraken2_ranks(report_path: Path) -> tuple[dict[str, float], dict[str, float]]:
    """Extract (genus_pct, species_pct) dicts directly from raw Kraken2 report."""
    obs_g: dict[str, float] = {}
    obs_s: dict[str, float] = {}
    for line in report_path.read_text(encoding="utf-8", errors="replace").splitlines():
        cols = line.split("\t")
        if len(cols) != 6:
            continue
        pct = float(cols[0].strip())
        rank = cols[3].strip()
        name = cols[5].strip()
        if rank == "G" and name not in obs_g:
            obs_g[name] = pct
        elif rank == "S" and name not in obs_s:
            obs_s[name] = pct
    return obs_g, obs_s


def load_bracken_species(bracken_path: Path) -> dict[str, float]:
    """Extract species % from Bracken abundance output."""
    obs: dict[str, float] = {}
    with bracken_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = (row.get("name") or "").strip()
            try:
                obs[name] = float(row.get("fraction_total_reads") or 0.0) * 100.0
            except ValueError:
                continue
    return obs


def reconcile_synonyms(obs: dict[str, float]) -> dict[str, float]:
    """Combine ZymoBIOMICS ATCC 6633 RefSeq reclassification (B. subtilis + B. spizizenii)."""
    out = dict(obs)
    out["Bacillus subtilis"] = out.get("Bacillus subtilis", 0.0) + out.get("Bacillus spizizenii", 0.0)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Score Kraken2/Bracken outputs against ZymoBIOMICS D6300 truth.")
    parser.add_argument("report", type=Path, help="Path to Kraken2 .report file")
    parser.add_argument("--bracken", type=Path, default=None, help="Optional Bracken .tsv output")
    args = parser.parse_args()

    summary = parse_kraken2_report(args.report)
    obs_g, obs_s = load_kraken2_ranks(args.report)
    mg = compute_accuracy_metrics(ZYMO_D6300_GENUS_PCT, obs_g)
    ms = compute_accuracy_metrics(ZYMO_D6300_SPECIES_PCT, obs_s)
    ms_rec = compute_accuracy_metrics(ZYMO_D6300_SPECIES_PCT, reconcile_synonyms(obs_s))

    print(
        f"Report: {args.report.name} | Total={summary.total_reads:,} | "
        f"Classified={summary.classified_pct:.2f}% | Richness={summary.species_richness} | "
        f"Shannon={summary.shannon_index:.3f} | Simpson={summary.simpson_index:.3f}"
    )
    print(
        f"Kraken2 Genus  : Recall={int(mg['tp'])}/{int(mg['total'])} | L1={mg['l1_error']:.2f}% | "
        f"Bray-Curtis={mg['bray_curtis_sim']:.3f} | r={mg['pearson_r']:.3f}"
    )
    print(
        f"Kraken2 Species (strict):     Recall={int(ms['tp'])}/{int(ms['total'])} | L1={ms['l1_error']:.2f}% | "
        f"Bray-Curtis={ms['bray_curtis_sim']:.3f} | r={ms['pearson_r']:.3f}"
    )
    print(
        f"Kraken2 Species (ATCC6633*):  Recall={int(ms_rec['tp'])}/{int(ms_rec['total'])} | L1={ms_rec['l1_error']:.2f}% | "
        f"Bray-Curtis={ms_rec['bray_curtis_sim']:.3f} | r={ms_rec['pearson_r']:.3f}"
    )
    if args.bracken and args.bracken.exists():
        obs_b = load_bracken_species(args.bracken)
        mb = compute_accuracy_metrics(ZYMO_D6300_SPECIES_PCT, obs_b)
        mb_rec = compute_accuracy_metrics(ZYMO_D6300_SPECIES_PCT, reconcile_synonyms(obs_b))
        print(
            f"Bracken Species (strict):     Recall={int(mb['tp'])}/{int(mb['total'])} | L1={mb['l1_error']:.2f}% | "
            f"Bray-Curtis={mb['bray_curtis_sim']:.3f} | r={mb['pearson_r']:.3f}"
        )
        print(
            f"Bracken Species (ATCC6633*):  Recall={int(mb_rec['tp'])}/{int(mb_rec['total'])} | L1={mb_rec['l1_error']:.2f}% | "
            f"Bray-Curtis={mb_rec['bray_curtis_sim']:.3f} | r={mb_rec['pearson_r']:.3f}"
        )


if __name__ == "__main__":
    main()
