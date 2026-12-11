"""Offline interactive HTML report visualizer for Kraken2 (+ optional Bracken) outputs."""

from __future__ import annotations

import csv
import html
import math
from pathlib import Path

from gx.local_runner import parse_kraken2_report


def _load_bracken_rows(bracken_path: Path | None) -> list[tuple[str, int, int, float]]:
    """Load valid non-negative finite Bracken rows (name, taxid, new_est_reads, pct)."""
    if bracken_path is None or not bracken_path.exists():
        return []
    by_tid: dict[int, tuple[str, int, int, float]] = {}
    with bracken_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                tid = int(row.get("taxonomy_id") or 0)
                frac = float(row.get("fraction_total_reads") or 0.0)
                reads = int(row.get("new_est_reads") or 0)
                name = (row.get("name") or "").strip()
            except ValueError:
                continue
            if tid <= 0 or not math.isfinite(frac) or frac < 0.0 or reads < 0:
                continue
            pct = round(frac * 100.0, 4)
            if tid not in by_tid:
                by_tid[tid] = (name, tid, reads, pct)
    return list(by_tid.values())


def _load_bracken_fractions(bracken_path: Path | None) -> dict[int, float]:
    """Load species abundance percentages (taxid -> pct) from a Bracken TSV file."""
    return {tid: pct for _name, tid, _reads, pct in _load_bracken_rows(bracken_path)}


def generate_kraken2_html(
    report_path: Path,
    *,
    output_html: Path | None = None,
    bracken_path: Path | None = None,
    title: str | None = None,
) -> Path:
    """Render a self-contained interactive HTML taxonomy + diversity dashboard (<100 ms, offline)."""
    summary = parse_kraken2_report(report_path, top_n=None)
    bracken_rows = _load_bracken_rows(bracken_path)
    bracken_pcts = {tid: pct for _n, tid, _r, pct in bracken_rows}
    out_path = output_html or (
        report_path.with_suffix(".html") if report_path.suffix.lower() in {".report", ".txt", ".tsv"} else Path(f"{report_path}.html")
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    heading = html.escape(title or f"gx Taxonomy Report — {report_path.name}")

    palette = ["#0284c7", "#0d9488", "#2563eb", "#7c3aed", "#db2777", "#ea580c", "#ca8a04", "#16a34a", "#4f46e5", "#64748b"]
    all_species: list[tuple[str, int, float, int, float | None]] = []
    for sp in summary.top_species:
        b_val = bracken_pcts.get(sp.taxid) if bracken_pcts else None
        all_species.append((sp.name, sp.taxid, sp.pct, sp.clade_reads, b_val))

    # Append any Bracken-only species missing from the Kraken2 report
    if bracken_rows:
        seen_ids = {t[1] for t in all_species}
        for name, tid, reads, pct in bracken_rows:
            if tid not in seen_ids:
                all_species.append((name, tid, 0.0, reads, pct))
                seen_ids.add(tid)
        all_species.sort(key=lambda r: (r[4] if r[4] is not None else r[2], r[2]), reverse=True)
    else:
        all_species = all_species[:50]

    bars_html: list[str] = []
    max_pct = max([max(r[2], r[4] or 0.0) for r in all_species] + [1.0])
    for idx, (name, tid, k_pct, _reads, b_pct) in enumerate(all_species[:12]):
        col = palette[idx % len(palette)]
        w_k = min(100.0, (k_pct / max_pct) * 100.0)
        b_row = ""
        if b_pct is not None:
            w_b = min(100.0, (b_pct / max_pct) * 100.0)
            b_row = (
                f'<div class="bar-wrap" title="Bracken: {b_pct:.2f}%">'
                f'<div class="bar bracken" style="width:{w_b:.1f}%"></div>'
                f'<span>Bracken {b_pct:.2f}%</span></div>'
            )
        bars_html.append(
            f'<div class="bar-item"><div class="bar-label">{html.escape(name)} '
            f'<small>(taxid {tid})</small></div>'
            f'<div class="bar-wrap" title="Kraken2: {k_pct:.2f}%">'
            f'<div class="bar" style="width:{w_k:.1f}%;background:{col}"></div>'
            f'<span>Kraken2 {k_pct:.2f}%</span></div>{b_row}</div>'
        )

    rows_html = "\n".join(
        f"<tr><td>{html.escape(name)}</td><td class='num'>{tid}</td><td class='num'>{reads:,}</td>"
        f"<td class='num'>{k_pct:.2f}%</td>"
        + (f"<td class='num'>{(f'{b_pct:.2f}%' if b_pct is not None else '-')}</td>" if bracken_pcts else "")
        + "</tr>"
        for name, tid, k_pct, reads, b_pct in all_species
    )
    bracken_th = "<th class='num'>Bracken %</th>" if bracken_pcts else ""
    uncl_badge = "<span class='warn'>High unclassified (&gt;50%)</span>" if summary.high_unclassified_warning else ""

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{heading}</title>
<style>
body{{font-family:system-ui,-apple-system,sans-serif;margin:0;padding:24px;background:#f8fafc;color:#0f172a}}
main{{max-width:1040px;margin:0 auto;background:#fff;border:1px solid #e2e8f0;border-radius:12px;padding:24px}}
h1{{margin:0 0 6px;font-size:1.35rem}} .sub{{color:#475569;margin:0 0 20px;font-size:.9rem}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-bottom:24px}}
.card{{background:#f1f5f9;border-radius:8px;padding:12px}} .card .k{{font-size:.78rem;color:#475569}}
.card .v{{font-size:1.25rem;font-weight:700;margin-top:4px}} .warn{{background:#fef3c7;color:#92400e;padding:2px 8px;border-radius:99px;font-size:.75rem}}
.bar-item{{margin-bottom:10px}} .bar-label{{font-size:.86rem;font-weight:600;margin-bottom:3px}}
.bar-label small{{color:#64748b;font-weight:400}} .bar-wrap{{display:flex;align-items:center;gap:8px;font-size:.8rem;color:#334155}}
.bar{{height:12px;border-radius:4px;min-width:2px}} .bar.bracken{{background:#0f172a;opacity:.75}}
input{{width:100%;max-width:340px;padding:8px 10px;border:1px solid #cbd5e1;border-radius:6px;margin:18px 0 10px}}
table{{width:100%;border-collapse:collapse;font-size:.88rem}} th,td{{padding:8px 10px;border-bottom:1px solid #e2e8f0;text-align:left}}
th{{background:#f8fafc;color:#334155}} .num{{text-align:right;font-variant-numeric:tabular-nums}}
</style>
</head>
<body><main>
<h1>{heading} {uncl_badge}</h1>
<p class="sub">Generated offline by <code>gx viz</code> with zero data upload.</p>
<div class="cards">
  <div class="card"><div class="k">Total Reads</div><div class="v">{summary.total_reads:,}</div></div>
  <div class="card"><div class="k">Classified</div><div class="v">{summary.classified_pct:.2f}%</div></div>
  <div class="card"><div class="k">Species Richness (S)</div><div class="v">{summary.species_richness}</div></div>
  <div class="card"><div class="k">Shannon H'</div><div class="v">{summary.shannon_index:.3f}</div></div>
  <div class="card"><div class="k">Simpson (1 - D)</div><div class="v">{summary.simpson_index:.3f}</div></div>
</div>
<h2>Top Species Abundance</h2>
{"".join(bars_html) or "<p>No species-level hits detected.</p>"}
<input id="q" type="search" placeholder="Filter species or taxid..." oninput="filterRows()">
<table id="tbl">
<thead><tr><th>Species</th><th class="num">TaxID</th><th class="num">Reads</th><th class="num">Kraken2 %</th>{bracken_th}</tr></thead>
<tbody>{rows_html}</tbody>
</table>
</main>
<script>
function filterRows(){{const v=document.getElementById('q').value.toLowerCase();for(const r of document.querySelectorAll('#tbl tbody tr')){{r.style.display=r.textContent.toLowerCase().includes(v)?'':'none';}}}}
</script>
</body></html>"""
    out_path.write_text(page, encoding="utf-8")
    return out_path
