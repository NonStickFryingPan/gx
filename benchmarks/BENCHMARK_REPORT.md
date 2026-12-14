# `gx-*` — Empirical Benchmark Report (`BENCHMARK_REPORT.md`)

**Test Workstation**: Windows WSL2 laptop (`7.6 GB` total RAM, `5.1 GB` usable RAM, `20` logical cores, `919 GB` SSD free)  
**Remote Cloud Backend**: Galaxy Europe (`usegalaxy.eu`, Galaxy `26.1.3.dev0`)  
**Accuracy Script**: [`benchmarks/score_zymo.py`](score_zymo.py)

---

## 1. ZymoBIOMICS D6300 (`ERR2984773`, `8,785,731` Pairs, `1.96 GB` Compressed)

Ground truth: *Nicholls et al. (2019), GigaScience* (`8` bacteria at `12%` DNA each + `2` yeasts at `2%` DNA each; **zero human DNA**).

| Metric | Local Workstation (`5.1 GB` usable) | `gx-kraken2` (`standard-8`) | `gx-kraken2` (`pluspf`, Raw Kraken 2) | **`gx-kraken2` (`pluspf + --bracken`)** |
| :--- | :---: | :---: | :---: | :---: |
| **DB Disk / Safe RAM Need** | `109–116 GB` / `218 GB` (`Exit 137` OOM) | `7.5 GB` / `14.9 GB` remote | `116.1 GB` / `218.4 GB` remote | **`116.1 GB` / `218.4 GB` remote** |
| **Client Upload / DB Download** | Cannot run | **`0 MB` / `0 GB`** | **`0 MB` / `0 GB`** | **`0 MB` / `0 GB`** (`364 KB` reports down) |
| **Wall Time / Client Max RSS** | Crashes | `17m 45s` / `<100 MB` | `34m 26s` / **`72.5 MB`** | **`34m 26s`** / **`72.5 MB` (`74,280 KB`)** |
| **Read Classification Rate** | — | `96.09%` | **`99.92%`** (`8,778,365` reads) | **`99.92%`** |
| **Shannon `H'` / Simpson `1-D`** | — | `1.869` / `0.803` | `2.248` / `0.862` | **`2.248` / `0.862`** (`ln(10)=2.302`) |
| **Species Recall vs. D6300 Truth** | — | `8 / 10` (0 yeasts) | **`10 / 10`** (both yeasts found) | **`10 / 10` (Top 10 rows = exact 10 strains)** |
| **Species Bray-Curtis (Strict)** | — | `0.572` (`r = 0.479`) | `0.591` (`r = 0.415`) | **`0.857`** (`r = 0.679`) |
| **Species Bray-Curtis (`ATCC 6633`\*)** | — | `0.572` (`r = 0.479`) | `0.687` (`r = 0.543`) | **`0.922` (`L1 = 15.38%`, `r = 0.915`)** |

*\*RefSeq 2024 promotes Zymo strain `ATCC 6633` from `Bacillus subtilis` to `Bacillus spizizenii` (`11.31%` Bracken + `0.225%` `B. subtilis` = `11.53%` vs. `12.00%` truth). Automated remote cleanup verified purging `1.25 GB` of intermediate datasets (`purge=True`).*

- **Interactive Offline Dashboards**: [`docs/zymo_std8_viz.html`](../docs/zymo_std8_viz.html) · [`docs/zymo_pluspf_viz.html`](../docs/zymo_pluspf_viz.html)
- **Saved Outputs**: [`zymo_err2984773.report`](zymo_err2984773.report), [`zymo_err2984773_pluspf.report`](zymo_err2984773_pluspf.report), [`zymo_err2984773_pluspf.bracken.tsv`](zymo_err2984773_pluspf.bracken.tsv)

---

## 2. Smart Small-Workload Routing (Avoid Unnecessary Cloud Queues)

When a small dataset and reference index fit within the user's usable local RAM, remote execution adds Galaxy scheduler queue overhead with no compute benefit. `gx` checks local RAM, Linux cgroup limits, disk space, and local binary/DB availability in under 10 ms before executing: if the local tool and database fit, it runs locally automatically; if RAM fits but the local tool or database is not installed, `gx` notifies the user that local execution would be faster and asks whether to proceed to Galaxy cloud anyway.

Next benchmark phase (Month 3) focuses exclusively on heavy metagenomic workloads where cloud offload provides clear speedups or prevents OOM crashes (`MetaPhlAn 4` `47.0 GB` index, `Hostile` `3.9 GB` depletion, `MEGAHIT` assembly, and `ERR2935805` / `SRR12324253`).

---

## 3. Client Performance & Pre-Flight Telemetry

| Component Measured | Measured Performance | Source |
| :--- | :--- | :--- |
| **CLI Lazy Import (`import gx.cli`)** | **`30.9 ms`**, `0` eager `bioblend`/`rich`/`psutil` imports | Direct Python import benchmark |
| **FASTQ Pre-Flight (`preflight_fastq`)** | **`7.07 ms`**, **`344.5 KB`** peak traced RAM on ~44.8 MB raw FASTQ | `tests` / local benchmark probe |
| **Report Parser (`parse_kraken2_report`)** | **`27.55 ms`**, **`1,094.2 KB`** peak traced RAM (`4,438` lines) | [`src/gx/local_runner.py`](../src/gx/local_runner.py) |
| **Dry-Run Peak Process RSS (`pluspf --bracken`)** | **`47.1 MB`** (`48,276 KB`) in `0.25 s` | `/usr/bin/time` |
| **Full Live Cloud Run Peak RSS (`34m 26s`)** | **`72.5 MB`** (`74,280 KB`) (`>1,500×` offload vs `116 GB` DB) | `/usr/bin/time` |

---

## 4. Campus Bandwidth Multiplier (40-Student SINES Lab)

Running `ERR2984773` (`1.96 GB`) + `PlusPF` (`2026-10`: `89.7 GB` tar / `116.1 GB` unpacked) + `Bracken` across **40 student laptops (`8–16 GB` RAM)**:
- **Naive Local Setup**: `40 × 91.66 GB` = **`3,666.4 GB` (`3.67 TB`)** WAN traffic $\rightarrow$ **`0%` completion** (`Exit 137` OOM).
- **`gx-*` (`--ena` + CVMFS)**: **`0 MB` uploaded + `14.6 MB` total reports down** (`40 × (335 + 29) KB`) $\rightarrow$ **`>250,000×` WAN savings** and **`100%` completion**.
