# `gx-*` — Empirical Benchmark Report (`BENCHMARK_REPORT.md`)

**Test Workstation**: Windows WSL2 laptop (`7.6 GB` total RAM, `5.1 GB` usable RAM, `20` logical cores, `919 GB` SSD free)  
**Remote Cloud Backend**: Galaxy Europe (`usegalaxy.eu`, Galaxy `26.1.3.dev0`)  
**Accuracy Script**: [`benchmarks/score_zymo.py`](score_zymo.py)

---

## 1. ZymoBIOMICS D6300 (`ERR2984773`, `8,785,731` Pairs, `1.96 GB` Compressed)

Ground truth: *Nicholls et al. (2019), GigaScience* (`8` bacteria at `12%` DNA each + `2` yeasts at `2%` DNA each; **zero human DNA**).

| Metric | Local Workstation (`5.1 GB` usable) | `gx-kraken2` (`standard-8`) | `gx-kraken2` (`pluspf`, Raw) | **`gx-kraken2` (`pluspf + --bracken`)** | **`gx-metaphlan` (`mpa-vjun23`)** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **DB Disk / Safe RAM Need** | `109–116 GB` / `218 GB` (`Exit 137` OOM) | `7.5 GB` / `14.9 GB` remote | `116.1 GB` / `218.4 GB` remote | **`116.1 GB` / `218.4 GB` remote** | **`26.3 GB` / `37.5 GB` remote** |
| **Client Upload / DB Download** | Cannot run | **`0 MB` / `0 GB`** | **`0 MB` / `0 GB`** | **`0 MB` / `0 GB`** (`364 KB` down) | **`0 MB` / `0 GB`** (`36 KB` down) |
| **Wall Time / Client Max RSS** | Crashes | `17m 45s` / `<100 MB` | `34m 26s` / **`72.5 MB`** | **`34m 26s`** / **`72.5 MB` (`74,280 KB`)** | **`17m 26s`** / **`71.3 MB` (`72,964 KB`)** |
| **Read Classification Rate** | — | `96.09%` | **`99.92%`** (`8,778,365` reads) | **`99.92%`** | `68.39%` (`31.61%` unclassified) |
| **Shannon `H'` / Simpson `1-D`** | — | `1.869` / `0.803` | `2.248` / `0.862` | **`2.248` / `0.862`** (`ln(10)=2.302`) | `1.913` / `0.840` (`S = 13`) |
| **Species Recall vs. D6300 Truth** | — | `8 / 10` (0 yeasts) | **`10 / 10`** (both yeasts found) | **`10 / 10` (Top 10 = exact 10 strains)** | `9 / 10` (misses *C. neoformans*) |
| **Species Bray-Curtis (Strict)** | — | `0.572` (`r = 0.479`) | `0.591` (`r = 0.415`) | **`0.857`** (`r = 0.679`) | `0.738` raw / `0.777` norm (`L1 = 44.6%`) |
| **Species Bray-Curtis (`ATCC 6633`\*)** | — | `0.572` (`r = 0.479`) | `0.687` (`r = 0.543`) | **`0.922` (`L1 = 15.38%`, `r = 0.915`)** | `0.738` raw (`B. subtilis` split) |

*\*RefSeq 2024 promotes Zymo strain `ATCC 6633` from `Bacillus subtilis` to `Bacillus spizizenii` (`11.31%` Bracken + `0.225%` `B. subtilis` = `11.53%` vs. `12.00%` truth). Automated remote cleanup purged `1.25 GB` (Kraken 2 `pluspf`) and `0.95 GB` (MetaPhlAn 4 SAM/mapout) via `purge=True`. In MetaPhlAn `vJun23`, `B. subtilis` (`0.055%`) splits across closely related `Bacillus` SGBs and `Cryptococcus neoformans` is absent from the marker set, illustrating why pairing `Kraken 2 + Bracken` with `MetaPhlAn 4` in `gx pipeline --preset profile` is stronger than either tool alone.*

- **Interactive Offline Dashboards**: [`docs/zymo_std8_viz.html`](../docs/zymo_std8_viz.html) · [`docs/zymo_pluspf_viz.html`](../docs/zymo_pluspf_viz.html)
- **Saved Outputs**: [`zymo_err2984773.report`](zymo_err2984773.report), [`zymo_err2984773_pluspf.report`](zymo_err2984773_pluspf.report), [`zymo_err2984773_pluspf.bracken.tsv`](zymo_err2984773_pluspf.bracken.tsv), [`zymo_err2984773.metaphlan.tsv`](zymo_err2984773.metaphlan.tsv)

---

## 2. NUST Islamabad Urban Wastewater (`SRR26839106`, `PRJNA1039823`, `45,620,957` Pairs, `6.72 GB` Compressed)

Real-world environmental surveillance run collected at an Islamabad wastewater treatment plant (`33.56 N 72.85 E`, public INSDC aggregate; `13.69 Gb` bases, `6.72 GB` compressed paired-end FASTQ).

| Metric | Local Workstation (`5.1 GB` usable) | **`gx-kraken2` (`pluspf + --bracken`)** |
| :--- | :---: | :---: |
| **DB Disk / Safe RAM Need** | `116.1 GB` / `218.4 GB` (`Exit 137` OOM) | **`116.1 GB` / `218.4 GB` remote** |
| **Client Upload / DB Download** | Cannot fit index or RAM | **`0 MB` uploaded / `0 GB` DB** (`1.93 MB` reports down) |
| **Wall Time / Client Max RSS** | Crashes | **`53m 48s`** / **`78.0 MB` (`79,884 KB`)** (`~2,800×` RAM offload) |
| **Ingestion Resilience** | — | Auto-recovered ENA FTP MD5 mismatch via `fasterq_dump` fallback |
| **Remote Storage Cleanup** | — | **`6.15 GB` purged** (`purge=True`) |
| **Classification Rate** | — | **`38.69%`** (`17,651,680` pairs) · `61.31%` unclassified environmental taxa |
| **Alpha Diversity** | — | **Richness `S = 12,051` species · `Shannon H' = 6.586` · `Simpson 1-D = 0.986`** |

- **Urban Treatment-Plant Ecology & Multi-Kingdom Signal**: Taxonomic splits confirm authentic urban wastewater rather than background noise—`Pseudomonadota` (`22.78%`, `10.39M`), `Bacteroidota` (`4.62%`), `Bacillota` (`3.17%`), `Actinomycetota` (`2.22%`), and `Campylobacterota` (`1.85%`), dominated by activated-sludge floc/denitrifying genera (*Acidovorax* `3.65%`, *Aquaspirillum* `1.50%`, *Thauera* `1.36%`, *Diaphorobacter* `0.94%`, *Dechloromonas* `0.48%`) alongside fecal indicators (*Segatella* `1.14%`, *Streptococcus* `0.91%`, *Bacteroides* `0.44%`, and `5,674` reads of `Crassvirales` incl. *Carjivirus communis* `103`). Multi-kingdom `PlusPF` scope also captured `68,837` archaeal reads (`0.15%`, mostly `Euryarchaeota` `65,338` methanogens), `17,606` viral reads (`0.04%`), `14,500` fungal reads (`0.03%`), and `163,874` raw (`165,268` Bracken) *Homo sapiens* reads (`0.36%` total).
- **Bracken Priority-Pathogen & Indicator Rescue**: Chaining `Bracken` resolved genus-level stalls (e.g., *Pseudomonas* genus `1,044,287` / `2.29%` vs. species *P. aeruginosa* `46,172` raw) alongside additional waterborne/clinical pathogens (*Aeromonas* `86,012` genus, *Clostridioides difficile* `3,138` raw, *Legionella pneumophila* `514` raw):
  - *Pseudomonas aeruginosa*: `46,172` raw $\rightarrow$ **`177,315`** Bracken (`1.01%`, **`3.8×`**)
  - *Escherichia coli*: `8,246` raw $\rightarrow$ **`53,895`** Bracken (`0.31%`, **`6.5×`**)
  - *Klebsiella pneumoniae*: `4,003` raw $\rightarrow$ **`31,297`** Bracken (`0.18%`, **`7.8×`**)
  - *Acinetobacter baumannii*: `6,616` raw $\rightarrow$ **`30,194`** Bracken (`0.17%`, **`4.6×`**)
  - *Salmonella enterica*: `1,685` raw $\rightarrow$ **`19,042`** Bracken (`0.11%`, **`11.3×`**)
  - *Vibrio cholerae*: `772` raw $\rightarrow$ **`9,420`** Bracken (`0.05%`, **`12.2×`**)
  - *Aliarcobacter cryaerophilus* (waterborne pathogen): `503,420` raw $\rightarrow$ **`558,531`** (`3.17%`)
  - *Homo sapiens* trace host fraction: `163,874` raw $\rightarrow$ **`165,268`** (`0.94%` of classified / `0.36%` of total reads, backing Month 3–5 `--confirm-non-sensitive` and candidate local `Hostile` checks).
- **Scientific Justification for Month 4 Assembly**: Leaving `61.31%` (`27.97M` pairs) unclassified in RefSeq `PlusPF` triggered `gx`'s built-in `>50% unclassified` diagnostic warning—showing why uncultured environmental taxa and plasmid/AMR-contig linkage need `core_nt` (`316.2 GB`) plus cloud `MEGAHIT` assembly and `AMRFinderPlus` / `ABRicate` recovery.
- **Interactive Offline Dashboard**: [`docs/nust_wwtp_viz.html`](../docs/nust_wwtp_viz.html)
- **Saved Outputs**: [`nust_wwtp_srr26839106_pluspf.report`](nust_wwtp_srr26839106_pluspf.report), [`nust_wwtp_srr26839106_pluspf.bracken.tsv`](nust_wwtp_srr26839106_pluspf.bracken.tsv), [`nust_wwtp_srr26839106_pluspf.summary.tsv`](nust_wwtp_srr26839106_pluspf.summary.tsv)

---

## 3. Smart Small-Workload Routing (Avoid Unnecessary Cloud Queues)

When a small dataset and reference index fit within the user's usable local RAM, remote execution adds Galaxy scheduler queue overhead with no compute benefit. `gx` checks local RAM, Linux cgroup limits, disk space, and local binary/DB availability in under 10 ms before executing: if the local tool and database fit, it runs locally automatically; if RAM fits but the local tool or database is not installed, `gx` notifies the user that local execution would be faster and asks whether to proceed to Galaxy cloud anyway.

Next benchmark phase (Months 3–4) adds cloud *de novo* assembly and AMR contig recovery (`MEGAHIT` + `AMRFinderPlus` / `ABRicate` on `SRR26839106` and `ERR8977356`) plus heavy metagenomic crossover tests (`MetaPhlAn 4` `47.0 GB` index, `ERR2935805`, `SRR12324253`, and `ERR4678662` OOM stress tests) where uncultured environmental taxa (`61.31%` unclassified in `SRR26839106`) require contig assembly rather than read-level k-mers alone.

---

## 4. Client Performance & Pre-Flight Telemetry

| Component Measured | Measured Performance | Source |
| :--- | :--- | :--- |
| **CLI Lazy Import (`import gx.cli`)** | **`41.1 ms`**, `0` eager `bioblend`/`rich`/`psutil` imports | Direct Python import benchmark |
| **FASTQ Pre-Flight (`preflight_fastq`)** | **`7.07 ms`**, **`344.5 KB`** peak traced RAM on ~44.8 MB raw FASTQ | `tests` / local benchmark probe |
| **Report Parser (`parse_kraken2_report`)** | **`27.55 ms`**, **`1,094.2 KB`** peak traced RAM (`4,438` lines) | [`src/gx/local_runner.py`](../src/gx/local_runner.py) |
| **Dry-Run Peak Process RSS (`pluspf --bracken`)** | **`47.1 MB`** (`48,276 KB`) in `0.25 s` | `/usr/bin/time` |
| **Live Cloud Run Peak RSS (`ERR2984773` `pluspf`, `34m 26s`)** | **`72.5 MB`** (`74,280 KB`) (`>1,500×` offload vs `116 GB` DB) | `/usr/bin/time` |
| **Live Cloud Run Peak RSS (`ERR2984773` `mpa-vjun23`, `17m 26s`)** | **`71.3 MB`** (`72,964 KB`) (`0.95 GB` SAM/mapout purged) | `/usr/bin/time` |
| **Live Cloud Run Peak RSS (`SRR26839106`, `53m 48s`)** | **`78.0 MB`** (`79,884 KB`) (`~2,800×` offload vs `218 GB` safe RAM) | `/usr/bin/time` |

---

## 5. Empirical Dispatch Calibration (Galaxy Europe `cgroup v2 memory.peak`)

Using authenticated `GET /api/jobs/{id}/metrics`, we extracted real Linux `cgroup v2 memory.peak` (anonymous RSS plus kernel page cache — the exact ceiling enforced by the Linux OOM killer), runtime, and CPU slots across **15** completed cloud jobs ([`galaxy_cgroup_traces.json`](galaxy_cgroup_traces.json), reproducible via [`calibrate_dispatch.py`](calibrate_dispatch.py)).

| Run / Tool | DB (`GB` disk) | Input (`GB` gz) | Old Prior (`GB`) | **Real `cgroup v2 memory.peak` (`GiB`)** | Calibrated Est. (`GB`) | Wall (`s`) | Slots |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fastp` (`smoke`) | — | `0.00` | `1.0` | **`0.22`** | `0.25` | `13` | `4` |
| `fastp` (`ERR8977356`) | — | `4.69` | `3.3` *(missed!)* | **`13.52`** | `13.7` | `1290` | `4` |
| `fastp` (`SRR26839106`) | — | `6.72` | `4.4` *(missed!)* | **`19.51`** | `19.5` | `467` | `4` |
| `megahit` (`ERR8977356`) | — | `4.69` | `13.2` *(missed!)* | **`34.65`** | `34.7` | `24309` | `10` |
| `megahit` (`SRR26839106`) | — | `6.72` | `18.3` *(missed!)* | **`46.95`** | `47.0` | `29548` | `10` |
| `kraken2` (`viral` × 2) | `0.6` | `0.00` | `1.2` | **`0.80–0.81`** | `4.5` | `6–19` | `16` |
| `kraken2` (`standard-8`) | `7.5` | `1.96` | `9.9` *(missed!)* | **`18.95`** | `12.9` (`19.4` safe) | `130` | `16` |
| `kraken2` (`pluspf`, `ERR2984773`) | `116.1` | `1.96` | `145.6` | **`139.25`** | `143.2` | `189` | `16` |
| `kraken2` (`pluspf`, `SRR26839106`) | `116.1` | `6.72` | `145.6` | **`139.25`** | `143.5` | `521` | `16` |
| `metaphlan` (`mpa-vjun23`) | `26.3` | `1.96` | `25.0` *(missed!)* | **`47.33`** | `48.3` (`72.5` safe) | `475` | `16` |
| `bracken` (`pluspf` × 2) | — | report | — | **`0.23`** | — | `7–13` | `1` |
| `fasterq_dump` (`ERR2984773` / `SRR26839106`) | — | `1.96` / `6.72` | — | **`8.30` / `28.00`** | `8.3` / `28.0` | `452` / `2279` | `8` |

- **Key Finding 1 (`Kraken 2` is DB-bound)**: Increasing input reads `5.2×` (`1.96 GB` → `6.72 GB`) changed `PlusPF` `memory.peak` by only `213 KB` (`139.25 GiB` both runs).
- **Key Finding 2 (`MetaPhlAn 4` exceeds wiki minimum)**: Real `cgroup v2 memory.peak` on `mpa-vjun23` reached **`47.33 GiB`**, `1.89×` the `25 GB` wiki minimum (Bowtie2 index mapping + page cache + SAM buffer).
- **Key Finding 3 (`fastp` and `MEGAHIT` scale linearly with input size)**: Real `cgroup v2 memory.peak` reached `13.52` / `19.51 GiB` for `fastp` (`2.864 * Input_GB + 0.19`) and `34.65` / `46.95 GiB` for `MEGAHIT` (`6.059 * Input_GB + 6.23`), far above the original static priors (`3.3–4.4 GB` and `13.2–18.3 GB`). Both wastewater assemblies finished cleanly (`oom_kill=0`, `793 MB` and `1.23 GB` contigs) in `6h 45m` and `8h 12m` across `10` slots.
- **Calibration Impact (`n = 11` evaluated runs)**:
  - **Old static priors**: `MAE = 11.01 GiB`, `RMSE = 14.38 GiB`, `MAPE = 74.8%`, **`OOM-guard recall (1.5×) = 45.5%`** (`6/11` missed: `standard-8`, `mpa-vjun23`, both `fastp`, and both `megahit` runs).
  - **Calibrated model (`dispatch.py`)**: **`MAE = 2.09 GiB` (−81.0%)**, **`RMSE = 2.99 GiB` (−79.2%)**, **`OOM-guard recall (1.5×) = 100.0%`** (`0/11` missed). *(`MAPE` is `90.2%` solely because the `3.8 GB` fixed intercept overpredicts `0.6 GB` `viral` runs at `4.5 GB` vs. `0.81 GiB`.)*
- **ENA `fastq_bytes` Dry-Run Sizing**: `resolve_ena_fastq_urls` returns `total_bytes`, so `gx pipeline --preset amr --ena ERR8977356 --dry-run` sizes `megahit` directly from the compressed FASTQ size before running. The resumed `ERR8977356` and `SRR26839106` AMR runs will add `quast`, `amrfinderplus`, `abricate`, `plasmidfinder`, and `contig_kraken2` traces next.

---

## 6. Campus Bandwidth Multiplier (40-Student SINES Lab)

Running `ERR2984773` (`1.96 GB`) + `PlusPF` (`2026-10`: `89.7 GB` tar / `116.1 GB` unpacked) + `Bracken` across **40 student laptops (`8–16 GB` RAM)**:
- **Naive Local Setup**: `40 × 91.66 GB` = **`3,666.4 GB` (`3.67 TB`)** WAN traffic $\rightarrow$ **`0%` completion** (`Exit 137` OOM).
- **`gx-*` (`--ena` + CVMFS)**: **`0 MB` uploaded + `14.6 MB` total reports down** (`40 × (335 + 29) KB`) $\rightarrow$ **`>250,000×` WAN savings** and **`100%` completion**.
