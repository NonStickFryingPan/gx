# gx-*: A CLI Toolkit for Metagenomics

gx-* is a command-line toolkit for metagenomics that checks your laptop hardware before a job starts. When a local tool and database fit into available RAM, gx-* runs on your machine. When the reference database or memory requirement is too large for a laptop, gx-* sends the heavy step to Galaxy Europe (usegalaxy.eu) and brings back the small output report.

## How a run works from bottom to top

First, gx checks how much free RAM and disk space your system has, including any Linux cgroup limit. Next, if you give local FASTQ reads, gx samples only the first 500 reads in milliseconds to confirm the read length, quality encoding, and paired mate IDs without loading the full file into memory.

If the job fits in local RAM and you have the tool and database locally, gx executes it locally. Otherwise, gx uploads local FASTQ.gz reads with SHA-256 deduplication and resumable chunks, or tells Galaxy Europe to pull public ENA/SRA accessions directly over ftp:// with 0 MB uploaded from your laptop. After Galaxy finishes, gx downloads the compact report, generates a local TSV summary and optional interactive HTML dashboard, and asks your permission before purging multi-gigabyte intermediate files from your Galaxy quota.

## Quickstart

Install gx and gx-kraken2 directly into ~/.local/bin (or run from a Python 3.11+ environment with pip install -e .). No manual metadata sync or separate login step is required before your first command because gx syncs stale catalogs and guides first-time API key login automatically when run in a terminal.

```bash
# Run Kraken 2 using familiar classification flags on local paired FASTQ.gz files
gx-kraken2 --db standard-8 --threads 8 --paired sample_R1.fq.gz sample_R2.fq.gz --report zymo.report --output -

# Stream a public ENA accession directly inside Galaxy Europe with 0 MB local upload and Bracken refinement
gx-kraken2 --ena ERR2984773 --db pluspf --bracken --report zymo_pluspf.report --output -

# Preview the hardware probe and local-vs-cloud dispatch table without running
gx-kraken2 --ena ERR2984773 --db pluspf --dry-run

# Build a self-contained offline HTML taxonomy and diversity dashboard in under 100 ms
gx viz benchmarks/zymo_err2984773.report -o docs/zymo_std8_viz.html

# Run an end-to-end reproducible pipeline (fastp, Kraken 2, Bracken, MetaPhlAn 4, MEGAHIT, MetaQUAST, AMR, MAGs)
gx pipeline --preset full --ena ERR2984773 --dry-run
gx pipeline --preset profile --ena ERR2984773 --out-dir zymo_run --export-rocrate
gx export <RUN_ID> -o run.rocrate.zip

# Launch the interactive fuzzy picker for local FASTQ pairs and databases
gx-kraken2
```

Each pipeline stage also runs on its own via `gx-fastp`, `gx-kraken2`, `gx-metaphlan`, `gx-humann`, `gx-megahit`, `gx-quast`, `gx-amr`, and `gx-mag`. For authentication, cache inspection, system readiness, job recovery, and cleanup, gx provides `gx auth login|status|config|logout`, `gx cache sync|list`, `gx doctor`, `gx status`, `gx attach`, `gx export`, and `gx clean`.

## Smart CLI behavior

`gx-kraken2` accepts standard Kraken 2 classification flags and `KRAKEN2_DEFAULT_DB`. Context-aware Tab completion shows only relevant options for your run and hides local-only flags in cloud mode. When you pass client resource flags such as `--threads` or `--memory-mapping` for a cloud job, `gx-kraken2` drops them automatically with a brief notice so Galaxy allocates server CPU and memory for you.

## Testing and benchmarks

Run the automated test suite and accuracy scoring scripts from the repository root:

```bash
pytest -v
python benchmarks/score_zymo.py benchmarks/zymo_err2984773.report
GX_RUN_LIVE=1 pytest -v -m live
```

Recorded benchmarks and outputs live in [BENCHMARK_REPORT.md](benchmarks/BENCHMARK_REPORT.md), [architecture_diagram.html](docs/architecture_diagram.html), [zymo_pluspf_viz.html](docs/zymo_pluspf_viz.html), and [zymo_std8_viz.html](docs/zymo_std8_viz.html).
