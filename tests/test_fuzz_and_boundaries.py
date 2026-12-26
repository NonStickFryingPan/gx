"""Structured property-based (Hypothesis) and asymmetric boundary tests for risky areas."""

from __future__ import annotations

import gzip
import math
from pathlib import Path
from types import SimpleNamespace

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from gx import cache, dispatch, local_runner, picker, probe, staging


# ---------------------------------------------------------------------------
# 1. Dispatch & Probe Boundaries
# ---------------------------------------------------------------------------


def test_dispatch_exact_boundary_and_cgroup_reserve(tmp_path: Path) -> None:
    # Exact boundary: Standard-8 -> est_ram=9.9 -> safe_ram=round(9.9*1.5, 1)=14.9 GB
    local_db = tmp_path / "k2_db"
    local_db.mkdir()
    p_below = probe.LocalProbe(32.0, 20.0, 14.8, None, 8, 100.0, 100.0, False, False, "/usr/bin/kraken2")
    p_exact = probe.LocalProbe(32.0, 20.0, 14.9, None, 8, 100.0, 100.0, False, False, "/usr/bin/kraken2")

    plan_below = dispatch.plan_kraken2_dispatch(
        p_below, db_label="standard-8", est_disk_gb=7.5, est_ram_gb=9.9, input_mode="local", local_db_path=local_db
    )
    plan_exact = dispatch.plan_kraken2_dispatch(
        p_exact, db_label="standard-8", est_disk_gb=7.5, est_ram_gb=9.9, input_mode="local", local_db_path=local_db
    )
    assert plan_below.kraken2_location == "cloud"
    assert plan_exact.kraken2_location == "local"

    # Non-local input cannot use --force-local
    with pytest.raises(ValueError, match="cloud-resident"):
        dispatch.plan_kraken2_dispatch(
            p_exact, db_label="standard-8", est_disk_gb=7.5, est_ram_gb=9.9, input_mode="ena_sra", force_local=True
        )


@settings(max_examples=60)
@given(
    disk_gb=st.floats(min_value=0.2, max_value=200.0, allow_nan=False, allow_infinity=False),
    ram1=st.floats(min_value=0.0, max_value=512.0, allow_nan=False, allow_infinity=False),
    delta=st.floats(min_value=0.0, max_value=128.0, allow_nan=False, allow_infinity=False),
)
def test_dispatch_monotonicity_property(disk_gb: float, ram1: float, delta: float) -> None:
    ram2 = ram1 + delta
    local_db = Path(__file__).parent
    p1 = probe.LocalProbe(512.0, ram1 + 5.0, ram1, None, 8, 500.0, 500.0, False, False, "/usr/bin/kraken2")
    p2 = probe.LocalProbe(512.0, ram2 + 5.0, ram2, None, 8, 500.0, 500.0, False, False, "/usr/bin/kraken2")
    d1 = dispatch.plan_kraken2_dispatch(p1, db_label="db", est_disk_gb=disk_gb, est_ram_gb=None, input_mode="local", local_db_path=local_db)
    d2 = dispatch.plan_kraken2_dispatch(p2, db_label="db", est_disk_gb=disk_gb, est_ram_gb=None, input_mode="local", local_db_path=local_db)
    if d1.kraken2_location == "local":
        assert d2.kraken2_location == "local"


# ---------------------------------------------------------------------------
# 2. Kraken2 Report Parser & Alpha Diversity
# ---------------------------------------------------------------------------


def test_kraken2_report_asymmetric_boundaries(tmp_path: Path) -> None:
    # 50.00% unclassified -> NO warning; 50.01% -> warning; S1 strain rows must NOT inflate species diversity
    rep_50 = tmp_path / "r50.txt"
    rep_50.write_text(
        "50.00\t5000\t5000\tU\t0\tunclassified\n"
        "50.00\t5000\t0\tR\t1\troot\n"
        "50.00\t5000\t100\tS\t562\t  Escherichia coli\n"
        "49.00\t4900\t4900\tS1\t83333\t    Escherichia coli K-12\n",
        encoding="utf-8",
    )
    s50 = local_runner.parse_kraken2_report(rep_50)
    assert s50.high_unclassified_warning is False
    assert s50.species_richness == 1
    assert s50.shannon_index == 0.0
    assert s50.simpson_index == 0.0

    rep_5001 = tmp_path / "r5001.txt"
    rep_5001.write_text(
        "50.01\t5001\t5001\tU\t0\tunclassified\n"
        "49.99\t4999\t0\tR\t1\troot\n"
        "49.99\t4999\t4999\tS\t562\tEscherichia coli\n"
        "0.00\t0\t0\tS\t1423\tBacillus subtilis\n",  # zero-count species must be excluded
        encoding="utf-8",
    )
    s5001 = local_runner.parse_kraken2_report(rep_5001)
    assert s5001.high_unclassified_warning is True
    assert s5001.species_richness == 1


@settings(max_examples=50)
@given(
    counts=st.lists(st.integers(min_value=1, max_value=100_000), min_size=1, max_size=25),
    unclassified=st.integers(min_value=0, max_value=100_000),
)
def test_kraken2_diversity_invariants_property(counts: list[int], unclassified: int, tmp_path_factory: pytest.TempPathFactory) -> None:
    d = tmp_path_factory.mktemp("rep")
    rep = d / "rep.txt"
    classified = sum(counts)
    total = unclassified + classified
    lines = [
        f"{(100.0 * unclassified / total):.2f}\t{unclassified}\t{unclassified}\tU\t0\tunclassified",
        f"{(100.0 * classified / total):.2f}\t{classified}\t0\tR\t1\troot",
    ]
    for i, c in enumerate(counts):
        pct = 100.0 * c / total
        lines.append(f"{pct:.2f}\t{c}\t{c}\tS\t{1000 + i}\t  Species_{i}")
        lines.append(f"{pct:.2f}\t{c}\t{c}\tS1\t{9000 + i}\t    Strain_{i}")
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")

    res = local_runner.parse_kraken2_report(rep)
    assert res.species_richness == len(counts)
    assert res.total_reads == total
    if len(counts) == 1:
        assert res.shannon_index == 0.0
        assert res.simpson_index == 0.0
    else:
        expected_shannon = -sum((c / classified) * math.log(c / classified) for c in counts)
        expected_simpson = 1.0 - sum((c / classified) ** 2 for c in counts)
        assert 0.0 <= res.shannon_index <= math.log(len(counts)) + 1e-4
        assert 0.0 <= res.simpson_index < 1.0
        assert res.shannon_index == pytest.approx(expected_shannon, abs=1e-4)
        assert res.simpson_index == pytest.approx(expected_simpson, abs=1e-4)


# ---------------------------------------------------------------------------
# 3. FASTQ Pre-Flight & ENA URL Selection
# ---------------------------------------------------------------------------


def test_preflight_phred_and_ena_url_boundaries(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # Phred boundary: ord('L') == 76 -> Phred+33; ord('M') == 77 -> Phred+64
    fq33 = tmp_path / "p33.fq"
    fq64 = tmp_path / "p64.fq"
    fq33.write_text("@R1/1\nACGT\n+\nIIIL\n", encoding="ascii")
    fq64.write_text("@R1/1\nACGT\n+\nIIIM\n", encoding="ascii")
    assert staging.preflight_fastq(fq33).phred_scale == "Phred+33"
    assert staging.preflight_fastq(fq64).phred_scale == "Phred+64"

    # Illumina space comment read ID match
    ir1 = tmp_path / "il_R1.fq.gz"
    ir2 = tmp_path / "il_R2.fq.gz"
    with gzip.open(ir1, "wt", encoding="ascii") as fh:
        fh.write("@INST:1:FC:1:1101:1000:2000 1:N:0:ATCACG\nACGT\n+\nIIII\n")
    with gzip.open(ir2, "wt", encoding="ascii") as fh:
        fh.write("@INST:1:FC:1:1101:1000:2000 2:N:0:ATCACG\nTGCA\n+\nIIII\n")
    pf1, pf2 = staging.validate_paired_fastqs(ir1, ir2)
    assert pf1.first_read_id == pf2.first_read_id

    # Reversed ENA order (_2 before _1) must still return [_1, _2] with matching MD5s
    fake_resp = SimpleNamespace(
        status_code=200,
        json=lambda: [
            {
                "run_accession": "ERR1",
                "fastq_ftp": "ftp.sra.ebi.ac.uk/a_2.fastq.gz;ftp.sra.ebi.ac.uk/a_1.fastq.gz",
                "fastq_md5": "md5_2;md5_1",
                "library_layout": "PAIRED",
            }
        ],
    )
    monkeypatch.setattr("requests.get", lambda *_a, **_kw: fake_resp)
    ena = staging.resolve_ena_fastq_urls("ERR1")
    assert ena is not None
    assert ena["urls"] == ["ftp://ftp.sra.ebi.ac.uk/a_1.fastq.gz", "ftp://ftp.sra.ebi.ac.uk/a_2.fastq.gz"]
    assert ena["md5s"] == ["md5_1", "md5_2"]


@settings(max_examples=40)
@given(
    n_reads=st.integers(min_value=1, max_value=40),
    read_len=st.integers(min_value=10, max_value=150),
    gz=st.booleans(),
)
def test_preflight_structured_fastq_property(n_reads: int, read_len: int, gz: bool, tmp_path_factory: pytest.TempPathFactory) -> None:
    d = tmp_path_factory.mktemp("fq")
    p = d / ("reads.fq.gz" if gz else "reads.fq")
    seq = ("ACGT" * ((read_len // 4) + 1))[:read_len]
    qual = "I" * read_len
    txt = "".join(f"@READ_{i}/1\n{seq}\n+\n{qual}\n" for i in range(n_reads))
    if gz:
        with gzip.open(p, "wt", encoding="ascii") as fh:
            fh.write(txt)
    else:
        p.write_text(txt, encoding="ascii")
    pf = staging.preflight_fastq(p)
    assert pf.read_count_sampled == n_reads
    assert pf.modal_read_len == read_len
    assert pf.compressed is gz


# ---------------------------------------------------------------------------
# 4. FASTQ Auto-Pairing & Fuzzy Scorer
# ---------------------------------------------------------------------------


def test_picker_pairing_edge_cases(tmp_path: Path) -> None:
    # Sample name containing `_1` plus `_R1`/`_R2` AND `.fq` vs `.fq.gz` separation
    for name in ("sample_1_R1.fq.gz", "sample_1_R2.fq.gz", "s2_1.fq", "s2_2.fq", "only_R2.fq.gz"):
        (tmp_path / name).write_text("@r\nA\n+\nI\n", encoding="ascii")
    cands = picker.discover_fastq_pairs(tmp_path)
    by_s = {c.sample: c for c in cands}
    assert by_s["sample_1"].r1.name == "sample_1_R1.fq.gz"
    assert by_s["sample_1"].r2 is not None and by_s["sample_1"].r2.name == "sample_1_R2.fq.gz"
    assert by_s["s2"].r1.name == "s2_1.fq" and by_s["s2"].r2 is not None
    # Orphan R2 should not be flagged as `is_orphan` (which marks orphan R1) or paired
    assert by_s["only"].r2 is None


@settings(max_examples=80)
@given(
    target=st.text(alphabet="abcdefgh012345_- ", min_size=3, max_size=24),
    query=st.text(alphabet="abcdefgh012345_- ", min_size=0, max_size=8),
)
def test_fuzzy_score_subsequence_property(query: str, target: str) -> None:
    sc = picker.fuzzy_score(query, target)
    q = query.strip().lower()
    t = target.lower()
    # Independent subsequence check
    it = iter(t)
    is_subseq = all(ch in it for ch in q)
    assert (sc is not None) == is_subseq


# ---------------------------------------------------------------------------
# 5. Cache Version Sorting & Alias Uniqueness
# ---------------------------------------------------------------------------


def test_cache_version_sort_and_alias_collisions() -> None:
    v0 = "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy0"
    v2 = "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy2"
    v10 = "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy10"
    assert cache.resolve_latest_tool_id([v0, v2, v10], "/repos/iuc/kraken2/kraken2/") == v10

    # Same family + same version date must STILL yield strictly unique aliases
    entries = [
        cache.enrich_database_entry("kraken2", "id_alpha_1", "Standard-Full (Version: 2024-09-04)"),
        cache.enrich_database_entry("kraken2", "id_beta_2", "Standard-Full (Version: 2024-09-04)"),
    ]
    assigned = cache._assign_unique_aliases(entries)
    aliases = [e["alias"] for e in assigned]
    assert len(aliases) == len(set(aliases)) == 2


def test_cache_family_size_boundaries() -> None:
    # Underscore/space variants like `standard_08gb` or `PlusPF 16GB` must NOT fall through to 109.4 / 116.1 GB
    s8 = cache.enrich_database_entry("kraken2", "k2_standard_08gb_20240904", "Standard 08GB (Version: 2024-09-04)")
    sfull = cache.enrich_database_entry("kraken2", "k2_standard_20240904", "Standard (Version: 2024-09-04)")
    assert s8["alias_base"] == "standard-8" and s8["est_disk_gb"] == 7.5
    assert sfull["alias_base"] == "standard" and sfull["est_disk_gb"] == 109.4

    p16 = cache.enrich_database_entry("kraken2", "k2_pluspf_16gb", "PlusPF 16GB (Version: 2024-09-04)")
    pfull = cache.enrich_database_entry("kraken2", "k2_pluspf", "PlusPF (Version: 2024-09-04)")
    assert p16["alias_base"] == "pluspf-16" and p16["est_disk_gb"] == 15.5
    assert pfull["alias_base"] == "pluspf" and pfull["est_disk_gb"] == 116.1


@settings(max_examples=40)
@given(
    family=st.sampled_from(["standard", "pluspf", "pluspfp"]),
    sep=st.sampled_from(["-", "_", " "]),
    date=st.sampled_from(["2024-09-04", "2025-10-15"]),
)
def test_cache_cap_monotonicity_property(family: str, sep: str, date: str) -> None:
    e8 = cache.enrich_database_entry("kraken2", f"k2_{family}_08gb", f"{family}{sep}8gb (Version: {date})")
    e16 = cache.enrich_database_entry("kraken2", f"k2_{family}_16gb", f"{family}{sep}16gb (Version: {date})")
    efull = cache.enrich_database_entry("kraken2", f"k2_{family}", f"{family} (Version: {date})")
    assert e8["est_disk_gb"] is not None and e16["est_disk_gb"] is not None and efull["est_disk_gb"] is not None
    assert e8["est_disk_gb"] < e16["est_disk_gb"] < efull["est_disk_gb"]


# ---------------------------------------------------------------------------
# 6. HTML Viz, Bracken Merge (>50 species), NaN Guards & Malformed Input
# ---------------------------------------------------------------------------


def test_viz_bracken_merge_rank_gt_50_and_nan_guard(tmp_path: Path) -> None:
    from gx import viz

    rep = tmp_path / "many.report"
    lines = ["0.00\t0\t0\tU\t0\tunclassified", "100.00\t10000\t0\tR\t1\troot"]
    for i in range(1, 56):
        # Rank 55 species still has positive Kraken2 reads
        reads = 200 - i
        pct = round(100.0 * reads / 10000.0, 2)
        lines.append(f"{pct:.2f}\t{reads}\t{reads}\tS\t{5000 + i}\tSp_{i}")
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")

    bracken = tmp_path / "many.bracken.tsv"
    bracken.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Sp_55\t5055\tS\t145\t355\t500\t0.0500\n"
        "Sp_bad_nan\t9001\tS\t10\t0\t10\tnan\n"
        "Sp_bad_neg\t9002\tS\t10\t0\t10\t-0.10\n",
        encoding="utf-8",
    )
    out = viz.generate_kraken2_html(rep, bracken_path=bracken, title="<script>alert(1)</script>")
    content = out.read_text(encoding="utf-8")
    assert "<script>alert(1)</script>" not in content
    assert "nan%" not in content.lower()
    # Sp_55 was rank 55 in Kraken2 (1.45%) and must NOT be overwritten to 0.00%
    assert "<tr><td>Sp_55</td><td class='num'>5055</td><td class='num'>145</td><td class='num'>1.45%</td><td class='num'>5.00%</td></tr>" in content
    assert "Sp_bad_nan" not in content and "Sp_bad_neg" not in content


@settings(max_examples=30)
@given(
    k_counts=st.lists(st.integers(min_value=1, max_value=5000), min_size=5, max_size=65),
    b_indices=st.lists(st.integers(min_value=0, max_value=64), min_size=1, max_size=10, unique=True),
)
def test_viz_randomized_species_and_bracken_property(
    k_counts: list[int],
    b_indices: list[int],
    tmp_path_factory: pytest.TempPathFactory,
) -> None:
    from gx import viz

    d = tmp_path_factory.mktemp("viz")
    rep = d / "r.report"
    total = sum(k_counts)
    lines = ["0.00\t0\t0\tU\t0\tunclassified", f"100.00\t{total}\t0\tR\t1\troot"]
    for i, c in enumerate(k_counts):
        pct = 100.0 * c / total
        lines.append(f"{pct:.2f}\t{c}\t{c}\tS\t{2000 + i}\tTaxon_{i}")
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")

    b_rows = ["name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads"]
    valid_idxs = [i for i in b_indices if i < len(k_counts)]
    if not valid_idxs:
        valid_idxs = [0]
    frac = round(1.0 / len(valid_idxs), 4)
    for i in valid_idxs:
        b_rows.append(f"Taxon_{i}\t{2000 + i}\tS\t{k_counts[i]}\t1\t{k_counts[i] + 1}\t{frac:.4f}")
    b_path = d / "b.tsv"
    b_path.write_text("\n".join(b_rows) + "\n", encoding="utf-8")

    out = viz.generate_kraken2_html(rep, bracken_path=b_path)
    txt = out.read_text(encoding="utf-8")
    assert "nan%" not in txt.lower()
    for i in valid_idxs:
        assert f"Taxon_{i}" in txt


# ---------------------------------------------------------------------------
# 7. FASTQ Empty Header, Identical Pair & ENA Positional MD5 Boundaries
# ---------------------------------------------------------------------------


def test_staging_empty_header_same_pair_and_positional_md5(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    bad_fq = tmp_path / "empty_hdr.fq"
    bad_fq.write_text("@   \nACGT\n+\nIIII\n", encoding="ascii")
    with pytest.raises(staging.StagingError, match="Empty FASTQ"):
        staging.preflight_fastq(bad_fq)

    r1 = tmp_path / "s_R1.fq"
    r1.write_text("@READ1/1\nACGT\n+\nIIII\n", encoding="ascii")
    with pytest.raises(staging.StagingError, match="same file"):
        staging.validate_paired_fastqs(r1, r1)

    # First mate MD5 missing -> empty slot must stay aligned so mate 2 MD5 is not shifted onto mate 1
    fake_resp = SimpleNamespace(
        status_code=200,
        json=lambda: [
            {
                "run_accession": "ERR_PARTIAL_MD5",
                "fastq_ftp": "ftp.sra.ebi.ac.uk/x.fq.gz;ftp.sra.ebi.ac.uk/x_2.fq.gz;ftp.sra.ebi.ac.uk/x_1.fq.gz",
                "fastq_md5": "md5_unpaired;md5_r2;",
                "library_layout": "PAIRED",
            }
        ],
    )
    monkeypatch.setattr("requests.get", lambda *_a, **_kw: fake_resp)
    ena = staging.resolve_ena_fastq_urls("ERR_PARTIAL_MD5")
    assert ena is not None
    assert ena["urls"] == ["ftp://ftp.sra.ebi.ac.uk/x_1.fq.gz", "ftp://ftp.sra.ebi.ac.uk/x_2.fq.gz"]
    assert ena["md5s"] == ["", "md5_r2"]


# ---------------------------------------------------------------------------
# 8. Nested Cgroup v2 Slice Ancestor Ceiling & CLI Bounds
# ---------------------------------------------------------------------------


def test_probe_nested_cgroup_v2_ancestor_limit(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    cg_root = tmp_path / "cgroup"
    slice_dir = cg_root / "user.slice" / "user-1000.slice"
    leaf_dir = slice_dir / "session-1.scope"
    leaf_dir.mkdir(parents=True)

    (cg_root / "memory.max").write_text("max\n", encoding="utf-8")
    (cg_root / "memory.current").write_text("0\n", encoding="utf-8")
    (slice_dir / "memory.max").write_text(str(4 * (1024**3)), encoding="utf-8")
    (slice_dir / "memory.current").write_text(str(1 * (1024**3)), encoding="utf-8")
    (leaf_dir / "memory.max").write_text("max\n", encoding="utf-8")
    (leaf_dir / "memory.current").write_text("0\n", encoding="utf-8")

    proc_cg = tmp_path / "self_cgroup"
    proc_cg.write_text("0::/user.slice/user-1000.slice/session-1.scope\n", encoding="utf-8")

    real_path = probe.Path

    class FakePath(type(Path())):  # noqa: N801
        pass

    orig_read_cgroup = probe._read_cgroup_memory
    # Patch Path inside probe temporarily using a wrapper around /sys/fs/cgroup and /proc/self/cgroup
    monkeypatch.setattr(
        probe,
        "Path",
        lambda p="": (cg_root if p == "/sys/fs/cgroup" else (proc_cg if p == "/proc/self/cgroup" else real_path(p))),
    )
    lim, avail = orig_read_cgroup()
    assert lim == 4 * (1024**3)
    assert avail == 3 * (1024**3)


def test_cli_parameter_bounds_and_local_db_autodetect(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from typer.testing import CliRunner
    from gx import auth, cli

    runner = CliRunner()
    monkeypatch.setenv("GX_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("GX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("GX_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setenv("GX_STATE_DIR", str(tmp_path / "state"))
    monkeypatch.setattr(cache, "sync_cache", lambda **_kw: (_ for _ in ()).throw(OSError("offline")))

    fq = tmp_path / "s.fq"
    fq.write_text("@R1\nACGT\n+\nIIII\n", encoding="ascii")
    local_db_dir = tmp_path / "tiny_db"
    local_db_dir.mkdir()
    (local_db_dir / "hash.k2d").write_bytes(b"x" * 1024)

    res_bad_conf = runner.invoke(cli.app, ["kraken2", str(fq), "--db", str(local_db_dir), "--confidence", "1.5", "--dry-run"])
    assert res_bad_conf.exit_code == 2

    # Custom local DB without local kraken2 binary cannot run on Galaxy CVMFS -> fail fast exit 2
    res_no_local_bin = runner.invoke(
        cli.app,
        ["kraken2", str(fq), "--db", str(local_db_dir), "--confidence", "1.0", "--dry-run"],
    )
    assert res_no_local_bin.exit_code == 2

    # With local kraken2 binary + fitting RAM -> plans LOCAL and sizes dir as 0.8 GB safe RAM (not 206.0 GB)
    monkeypatch.setattr(
        probe,
        "probe_system",
        lambda **_kw: probe.LocalProbe(32.0, 20.0, 16.0, None, 8, 50.0, 50.0, False, False, "/usr/bin/kraken2"),
    )
    res_ok = runner.invoke(
        cli.app,
        ["kraken2", str(fq), "--db", str(local_db_dir), "--confidence", "1.0", "--dry-run"],
    )
    assert res_ok.exit_code == 0, res_ok.output
    assert "Dispatch Plan" in res_ok.output
    assert "LOCAL" in res_ok.output
    assert "0.8 GB" in res_ok.output
