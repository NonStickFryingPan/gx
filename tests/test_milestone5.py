"""Tests for Month 3 (M5): PSI/uplink probe, multi-tool dispatch, failover, FASTA/bz2, split_reads, and MetaPhlAn 4."""

from __future__ import annotations

import bz2
import gzip
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from typer.testing import CliRunner

from gx import auth, cache, cli, dispatch, galaxy_runner, local_runner, paths, probe, staging


@pytest.fixture()
def isolated_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> paths.GxPaths:
    monkeypatch.setenv("GX_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("GX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("GX_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setenv("GX_API_KEY", "test-api-key")
    p = paths.get_paths()
    p.ensure_dirs()
    return p


def test_probe_psi_and_uplink_cache(isolated_env: paths.GxPaths) -> None:
    psi_txt = "some avg10=12.50 avg60=3.10 avg300=0.40 total=12345\nfull avg10=99.00 avg60=0.00 avg300=0.00 total=9\n"
    assert probe._parse_psi_some_avg10(psi_txt) == 12.5
    assert probe._parse_psi_some_avg10("full avg10=40.00\n") is None
    assert probe._parse_psi_some_avg10("garbage") is None

    assert probe.load_cached_uplink_mbps(isolated_env) is None
    probe.save_cached_uplink_mbps(25.5, isolated_env)
    assert probe.load_cached_uplink_mbps(isolated_env) == 25.5
    assert probe.load_cached_uplink_mbps(isolated_env, ttl_seconds=-1) is None
    with pytest.raises(ValueError):
        probe.save_cached_uplink_mbps(0.0, isolated_env)


def test_dispatch_multitool_ram_time_and_psi_boundaries() -> None:
    gib = 1024**3
    assert dispatch.estimate_tool_ram_gb("megahit", input_bytes=0) == 4.0
    assert dispatch.estimate_tool_ram_gb("megahit", input_bytes=10 * gib) == 26.5
    assert dispatch.estimate_tool_ram_gb("metaphlan", est_disk_gb=26.3, est_ram_gb=25.0, input_bytes=4 * gib) == 48.8
    assert dispatch.estimate_tool_ram_gb("fasterq_dump", input_bytes=2 * gib) == 8.5
    assert dispatch.estimate_tool_ram_gb("humann", est_disk_gb=37.1, est_ram_gb=None, input_bytes=0) == round(0.85 * 37.1 + 4.0, 1)

    p_no_uplink = probe.LocalProbe(16.0, 12.0, 8.0, None, 8, 100.0, 100.0, False, False, None, memory_pressure_avg10=9.99)
    t_local_unknown = dispatch.estimate_execution_times(p_no_uplink, input_mode="local", local_input_bytes=100_000_000)
    assert t_local_unknown.t_upload_s is None and t_local_unknown.t_cloud_s is None

    t_ena = dispatch.estimate_execution_times(p_no_uplink, input_mode="ena_sra", local_input_bytes=0)
    assert t_ena.t_upload_s == 0.0

    p_high_psi = probe.LocalProbe(16.0, 12.0, 8.0, None, 8, 100.0, 100.0, False, False, None, memory_pressure_avg10=10.0, uplink_mbps=8.0)
    plan_ok = dispatch.plan_metaphlan_dispatch(
        p_no_uplink, db_label="mpa-vjun23", est_disk_gb=26.3, est_ram_gb=25.0, input_mode="local", local_input_bytes=8_000_000
    )
    plan_psi = dispatch.plan_metaphlan_dispatch(
        p_high_psi, db_label="mpa-vjun23", est_disk_gb=26.3, est_ram_gb=25.0, input_mode="local", local_input_bytes=8_000_000
    )
    assert plan_ok.steps[2].warning is None
    assert plan_psi.steps[2].warning is not None and "PSI" in plan_psi.steps[2].warning
    assert plan_psi.time_estimate is not None and plan_psi.time_estimate.t_upload_s == 8.0


@settings(max_examples=50)
@given(
    tool=st.sampled_from(["kraken2", "metaphlan", "humann", "megahit"]),
    disk_gb=st.floats(min_value=0.5, max_value=200.0, allow_nan=False, allow_infinity=False),
    b1=st.integers(min_value=0, max_value=20 * (1024**3)),
    delta=st.integers(min_value=0, max_value=20 * (1024**3)),
)
def test_multitool_ram_monotonicity(tool: str, disk_gb: float, b1: int, delta: int) -> None:
    r1 = dispatch.estimate_tool_ram_gb(tool, est_disk_gb=disk_gb, input_bytes=b1)
    r2 = dispatch.estimate_tool_ram_gb(tool, est_disk_gb=disk_gb, input_bytes=b1 + delta)
    assert r2 >= r1


def test_cache_metaphlan_curated_sizes_and_install_date_aliases() -> None:
    cases = [
        ("mpa_vJan21_CHOCOPhlAnSGB_202103-11072026", 23.6, 15.0, "mpa-vjan21", "2026-07-11"),
        ("mpa_vOct22_CHOCOPhlAnSGB_202403-10092024", 22.5, 20.0, "mpa-voct22", "2024-09-10"),
        ("mpa_vJun23_CHOCOPhlAnSGB_202403-15122026", 26.3, 25.0, "mpa-vjun23", "2026-12-15"),
        ("mpa_vJan25_CHOCOPhlAnSGB_202503-11062025", 40.2, 30.0, "mpa-vjan25", "2025-06-11"),
        ("mpa_vJan26_CHOCOPhlAnSGB_202611-01122026", 68.0, 30.0, "mpa-vjan26", "2026-12-01"),
        ("mpa_vJan21_TOY_CHOCOPhlAnSGB_202103-23012026", 0.03, 1.0, "mpa-toy", "2026-01-23"),
    ]
    for db_id, disk_gb, ram_gb, slug, ver in cases:
        e = cache.enrich_database_entry("metaphlan", db_id, db_id)
        assert e["est_disk_gb"] == disk_gb
        assert e["est_ram_gb"] == ram_gb
        assert e["alias_base"] == slug
        assert e["version"] == ver

    older = cache.enrich_database_entry("metaphlan", "mpa_vJun23_CHOCOPhlAnSGB_202403-30092024", "vJun23 old")
    newer = cache.enrich_database_entry("metaphlan", "mpa_vJun23_CHOCOPhlAnSGB_202403-15122026", "vJun23 new")
    assigned = cache._assign_unique_aliases([older, newer])
    by_id = {x["db_id"]: x["alias"] for x in assigned}
    assert by_id["mpa_vJun23_CHOCOPhlAnSGB_202403-15122026"] == "mpa-vjun23"
    assert by_id["mpa_vJun23_CHOCOPhlAnSGB_202403-30092024"] == "mpa-vjun23@2024-09-30"


def test_server_health_html_trap_and_failover_db_parity(monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths) -> None:
    # Reject usegalaxy.org 200 OK HTML SPA fallback on non-/api/ paths
    monkeypatch.setattr(
        "requests.get",
        lambda *_a, **_kw: SimpleNamespace(
            status_code=200,
            json=lambda: (_ for _ in ()).throw(ValueError("not json")),
        ),
    )
    ok, reason = auth.probe_server_health("https://usegalaxy.org")
    assert ok is False and reason == "Non-JSON response"

    monkeypatch.setattr(
        "requests.get",
        lambda *_a, **_kw: SimpleNamespace(status_code=200, json=lambda: {"version_major": "26.2"}),
    )
    assert auth.probe_server_health("https://usegalaxy.org") == (True, "26.2")

    # Seed DIFFERENT core_nt raw IDs on .eu vs .org (real live quirk) and standard-8 on .eu only
    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "2025-01-04_core_nt", "core_nt", "core_nt EU", 316.2, 395.8, "[]", 1),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.org", "kraken2", "2025-02-05_core_nt", "core_nt", "core_nt ORG", 316.2, 395.8, "[]", 1),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "std8_eu", "standard-8", "Standard-8", 7.5, 9.9, "[]", 1),
        )

    health_down_eu = lambda url: (False, "HTTP 503") if "usegalaxy.eu" in url else (True, "26.2")
    chosen, note = auth.select_healthy_server(
        "https://usegalaxy.eu",
        tool_name="kraken2",
        db_arg="core_nt",
        require_auth=True,
        paths=isolated_env,
        health_fn=health_down_eu,
    )
    assert chosen == "https://usegalaxy.org" and note is not None and "failing over" in note
    assert cache.resolve_db_identifier("core_nt", "kraken2", server=chosen, paths=isolated_env)["db_id"] == "2025-02-05_core_nt"

    # standard-8 is .eu-only -> must NOT falsely fail over to .org
    chosen_std8, note_std8 = auth.select_healthy_server(
        "https://usegalaxy.eu",
        tool_name="kraken2",
        db_arg="standard-8",
        require_auth=True,
        paths=isolated_env,
        health_fn=health_down_eu,
    )
    assert chosen_std8 == "https://usegalaxy.eu" and note_std8 is not None and "no suitable backup" in note_std8


def test_staging_magic_bytes_fasta_and_bz2(isolated_env: paths.GxPaths, tmp_path: Path) -> None:
    fake_gz = tmp_path / "spoof.fq.gz"
    fake_gz.write_text("@r1\nACGT\n+\nIIII\n", encoding="ascii")
    with pytest.raises(staging.StagingError, match="non-gzip"):
        staging.preflight_fastq(fake_gz)

    fa_r1 = tmp_path / "s_R1.fasta.bz2"
    fa_r2 = tmp_path / "s_R2.fasta.bz2"
    with bz2.open(fa_r1, "wt", encoding="ascii") as fh:
        fh.write(">READ1/1 desc\nACGT\nTGCA\n>READ2/1\nAAAA\nCCCC\n")
    with bz2.open(fa_r2, "wt", encoding="ascii") as fh:
        fh.write(">READ1/2 desc\nGGGG\nTTTT\n>READ2/2\nTTTT\nGGGG\n")

    pf1, pf2 = staging.validate_paired_fastqs(fa_r1, fa_r2)
    assert pf1.seq_format == "fasta" and pf1.compression == "bzip2" and pf1.compressed is True
    assert pf1.modal_read_len == 8 and pf1.phred_scale == "N/A" and pf2 is not None

    fq_r2 = tmp_path / "s_R2.fq"
    fq_r2.write_text("@READ1/2\nACGT\n+\nIIII\n", encoding="ascii")
    with pytest.raises(staging.StagingError, match="Mixed input formats"):
        staging.validate_paired_fastqs(fa_r1, fq_r2)

    gz_fa, created = staging.ensure_gzip_staged(fa_r1, paths=isolated_env, seq_format="fasta")
    assert created is True and gz_fa.name.endswith(".fasta.gz")
    assert staging.detect_seq_compression(gz_fa) == "gzip"
    with gzip.open(gz_fa, "rt", encoding="ascii") as fh:
        assert fh.read().startswith(">READ1/1")


def test_metaphlan_parser_boundaries_and_diversity(tmp_path: Path) -> None:
    p50 = tmp_path / "p50.tsv"
    p50.write_text(
        "#mpa_vJun23_CHOCOPhlAnSGB_202403\n"
        "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species\n"
        "UNCLASSIFIED\t-1\t50.00\t\n"
        "k__Bacteria\t2\t50.00\t\n"
        "k__Bacteria|s__Escherichia_coli\t562\t50.00\t\n"
        "k__Bacteria|s__Escherichia_coli|t__SGB10068\t\t50.00\t\n",
        encoding="utf-8",
    )
    s50 = local_runner.parse_metaphlan_profile(p50)
    assert s50.high_unclassified_warning is False
    assert s50.species_richness == 1
    assert s50.shannon_index == 0.0

    p5001 = tmp_path / "p5001.tsv"
    p5001.write_text(
        "UNCLASSIFIED\t-1\t50.01\t\n"
        "k__Bacteria|s__Bacillus_subtilis\t1423\t30.0\t\n"
        "k__Bacteria|s__Escherichia_coli\t562\t19.99\t\n"
        "k__Bacteria|s__Zero_sp\t999\t0.0\t\n",
        encoding="utf-8",
    )
    s5001 = local_runner.parse_metaphlan_profile(p5001)
    assert s5001.high_unclassified_warning is True
    assert s5001.species_richness == 2
    assert s5001.top_species[0].name == "Bacillus subtilis"


@settings(max_examples=40)
@given(abunds=st.lists(st.floats(min_value=0.1, max_value=50.0, allow_nan=False, allow_infinity=False), min_size=1, max_size=20))
def test_metaphlan_diversity_property(abunds: list[float], tmp_path_factory: pytest.TempPathFactory) -> None:
    d = tmp_path_factory.mktemp("mpa")
    p = d / "prof.tsv"
    total = sum(abunds)
    normed = [100.0 * a / total for a in abunds]
    lines = [f"k__Bacteria|s__Species_{i}\t{100 + i}\t{v:.6f}\t" for i, v in enumerate(normed)]
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    res = local_runner.parse_metaphlan_profile(p)
    assert res.species_richness == len(abunds)
    expected_h = -sum((v / 100.0) * math.log(v / 100.0) for v in normed)
    assert res.shannon_index == pytest.approx(expected_h, abs=1e-3)


def test_split_reads_and_metaphlan_galaxy_payloads(tmp_path: Path) -> None:
    captured: list[dict] = []

    class FakeGI:
        class tools:
            @staticmethod
            def run_tool(_hid, _tid, inputs):
                captured.append(inputs)
                return {"jobs": [{"id": "j1"}]}

        class jobs:
            @staticmethod
            def show_job(_jid, full_details=False):
                return {
                    "outputs": {
                        "output_file": {"id": "hda_prof"},
                        "sam_output_file": {"id": "hda_sam"},
                        "mapout": {"id": "hda_map"},
                        "classified_out_s": {"id": "hda_cls_s"},
                    },
                    "output_collections": {
                        "out_unclassified_paired": {"id": "col_unc"},
                    },
                }

        class dataset_collections:
            @staticmethod
            def show_dataset_collection(_cid):
                return {
                    "elements": [
                        {"element_identifier": "forward", "object": {"id": "hda_u1"}},
                        {"element_identifier": "reverse", "object": {"id": "hda_u2"}},
                    ]
                }

        class histories:
            @staticmethod
            def show_dataset(_hid, did):
                return {"id": did, "state": "ok", "file_size": 42}

        class datasets:
            @staticmethod
            def download_dataset(did, file_path, **_kw):
                Path(file_path).write_text(f"data:{did}\n", encoding="utf-8")

    galaxy_runner.submit_kraken2_job(
        FakeGI(),
        history_id="h1",
        kraken2_tool_id="k2",
        db_id="db1",
        input_ref_id="i1",
        is_paired=False,
        split_reads=True,
    )
    assert captured[0]["split_reads"] is True

    galaxy_runner.submit_metaphlan_job(
        FakeGI(),
        history_id="h1",
        metaphlan_tool_id="mpa",
        db_id="mpa_vJun23_CHOCOPhlAnSGB_202403-15122026",
        input_ref_id="r1",
        input_r2_id="r2",
        sample_id="s1",
    )
    assert captured[1]["inputs|in|raw_in|selector"] == "paired"
    assert captured[1]["inputs|in|raw_in|in_f"] == {"src": "hda", "id": "r1"}
    assert captured[1]["inputs|in|raw_in|in_r"] == {"src": "hda", "id": "r2"}
    assert captured[1]["inputs|db|cached_db"] == "mpa_vJun23_CHOCOPhlAnSGB_202403-15122026"

    saved_cls = galaxy_runner.extract_split_reads_outputs(
        FakeGI(), history_id="h1", job_id="j1", is_paired=False, classified_out=str(tmp_path / "cls.fq")
    )
    assert saved_cls == [tmp_path / "cls.fq"] and saved_cls[0].exists()

    saved_unc = galaxy_runner.extract_split_reads_outputs(
        FakeGI(), history_id="h1", job_id="j1", is_paired=True, unclassified_out=str(tmp_path / "unc#.fq")
    )
    assert saved_unc == [tmp_path / "unc_1.fq", tmp_path / "unc_2.fq"]
    assert all(p.exists() for p in saved_unc)

    prof_out = tmp_path / "prof.tsv"
    out_id, scratch_ids = galaxy_runner.extract_metaphlan_output(FakeGI(), history_id="h1", job_id="j1", target_path=prof_out)
    assert out_id == "hda_prof" and scratch_ids == ("hda_sam", "hda_map")


def test_cli_metaphlan_multicall_smart_tab_and_pipe_stdout(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    import typer
    from typer.main import get_command

    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO tools VALUES (?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "metaphlan", "toolshed.g2.bx.psu.edu/repos/iuc/metaphlan/metaphlan/4.3+galaxy0", "4.3+galaxy0", 9999999999),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "metaphlan", "mpa_vJun23_CHOCOPhlAnSGB_202403-15122026", "mpa-vjun23", "vJun23", 26.3, 25.0, "[]", 9999999999),
        )
        conn.execute(
            "INSERT INTO tools VALUES (?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy0", "2.17.2+galaxy0", 9999999999),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_std8_id", "standard-8", "Standard-8", 7.5, 9.9, "[]", 9999999999),
        )
    isolated_env.completion_index.write_text(
        json.dumps(
            {
                "updated_at": 9999999999,
                "server_url": "https://usegalaxy.eu",
                "local_kraken2": False,
                "local_metaphlan": False,
                "dbs": {},
                "tools": [],
                "histories": [],
            }
        ),
        encoding="utf-8",
    )

    # 1. `gx-metaphlan --help` clean multicall usage
    monkeypatch.setattr(sys, "argv", ["/usr/local/bin/gx-metaphlan", "--help"])
    with pytest.raises(SystemExit) as help_exc:
        cli.main()
    assert help_exc.value.code == 0
    import re as _re
    assert "Usage: gx-metaphlan [OPTIONS]" in _re.sub(r"\x1b\[[0-9;]*m", "", capsys.readouterr().out)

    # 2. _SmartCommand hides --nproc/--ram/--local-db in cloud mode for metaphlan
    root_cmd = get_command(cli.app)
    mpa_cmd = root_cmd.commands["metaphlan"]  # type: ignore[attr-defined]
    ctx_cloud = typer.Context(mpa_cmd)
    ctx_cloud.params["sra"] = "ERR2984773"
    opts = {it.value for it in mpa_cmd.shell_complete(ctx_cloud, "--")}
    assert "--db" in opts and "--tax-lev" in opts
    for hidden in ("--nproc", "--threads", "--ram", "--local-db", "--force-local", "--paired", "--r1"):
        assert hidden not in opts

    # 3. KRAKEN2_DB_PATH & KRAKEN2_NUM_THREADS env support + dropped flag tooltip on metaphlan
    runner = CliRunner()
    fq = tmp_path / "reads.fq"
    fq.write_text("@R1\nACGT\n+\nIIII\n", encoding="ascii")
    monkeypatch.setenv("KRAKEN2_DB_PATH", "standard-8")
    monkeypatch.setenv("KRAKEN2_NUM_THREADS", "6")
    res_k2 = runner.invoke(cli.app, ["kraken2", str(fq), "--dry-run"])
    assert res_k2.exit_code == 0, res_k2.output

    res_mpa = runner.invoke(cli.app, ["metaphlan", "--ena", "ERR2984773", "--db", "mpa-vjun23", "--nproc", "8", "--dry-run"])
    assert res_mpa.exit_code == 0, res_mpa.output
    assert "dropped --nproc 8" in " ".join(res_mpa.output.split())

    # 4. Mocked E2E `gx metaphlan` with --output - pipe-safe stdout & purge=True on SAM/mapout
    purged: list[tuple[str, str, bool]] = []
    monkeypatch.setattr(auth, "select_healthy_server", lambda url, **_kw: (url, None))

    class FakeMpaGI:
        url = "https://usegalaxy.eu/api"
        key = "test-api-key"

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return False

        class users:
            @staticmethod
            def get_current_user():
                return {"id": "u1", "email": "s@nust.edu.pk", "quota_percent": 10, "nice_total_disk_usage": "20 GB"}

        class histories:
            @staticmethod
            def get_histories(name=None, deleted=False):
                return [{"id": "h_in", "name": "gx-inputs"}] if name == "gx-inputs" else []

            @staticmethod
            def create_history(name):
                return {"id": "h_mpa", "name": name}

            @staticmethod
            def show_dataset(_hid, did):
                return {"id": did, "deleted": False, "purged": False, "state": "ok", "file_size": 500}

            @staticmethod
            def delete_dataset(hid, did, purge=False):
                purged.append((hid, did, purge))

        class tools:
            @staticmethod
            def _post(payload, url):
                return {"outputs": [{"id": "hda_ena_1"}]}

            @staticmethod
            def run_tool(_hid, _tid, _inputs):
                return {"jobs": [{"id": "j_mpa"}]}

        class jobs:
            @staticmethod
            def show_job(_jid, full_details=False):
                return {
                    "state": "ok",
                    "outputs": {
                        "output_file": {"id": "hda_prof"},
                        "sam_output_file": {"id": "hda_sam"},
                        "mapout": {"id": "hda_map"},
                    },
                }

        class datasets:
            @staticmethod
            def download_dataset(_did, file_path, **_kw):
                Path(file_path).write_text("UNCLASSIFIED\t-1\t5.0\t\nk__Bacteria|s__Escherichia_coli\t562\t95.0\t\n", encoding="utf-8")

    monkeypatch.setattr(auth, "make_client", lambda *_a, **_kw: FakeMpaGI())
    monkeypatch.setattr(
        staging,
        "resolve_ena_fastq_urls",
        lambda acc: {"accession": acc, "urls": ["ftp://ftp.sra.ebi.ac.uk/r.fq.gz"], "md5s": [""], "layout": "SINGLE"},
    )
    res_e2e = runner.invoke(
        cli.app,
        ["metaphlan", "--ena", "ERR2984773", "--db", "mpa-vjun23", "--output", str(tmp_path / "out.tsv"), "--purge", "--no-interactive"],
    )
    assert res_e2e.exit_code == 0, res_e2e.output
    assert (tmp_path / "out.tsv").exists() and (tmp_path / "out.summary.tsv").exists()
    assert purged == [("h_mpa", "hda_sam", True), ("h_mpa", "hda_map", True)]
