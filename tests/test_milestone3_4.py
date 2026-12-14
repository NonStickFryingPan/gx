"""Unit and end-to-end PoC tests for Milestone 3-4 (probe, dispatch, picker, staging, runners, CLI)."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from typer.testing import CliRunner

from gx import cli, dispatch, galaxy_runner, local_runner, paths, picker, probe, staging, state


@pytest.fixture()
def isolated_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> paths.GxPaths:
    monkeypatch.setenv("GX_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("GX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("GX_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setenv("GX_API_KEY", "test-api-key")
    p = paths.get_paths()
    p.ensure_dirs()
    return p


def _write_fastq(path: Path, records: list[tuple[str, str, str]], *, gz: bool = False) -> None:
    content = "".join(f"@{rid}\n{seq}\n+\n{qual}\n" for rid, seq, qual in records)
    if gz:
        with gzip.open(path, "wt", encoding="ascii") as fh:
            fh.write(content)
    else:
        path.write_text(content, encoding="ascii")


def test_probe_cgroup_and_wsl_detection(monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths) -> None:
    monkeypatch.setattr(probe.psutil, "virtual_memory", lambda: SimpleNamespace(total=16 * (1024**3), available=12 * (1024**3)))
    monkeypatch.setattr(probe, "_read_cgroup_memory", lambda: (4 * (1024**3), 3 * (1024**3)))
    monkeypatch.setattr(probe, "_detect_wsl2", lambda: True)

    res = probe.probe_system(input_paths=[Path("/mnt/c/data/reads.fq.gz")], paths=isolated_env)
    assert res.total_ram_gb == 4.0
    assert res.cgroup_limit_gb == 4.0
    # reserve = max(1.5, 0.15 * 4.0) = 1.5 -> usable = 3.0 - 1.5 = 1.5 GB
    assert res.usable_ram_gb == 1.5
    assert res.is_wsl2 is True
    assert res.slow_mnt_warning is True


def test_dispatch_rules_laptop_vs_workstation(tmp_path: Path) -> None:
    laptop = probe.LocalProbe(16.0, 10.0, 7.6, None, 8, 50.0, 50.0, False, False, None)
    plan = dispatch.plan_kraken2_dispatch(
        laptop,
        db_label="standard-full",
        est_disk_gb=70.0,
        est_ram_gb=88.0,
        input_mode="local",
    )
    steps = {s.step: s for s in plan.steps}
    assert steps["preflight_fastq"].location == "local"
    assert steps["kraken2"].location == "cloud"
    assert steps["report_summary"].location == "local"

    # --force-local on an 8 GB laptop emits clear OOM warning
    forced = dispatch.plan_kraken2_dispatch(
        laptop,
        db_label="standard-full",
        est_disk_gb=70.0,
        est_ram_gb=88.0,
        input_mode="local",
        force_local=True,
    )
    assert forced.kraken2_location == "local"
    assert forced.steps[2].warning is not None

    # Workstation with 192 GB usable RAM + local binary + DB dir can run locally
    local_db = tmp_path / "k2_db"
    local_db.mkdir()
    workstation = probe.LocalProbe(256.0, 220.0, 180.0, None, 32, 500.0, 500.0, False, False, "/usr/bin/kraken2")
    ws_plan = dispatch.plan_kraken2_dispatch(
        workstation,
        db_label="standard-full",
        est_disk_gb=70.0,
        est_ram_gb=88.0,
        input_mode="local",
        local_db_path=local_db,
    )
    assert ws_plan.kraken2_location == "local"


def test_picker_auto_pairing_and_fuzzy_filter(tmp_path: Path) -> None:
    _write_fastq(tmp_path / "zymo_S1_L001_R1_001.fastq.gz", [("r1/1", "ACGT", "IIII")], gz=True)
    _write_fastq(tmp_path / "zymo_S1_L001_R2_001.fastq.gz", [("r1/2", "TGCA", "IIII")], gz=True)
    _write_fastq(tmp_path / "orphan_R1.fq", [("r2/1", "AAAA", "IIII")], gz=False)
    _write_fastq(tmp_path / "single.fastq.gz", [("r3", "CCCC", "IIII")], gz=True)

    cands = picker.discover_fastq_pairs(tmp_path)
    by_sample = {c.sample: c for c in cands}
    assert by_sample["zymo_S1_L001"].r2 is not None and by_sample["zymo_S1_L001"].compressed is True
    assert by_sample["orphan"].is_orphan is True and by_sample["orphan"].r2 is None
    assert by_sample["single"].r2 is None and by_sample["single"].is_orphan is False

    peek = picker.peek_fastq_preview(tmp_path / "zymo_S1_L001_R1_001.fastq.gz")
    assert "Read len: 4 bp | Phred+33" in peek

    items = [
        picker.PickItem("standard-8", "standard-8 | ~10 GB RAM", "preview1"),
        picker.PickItem("pluspf", "pluspf | ~131 GB RAM", "preview2"),
    ]
    hits = picker.filter_candidates("std8", items)
    assert hits[0].value == "standard-8"


def test_staging_preflight_gzip_and_dedup(isolated_env: paths.GxPaths, tmp_path: Path) -> None:
    r1 = tmp_path / "sample_R1.fastq"
    r2 = tmp_path / "sample_R2.fastq"
    bad_r2 = tmp_path / "bad_R2.fastq"
    _write_fastq(r1, [("READ1/1", "ACGTACGT", "IIIIIIII")])
    _write_fastq(r2, [("READ1/2", "TGCATGCA", "IIIIIIII")])
    _write_fastq(bad_r2, [("OTHER/2", "TGCATGCA", "IIIIIIII")])

    pf1, pf2 = staging.validate_paired_fastqs(r1, r2)
    assert pf1.modal_read_len == 8 and pf1.phred_scale == "Phred+33" and pf2 is not None

    with pytest.raises(staging.StagingError, match="do not match"):
        staging.validate_paired_fastqs(r1, bad_r2)

    gz_path, created = staging.ensure_gzip_staged(r1, paths=isolated_env)
    assert created is True and gz_path.exists() and r1.exists()
    assert str(isolated_env.staging_dir) in str(gz_path)

    # Second call on .gz returns as-is without re-compressing
    same_path, created2 = staging.ensure_gzip_staged(gz_path, paths=isolated_env)
    assert created2 is False and same_path == gz_path

    # Verify SHA-256 dedup cache hit skips upload
    digest = staging.compute_sha256(gz_path)
    state.upsert_dataset_cache(
        isolated_env.state_db, "https://usegalaxy.eu", digest, "hda_cached", "hin", gz_path.name, gz_path.stat().st_size
    )
    fake_gi = SimpleNamespace(
        histories=SimpleNamespace(
            show_dataset=lambda hid, did: {"deleted": False, "purged": False, "state": "ok", "file_size": gz_path.stat().st_size}
        )
    )
    hda_id, cached = staging.upload_local_fastq_with_dedup(
        fake_gi,
        server_url="https://usegalaxy.eu",
        inputs_history_id="hin",
        local_path=gz_path,
        display_name=gz_path.name,
        paths=isolated_env,
    )
    assert cached is True and hda_id == "hda_cached"


def test_local_report_parser_and_diversity(tmp_path: Path) -> None:
    report = tmp_path / "zymo.report"
    report.write_text(
        "\n".join(
            [
                "60.00\t600\t600\tU\t0\tunclassified",
                "40.00\t400\t0\tR\t1\troot",
                "25.00\t250\t250\tS\t1423\tBacillus subtilis",
                "15.00\t150\t150\tS\t562\tEscherichia coli",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    summary = local_runner.parse_kraken2_report(report)
    assert summary.total_reads == 1000
    assert summary.classified_pct == 40.0
    assert summary.unclassified_pct == 60.0
    assert summary.high_unclassified_warning is True
    assert summary.species_richness == 2
    assert summary.shannon_index > 0.6
    assert summary.top_species[0].name == "Bacillus subtilis"

    tsv_out = tmp_path / "zymo.summary.tsv"
    local_runner.write_summary_tsv(summary, tsv_out)
    assert "Bacillus subtilis\t250\t25.00" in tsv_out.read_text(encoding="utf-8")


def test_galaxy_cleanup_consent_and_cli_e2e(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path
) -> None:
    from gx import auth, cache

    # Seed catalog cache with standard-8 (no Bracken match) and pluspf-8 (has Bracken match)
    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO tools VALUES (?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy0", "2.17.2+galaxy0", 1),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_std8_id", "standard-8", "Standard-8", 7.5, 9.9, "[]", 1),
        )

    r1 = tmp_path / "zymo_R1.fq.gz"
    r2 = tmp_path / "zymo_R2.fq.gz"
    _write_fastq(r1, [("READ1/1", "ACGTACGTAC", "IIIIIIIIII")], gz=True)
    _write_fastq(r2, [("READ1/2", "TGCATGCATG", "IIIIIIIIII")], gz=True)

    runner = CliRunner()

    # 1. Non-TTY --bracken on DB with no Bracken match fails fast pre-flight
    res_bracken = runner.invoke(
        cli.app,
        ["kraken2", "--r1", str(r1), "--r2", str(r2), "--db", "standard-8", "--bracken", "--dry-run"],
    )
    assert res_bracken.exit_code == 2

    # 2. --dry-run explains local vs cloud dispatch cleanly
    out_report = tmp_path / "zymo.kraken2.report"
    res_dry = runner.invoke(
        cli.app,
        ["kraken2", "--r1", str(r1), "--r2", str(r2), "--db", "standard-8", "-o", str(out_report), "--dry-run"],
    )
    assert res_dry.exit_code == 0, res_dry.output
    assert "Dispatch Plan" in res_dry.output
    assert "CLOUD" in res_dry.output

    # 3. Full mocked cloud execution + atomic download + report summary + consent purge=True
    deleted_calls: list[tuple[str, str, bool]] = []
    submitted_payloads: list[dict] = []

    r1_size = r1.stat().st_size
    r2_size = r2.stat().st_size
    storage_closed = {"closed": False}

    class FakeStorage:
        def close(self) -> None:
            storage_closed["closed"] = True

    class FakeUploader:
        # Matches real tusclient.uploader.Uploader (NO .file_size attribute!)
        def __init__(self, size: int) -> None:
            self._size = size
            self.offset = 0
            self.session_id = "tus_sess_1"
            self.url_storage = FakeStorage()

        def get_file_size(self) -> int:
            return self._size

        def get_offset(self) -> int:
            return self.offset

        def upload_chunk(self) -> None:
            self.offset = self._size

    class FakeGI:
        url = "https://usegalaxy.eu/api"
        key = "test-api-key"

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        @staticmethod
        def get_tus_uploader(path, **_kw):
            return FakeUploader(Path(path).stat().st_size)

        class users:
            @staticmethod
            def get_current_user():
                return {"id": "u1", "email": "student@nust.edu.pk", "quota_percent": 12, "nice_total_disk_usage": "30 GB"}

        class histories:
            @staticmethod
            def get_histories(name=None, deleted=False):
                return [{"id": "h_inputs", "name": "gx-inputs"}] if name == "gx-inputs" else []

            @staticmethod
            def create_history(name):
                return {"id": "h_run_1", "name": name}

            @staticmethod
            def copy_dataset(history_id, dataset_id, source="hda"):
                return {"id": f"copied_{dataset_id}"}

            @staticmethod
            def create_dataset_collection(history_id, desc):
                return {"id": "hdca_pair_1"}

            @staticmethod
            def show_dataset(history_id, dataset_id):
                sz = r1_size if dataset_id == "hda_r1" else 120
                return {"id": dataset_id, "deleted": False, "purged": False, "state": "ok", "file_size": sz}

            @staticmethod
            def delete_dataset(history_id, dataset_id, purge=False):
                deleted_calls.append((history_id, dataset_id, purge))

        class tools:
            @staticmethod
            def post_to_fetch(path, history_id, session_id, **_kw):
                return {"outputs": [{"id": "hda_r2_uploaded"}]}

            @staticmethod
            def run_tool(history_id, tool_id, inputs):
                submitted_payloads.append(inputs)
                return {"jobs": [{"id": "job_123"}]}

        class jobs:
            @staticmethod
            def show_job(job_id, full_details=False):
                return {
                    "id": job_id,
                    "state": "ok",
                    "outputs": {
                        "report_output": {"id": "hda_report"},
                        "output": {"id": "hda_per_read"},
                    },
                }

        class datasets:
            @staticmethod
            def download_dataset(dataset_id, file_path=None, **_kw):
                Path(file_path).write_text(
                    "10.00\t100\t100\tU\t0\tunclassified\n"
                    "90.00\t900\t0\tR\t1\troot\n"
                    "90.00\t900\t900\tS\t1423\tBacillus subtilis\n",
                    encoding="utf-8",
                )
                return file_path

    # Seed r1 for SHA-256 dedup hit, leave r2 uncached so Tus upload also runs end-to-end
    state.upsert_dataset_cache(isolated_env.state_db, "https://usegalaxy.eu", staging.compute_sha256(r1), "hda_r1", "h_inputs", r1.name, r1_size)

    monkeypatch.setattr(auth, "make_client", lambda url, key: FakeGI())
    monkeypatch.setattr(cli, "app", cli.app)
    monkeypatch.setattr("gx.auth.make_client", lambda url, key: FakeGI())
    monkeypatch.setattr(galaxy_runner, "is_interactive_tty", lambda **_kw: False)

    res_run = runner.invoke(
        cli.app,
        ["kraken2", "--r1", str(r1), "--r2", str(r2), "--db", "standard-8", "-o", str(out_report), "--purge"],
    )
    assert res_run.exit_code == 0, res_run.output
    assert storage_closed["closed"] is True
    assert out_report.exists()
    assert out_report.with_suffix(".summary.tsv").exists()
    assert "Bacillus subtilis" in res_run.output
    assert submitted_payloads[0]["single_paired|single_paired_selector"] == "collection"
    assert submitted_payloads[0]["report|create_report"] == "true"
    assert deleted_calls == [("h_run_1", "hda_per_read", True)]
    with state.connect_state(isolated_env.state_db) as conn:
        logs = conn.execute("SELECT step_name FROM step_logs").fetchall()
        assert {row["step_name"] for row in logs} >= {"preflight_fastq", "stage_inputs", "kraken2", "report_summary"}

    # 4. Verify `gx status` and `gx doctor --offline`
    res_status = runner.invoke(cli.app, ["status"])
    assert res_status.exit_code == 0 and "ok (purged)" in res_status.output
    res_doc = runner.invoke(cli.app, ["doctor", "--offline"])
    assert res_doc.exit_code == 0 and "Memory" in res_doc.output

    # 5. Verify `gx attach` reconnects to a detached run cleanly
    state.record_run(
        isolated_env.state_db,
        "detached1",
        "gx kraken2",
        "https://usegalaxy.eu",
        status="running",
        history_id="h_run_1",
        job_id="job_123",
        dispatch={"output_path": str(tmp_path / "detached.report"), "sample_label": "detached_sample"},
    )
    res_attach = runner.invoke(cli.app, ["attach", "detached1", "--keep-remote"])
    assert res_attach.exit_code == 0, res_attach.output
    assert (tmp_path / "detached.report").exists()


