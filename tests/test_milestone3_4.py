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


def test_ena_and_fasterq_collection_unwrap(monkeypatch: pytest.MonkeyPatch) -> None:
    # Mock ENA Portal API 3-URL response (unpaired + _1 + _2)
    fake_resp = SimpleNamespace(
        status_code=200,
        json=lambda: [
            {
                "run_accession": "ERR2984773",
                "fastq_ftp": (
                    "ftp.sra.ebi.ac.uk/vol1/ERR2984773.fastq.gz;"
                    "ftp.sra.ebi.ac.uk/vol1/ERR2984773_1.fastq.gz;"
                    "ftp.sra.ebi.ac.uk/vol1/ERR2984773_2.fastq.gz"
                ),
                "fastq_md5": "skip;aaa;bbb",
                "library_layout": "PAIRED",
            }
        ],
    )
    monkeypatch.setattr("requests.get", lambda *_a, **_kw: fake_resp)
    ena = staging.resolve_ena_fastq_urls("ERR2984773")
    assert ena is not None and len(ena["urls"]) == 2
    assert ena["urls"][0].startswith("ftp://") and ena["urls"][0].endswith("_1.fastq.gz")
    assert ena["urls"][1].endswith("_2.fastq.gz")
    assert ena["md5s"] == ["aaa", "bbb"]

    # Mock fasterq_dump list:paired unwrap into top-level paired HDCA
    captured_tool_calls: list[tuple[str, dict]] = []
    fake_gi = SimpleNamespace(
        tools=SimpleNamespace(
            run_tool=lambda hid, tid, inp: (
                captured_tool_calls.append((tid, inp))
                or {
                    "jobs": [{"id": "j_fq"}],
                    "output_collections": [{"id": "col_list_paired", "collection_type": "list:paired"}],
                }
            )
        ),
        jobs=SimpleNamespace(show_job=lambda jid, full_details=False: {"state": "ok"}),
        dataset_collections=SimpleNamespace(
            show_dataset_collection=lambda cid: {
                "elements": [
                    {
                        "object": {
                            "id": "sub_paired",
                            "collection_type": "paired",
                            "elements": [
                                {"element_identifier": "forward", "object": {"id": "hda_f"}},
                                {"element_identifier": "reverse", "object": {"id": "hda_r"}},
                            ],
                        }
                    }
                ]
            }
        ),
        histories=SimpleNamespace(create_dataset_collection=lambda hid, desc: {"id": "top_hdca_paired"}),
    )
    ref_id, is_paired = staging.fetch_accession_via_fasterq(fake_gi, "h1", "SRR000001", "fasterq_tid")
    assert ref_id == "top_hdca_paired" and is_paired is True
    assert captured_tool_calls[0][0] == "fasterq_tid"
    assert captured_tool_calls[0][1]["input|accession"] == "SRR000001"


def test_tus_retry_cli_guards_clean_and_completion_budget(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path
) -> None:
    import time
    import requests
    from tusclient.exceptions import TusCommunicationError
    from gx import auth, cache

    # 1. Tus chunk retry calls get_offset() and closes TinyDB url_storage before unlink
    fq = tmp_path / "retry.fq.gz"
    _write_fastq(fq, [("R1/1", "ACGT", "IIII")], gz=True)
    closed_flag = {"closed": False, "attempts": 0}

    class RetryStorage:
        def close(self) -> None:
            closed_flag["closed"] = True

    class RetryUploader:
        def __init__(self, sz: int) -> None:
            self._sz = sz
            self.offset = 0
            self.session_id = "sess_retry"
            self.url_storage = RetryStorage()

        def get_offset(self) -> int:
            return self.offset

        def upload_chunk(self) -> None:
            closed_flag["attempts"] += 1
            if closed_flag["attempts"] == 1:
                raise TusCommunicationError("transient", 503, b"")
            self.offset = self._sz

    monkeypatch.setattr(staging.time, "sleep", lambda _s: None)
    fake_gi = SimpleNamespace(
        get_tus_uploader=lambda path, **_kw: RetryUploader(Path(path).stat().st_size),
        tools=SimpleNamespace(post_to_fetch=lambda *_a, **_kw: {"outputs": [{"id": "hda_ok"}]}),
        histories=SimpleNamespace(show_dataset=lambda hid, did: {"state": "ok"}),
    )
    hda, cached = staging.upload_local_fastq_with_dedup(
        fake_gi,
        server_url="https://usegalaxy.eu",
        inputs_history_id="h_in",
        local_path=fq,
        display_name=fq.name,
        paths=isolated_env,
    )
    assert hda == "hda_ok" and cached is False and closed_flag["closed"] is True and closed_flag["attempts"] == 2

    # 2. CLI input guards: conflicting flags, offline cache miss, and --force-local without binary
    runner = CliRunner()
    res_conflict = runner.invoke(cli.app, ["kraken2", "--r1", str(fq), "--sra", "ERR2984773", "--db", "standard-8"])
    assert res_conflict.exit_code == 2

    monkeypatch.setattr(cache, "sync_cache", lambda **_kw: (_ for _ in ()).throw(requests.ConnectionError("offline")))
    res_offline_miss = runner.invoke(cli.app, ["kraken2", "--ena", "ERR2984773", "--db", "standard-8", "--dry-run"])
    assert res_offline_miss.exit_code == 1

    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_std8", "standard-8", "Standard-8", 7.5, 9.9, "[]", 1),
        )
    res_force_local = runner.invoke(
        cli.app, ["kraken2", "--reads", str(fq), "--db", "standard-8", "--force-local"]
    )
    assert res_force_local.exit_code == 2

    # 3. `gx clean --failed --yes` deletes ONLY reminders for purged failed history
    state.record_run(isolated_env.state_db, "run_ok", "gx kraken2", "https://usegalaxy.eu", status="ok (reminded)", history_id="h_ok")
    state.record_run(isolated_env.state_db, "run_err", "gx kraken2", "https://usegalaxy.eu", status="error", history_id="h_err")
    state.add_reminder(isolated_env.state_db, "run_ok", "https://usegalaxy.eu", "Keep reminder", history_id="h_ok")
    state.add_reminder(isolated_env.state_db, "run_err", "https://usegalaxy.eu", "Remove failed reminder", history_id="h_err")

    purged_hids: list[str] = []

    class FakeCleanGI:
        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return False

        histories = SimpleNamespace(
            get_histories=lambda deleted=False: [
                {"id": "h_ok", "name": "gx-run-run_ok-kraken2"},
                {"id": "h_err", "name": "gx-run-run_err-kraken2"},
            ],
            delete_history=lambda hid, purge=False: purged_hids.append(hid),
        )

    monkeypatch.setattr(auth, "make_client", lambda url, key: FakeCleanGI())
    res_clean = runner.invoke(cli.app, ["clean", "--failed", "--yes"])
    assert res_clean.exit_code == 0, res_clean.output
    assert purged_hids == ["h_err"]
    remaining = state.list_reminders(isolated_env.state_db)
    assert len(remaining) == 1 and remaining[0]["history_id"] == "h_ok"

    # 4. Completion callback <50 ms latency budget + baseauth + quota 95% guard
    isolated_env.completion_index.write_text(
        json.dumps({"dbs": {"kraken2": [{"value": "standard-8", "raw_id": "id1", "help": "~10 GB RAM"}]}}),
        encoding="utf-8",
    )
    ctx = SimpleNamespace(params={"tool": "kraken2"}, command=SimpleNamespace(name="kraken2"))
    t0 = time.perf_counter()
    hits = cli._complete_cached_dbs(ctx, "stan")  # type: ignore[arg-type]
    assert (time.perf_counter() - t0) < 0.05 and hits[0][0] == "standard-8"

    quota_gi = SimpleNamespace(users=SimpleNamespace(get_current_user=lambda: {"quota_percent": 96, "nice_total_disk_usage": "240 GB"}))
    with pytest.raises(galaxy_runner.GalaxyRunError, match="96%"):
        galaxy_runner.check_quota_before_run(quota_gi)


def test_dropin_multicall_native_flags_and_auto_cache(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path
) -> None:
    import sys
    import time
    from gx import auth, cache

    # 1. Cache staleness check triggers auto-sync on missing/expired index, skips when fresh
    assert cache.is_cache_stale(paths=isolated_env) is True
    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO tools VALUES (?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "toolshed.g2.bx.psu.edu/repos/iuc/kraken2/kraken2/2.17.2+galaxy0", "2.17.2+galaxy0", 1),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_std8", "standard-8", "Standard-8", 7.5, 9.9, "[]", 1),
        )
    isolated_env.completion_index.write_text(
        json.dumps({"updated_at": int(time.time()), "server_url": "https://usegalaxy.eu", "dbs": {"kraken2": []}}),
        encoding="utf-8",
    )
    assert cache.is_cache_stale(paths=isolated_env) is False
    assert cache.ensure_cache_fresh(paths=isolated_env) is False

    # Expired (>7 days) triggers auto-sync
    isolated_env.completion_index.write_text(
        json.dumps({"updated_at": 1000, "server_url": "https://usegalaxy.eu", "dbs": {"kraken2": []}}),
        encoding="utf-8",
    )
    assert cache.is_cache_stale(paths=isolated_env) is True

    # 2. Native kraken2 CLI syntax (`--paired r1 r2 --threads 8 --use-names --gzip-compressed --report ... --output -`)
    r1 = tmp_path / "nat_R1.fq.gz"
    r2 = tmp_path / "nat_R2.fq.gz"
    _write_fastq(r1, [("READ1/1", "ACGT", "IIII")], gz=True)
    _write_fastq(r2, [("READ1/2", "TGCA", "IIII")], gz=True)
    nat_report = tmp_path / "nat.report"

    # Keep completion_index fresh so no network call occurs
    isolated_env.completion_index.write_text(
        json.dumps({"updated_at": int(time.time()), "server_url": "https://usegalaxy.eu", "dbs": {"kraken2": []}}),
        encoding="utf-8",
    )
    runner = CliRunner()
    res_native = runner.invoke(
        cli.app,
        [
            "kraken2",
            "--db",
            "standard-8",
            "--threads",
            "8",
            "--use-names",
            "--gzip-compressed",
            "--paired",
            str(r1),
            str(r2),
            "--report",
            str(nat_report),
            "--output",
            "-",
            "--dry-run",
        ],
    )
    assert res_native.exit_code == 0, res_native.output
    assert "Dispatch Plan" in res_native.output

    # 3. Multicall `gx-kraken2` argv[0] dispatch
    captured_args: list[list[str]] = []
    monkeypatch.setattr(cli, "app", lambda: captured_args.append(list(sys.argv)))
    monkeypatch.setattr(sys, "argv", ["/usr/local/bin/gx-kraken2", "--db", "standard-8", "--dry-run"])
    cli.main()
    assert captured_args == [["/usr/local/bin/gx-kraken2", "kraken2", "--db", "standard-8", "--dry-run"]]

    # 4. Auto-onboarding in interactive TTY when unauthenticated
    monkeypatch.delenv("GX_API_KEY", raising=False)
    monkeypatch.setattr(cli, "_perform_auth_login", lambda **_kw: ("https://usegalaxy.eu", "new-key"))
    assert auth.load_api_key("https://usegalaxy.eu", paths=isolated_env) == (None, "missing")


def test_ux_polish_regressions(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    import os
    import sys
    from gx import auth, galaxy_runner, local_runner

    runner = CliRunner()

    # 1. `gx-kraken2 --help` shows clean `Usage: gx-kraken2` (not `gx-kraken2 kraken2`) and `--version` works
    monkeypatch.setattr(sys, "argv", ["/usr/local/bin/gx-kraken2", "--help"])
    with pytest.raises(SystemExit) as help_exc:
        cli.main()
    assert help_exc.value.code == 0
    import re as _re
    help_out = _re.sub(r"\x1b\[[0-9;]*m", "", capsys.readouterr().out)
    assert "Usage: gx-kraken2 [OPTIONS]" in help_out and "gx-kraken2 kraken2" not in help_out

    # 2. `gx auth config --purge-policy` updates and rejects invalid values
    res_cfg = runner.invoke(cli.app, ["auth", "config", "--purge-policy", "always"])
    assert res_cfg.exit_code == 0 and auth.load_config(isolated_env)["purge_policy"] == "always"
    res_bad_cfg = runner.invoke(cli.app, ["auth", "config", "--purge-policy", "bogus"])
    assert res_bad_cfg.exit_code == 2

    # 3. `gx status --json` exposes runs + reminders cleanly
    state.record_run(
        isolated_env.state_db,
        "r_ux1",
        "gx kraken2",
        "https://usegalaxy.eu",
        status="ok (purged)",
        dispatch={"sample_label": "zymo", "target_db": "standard-8", "steps": [{"step": "kraken2", "location": "cloud"}]},
    )
    res_stat_json = runner.invoke(cli.app, ["status", "--json"])
    assert res_stat_json.exit_code == 0
    payload = json.loads(res_stat_json.output)
    assert payload["runs"][0]["run_id"] == "r_ux1"

    # 4. Cleanup consent re-prompts on invalid choice instead of silently keeping
    purged: list[tuple[str, str, bool]] = []

    class ConsentGI:
        class users:
            @staticmethod
            def get_current_user():
                return {"quota_percent": 5}

        class histories:
            @staticmethod
            def show_dataset(hid, did):
                return {"deleted": False, "purged": False, "file_size": 1024**3}

            @staticmethod
            def delete_dataset(hid, did, purge=False):
                purged.append((hid, did, purge))

    answers = iter(["invalid", "yes"])
    monkeypatch.setattr(galaxy_runner, "is_interactive_tty", lambda **_kw: True)
    monkeypatch.setattr("typer.prompt", lambda *_a, **_kw: next(answers))
    outcome = galaxy_runner.handle_cleanup_consent(
        ConsentGI(),
        run_id="r_ux1",
        server_url="https://usegalaxy.eu",
        history_id="h1",
        per_read_id="ds1",
        purge_flag=None,
        paths=isolated_env,
    )
    assert outcome == "purged" and purged == [("h1", "ds1", True)]

    # 5. Deterministic gzip staging produces identical SHA-256 across calls
    raw_fq = tmp_path / "det.fastq"
    _write_fastq(raw_fq, [("r1", "ACGT", "IIII")], gz=False)
    gz1, _ = staging.ensure_gzip_staged(raw_fq, paths=isolated_env)
    sha1 = staging.compute_sha256(gz1)
    gz1.unlink()
    gz2, _ = staging.ensure_gzip_staged(raw_fq, paths=isolated_env)
    sha2 = staging.compute_sha256(gz2)
    assert sha1 == sha2

    # 6. Dispatch stage_inputs does not claim Tus upload when Kraken2 runs locally
    db_dir = tmp_path / "local_k2"
    db_dir.mkdir()
    ws = probe.LocalProbe(256.0, 220.0, 180.0, None, 16, 200.0, 200.0, False, False, "/usr/bin/kraken2")
    local_plan = dispatch.plan_kraken2_dispatch(
        ws, db_label="local_k2", est_disk_gb=8.0, est_ram_gb=10.0, input_mode="local", local_db_path=db_dir
    )
    assert local_plan.kraken2_location == "local"
    assert "Tus upload" not in " ".join(local_plan.steps[1].reasons)
    assert probe.probe_system(check_cwd_fallback=False, paths=isolated_env).slow_mnt_warning is False

    # 7. Local runner uses os.devnull (never "--output -") and creates output parent directories
    captured_cmd: list[list[str]] = []
    monkeypatch.setattr(
        local_runner.subprocess,
        "run",
        lambda cmd, **_kw: (captured_cmd.append(cmd), SimpleNamespace(returncode=0, stderr=""))[1],
    )
    nested_rep = tmp_path / "sub" / "out.report"
    local_runner.run_local_kraken2("kraken2", local_db=db_dir, r1=raw_fq, r2=None, report_out=nested_rep, quick=True)
    assert nested_rep.parent.is_dir()
    assert "--quick" in captured_cmd[0]
    assert captured_cmd[0][captured_cmd[0].index("--output") + 1] == os.devnull

    # 8. `gx viz` builds standalone HTML offline with XSS-safe escaping and optional Bracken comparison
    from gx import viz

    rep_viz = tmp_path / "sample.kraken2.report"
    rep_viz.write_text(
        "10.00\t100\t100\tU\t0\tunclassified\n"
        "90.00\t900\t0\tR\t1\troot\n"
        "90.00\t900\t900\tS\t1423\tBacillus <script>alert(1)</script>\n",
        encoding="utf-8",
    )
    brk_viz = tmp_path / "sample.bracken.tsv"
    brk_viz.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Bacillus subtilis\t1423\tS\t900\t50\t950\t0.95\n",
        encoding="utf-8",
    )
    html_out = tmp_path / "dash.html"
    res_viz = runner.invoke(cli.app, ["viz", str(rep_viz), "--bracken", str(brk_viz), "-o", str(html_out)])
    assert res_viz.exit_code == 0, res_viz.output
    html_text = html_out.read_text(encoding="utf-8")
    assert "<script>alert(1)</script>" not in html_text and "&lt;script&gt;" in html_text
    assert "Bracken 95.00%" in html_text
    assert viz.generate_kraken2_html(rep_viz).suffix == ".html"

    # 9. Industry-standard help flags (-h, --help, -help) and --version work across gx and gx-kraken2
    for flag in ("-h", "--help", "-help", "--version"):
        res_h = runner.invoke(cli.app, [flag])
        assert res_h.exit_code == 0, (flag, res_h.output)
    monkeypatch.setattr(sys, "argv", ["/usr/local/bin/gx-kraken2", "-help"])
    with pytest.raises(SystemExit) as single_help_exc:
        cli.main()
    assert single_help_exc.value.code == 0
    assert "Input Sources" in capsys.readouterr().out

    # 10. PoC 1:1 native flags (--minimum-base-quality, report flags, -v, KRAKEN2_DEFAULT_DB, --output vs --report)
    local_runner.run_local_kraken2(
        "kraken2",
        local_db=db_dir,
        r1=raw_fq,
        r2=None,
        report_out=nested_rep,
        memory_mapping=True,
        gzip_compressed=True,
        use_mpa_style=True,
        report_zero_counts=True,
        report_minimizer_data=True,
        min_base_quality=20,
    )
    cmd_full = captured_cmd[-1]
    for expected_flag in ("--memory-mapping", "--gzip-compressed", "--use-mpa-style", "--report-zero-counts", "--report-minimizer-data", "--minimum-base-quality"):
        assert expected_flag in cmd_full

    # 8-column minimizer report + 2-column MPA report parsing
    rep8 = tmp_path / "min8.report"
    rep8.write_text(
        "10.00\t100\t100\t50\t40\tU\t0\tunclassified\n"
        "90.00\t900\t0\t500\t300\tR\t1\troot\n"
        "90.00\t900\t900\t500\t300\tS\t562\tEscherichia coli\n",
        encoding="utf-8",
    )
    s8 = local_runner.parse_kraken2_report(rep8)
    assert s8.total_reads == 1000 and s8.species_richness == 1 and s8.top_species[0].taxid == 562

    rep_mpa = tmp_path / "mpa.report"
    rep_mpa.write_text("d__Bacteria\t900\nd__Bacteria|s__Escherichia_coli\t900\n", encoding="utf-8")
    s_mpa = local_runner.parse_kraken2_report(rep_mpa)
    assert s_mpa.is_mpa is True and s_mpa.species_richness == 1

    # KRAKEN2_DEFAULT_DB + --minimum-base-quality + --use-mpa-style + --output <non-.report> keeps report separate
    from gx import cache

    captured_payloads: list[dict] = []
    class FakeToolGI:
        class tools:
            @staticmethod
            def run_tool(_hid, _tid, inputs):
                captured_payloads.append(inputs)
                return {"jobs": [{"id": "j_flags"}]}
    galaxy_runner.submit_kraken2_job(
        FakeToolGI(),
        history_id="h1",
        kraken2_tool_id="k2",
        db_id="std8",
        input_ref_id="i1",
        is_paired=False,
        use_mpa_style=True,
        report_zero_counts=True,
        report_minimizer_data=True,
    )
    assert captured_payloads[0]["report|use_mpa_style"] is True
    assert captured_payloads[0]["report|report_zero_counts"] is True
    assert captured_payloads[0]["report|report_minimizer_data"] is True

    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT OR REPLACE INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_std8_id", "standard-8", "Standard-8", 7.5, 9.9, "[]", 9999999999),
        )
    isolated_env.completion_index.write_text(
        json.dumps({"updated_at": 9999999999, "server_url": "https://usegalaxy.eu", "dbs": {}, "tools": [], "histories": []}),
        encoding="utf-8",
    )
    monkeypatch.setenv("KRAKEN2_DEFAULT_DB", "standard-8")
    out_reads = tmp_path / "reads.kraken"
    res_native_extra = runner.invoke(
        cli.app,
        [
            "kraken2",
            str(raw_fq),
            "--minimum-base-quality",
            "15",
            "--use-mpa-style",
            "--report-zero-counts",
            "--report-minimizer-data",
            "--output",
            str(out_reads),
            "--dry-run",
        ],
    )
    assert res_native_extra.exit_code == 0, res_native_extra.output
    monkeypatch.setattr(sys, "argv", ["/usr/local/bin/gx-kraken2", "-v"])
    cli.main()
    assert "gx " in capsys.readouterr().out

    # 11. Context-aware <TAB> autocompletion & auto-dropping cloud threads/RAM flags with brief tooltip
    import typer
    from typer.main import get_command

    root_cmd = get_command(cli.app)
    k2_cmd = root_cmd.commands["kraken2"]  # type: ignore[attr-defined]
    ctx_cloud = typer.Context(k2_cmd)
    ctx_cloud.params["sra"] = "ERR2984773"
    cloud_opts = {it.value for it in k2_cmd.shell_complete(ctx_cloud, "--")}
    assert "--db" in cloud_opts and "--report" in cloud_opts and "--minimum-base-quality" in cloud_opts
    for hidden_or_irrelevant in ("--gzip-compressed", "--memory-mapping", "--ram", "--min-base-quality", "--threads", "--local-db", "--force-local", "--paired", "--r1"):
        assert hidden_or_irrelevant not in cloud_opts

    ctx_local = typer.Context(k2_cmd)
    ctx_local.params["local_db"] = db_dir
    local_opts = {it.value for it in k2_cmd.shell_complete(ctx_local, "--")}
    assert "--threads" in local_opts
    assert "--gzip-compressed" not in local_opts

    # Cloud run accepts --threads / --memory-mapping / --ram cleanly, drops them, and prints brief notice
    res_drop = runner.invoke(
        cli.app,
        ["kraken2", "--ena", "ERR2984773", "--db", "standard-8", "--threads", "8", "--memory-mapping", "--ram", "16G", "--dry-run"],
    )
    assert res_drop.exit_code == 0, res_drop.output
    norm_drop = " ".join(res_drop.output.split())
    assert "dropped --threads 8, --memory-mapping, --ram 16G" in norm_drop

    res_nodrop = runner.invoke(cli.app, ["kraken2", "--ena", "ERR2984773", "--db", "standard-8", "--dry-run"])
    assert res_nodrop.exit_code == 0 and "dropped " not in res_nodrop.output

    # 12. Small-job dispatcher recommends local execution when hardware fits, or confirms cloud fallback gracefully
    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT OR REPLACE INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_viral_id", "viral", "Viral (0.6 GB)", 0.6, 1.3, "[]", 9999999999),
        )
    small_ws = probe.LocalProbe(16.0, 12.0, 8.0, None, 8, 50.0, 50.0, False, False, None)
    p_small = dispatch.plan_kraken2_dispatch(
        small_ws, db_label="viral", est_disk_gb=0.6, est_ram_gb=1.3, input_mode="local", local_db_path=None
    )
    assert p_small.kraken2_location == "cloud" and p_small.fits_local_hardware is True and p_small.should_prompt_local_faster is True

    monkeypatch.setattr(probe, "probe_system", lambda **_kw: small_ws)
    monkeypatch.setattr(picker, "is_interactive_tty", lambda **_kw: True)
    monkeypatch.setattr("typer.confirm", lambda *_a, **_kw: False)
    res_local_rec = runner.invoke(cli.app, ["kraken2", str(raw_fq), "--db", "viral", "--force"])
    assert res_local_rec.exit_code == 0, res_local_rec.output
    assert "Local Run Recommended" in res_local_rec.output
