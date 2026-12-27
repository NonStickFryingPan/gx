"""Tests for Month 4/5 reproducible metagenomics pipeline, tool wrappers, manifests, and RO-Crate export."""

from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from typer.testing import CliRunner

from gx import cache, cli, galaxy_runner, local_runner, paths, pipeline, state


@pytest.fixture()
def isolated_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> paths.GxPaths:
    monkeypatch.setenv("GX_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("GX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("GX_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setenv("GX_API_KEY", "test-api-key")
    p = paths.get_paths()
    p.ensure_dirs()
    return p


def test_pipeline_presets_and_toml_config(tmp_path: Path) -> None:
    assert pipeline.resolve_pipeline_steps("qc") == ("fastp",)
    assert "humann" in pipeline.resolve_pipeline_steps("profile", with_humann=True)
    assert pipeline.resolve_pipeline_steps("amr")[-1] == "contig_kraken2"
    assert pipeline.resolve_pipeline_steps("mag")[-1] == "checkm2"
    assert len(pipeline.resolve_pipeline_steps("full")) == 14
    assert pipeline.resolve_pipeline_steps("qc", custom_steps=["fastp", "megahit"]) == ("fastp", "megahit")

    with pytest.raises(ValueError, match="Unknown preset"):
        pipeline.resolve_pipeline_steps("bogus")
    with pytest.raises(ValueError, match="Unknown pipeline step"):
        pipeline.resolve_pipeline_steps("qc", custom_steps=["fastp", "nonexistent"])

    cfg = tmp_path / "pipeline.toml"
    cfg.write_text('preset = "amr"\nsra = "ERR8977356"\nabricate_db = "card"\nexport_rocrate = true\n', encoding="utf-8")
    loaded = pipeline.load_pipeline_config(cfg)
    assert loaded["preset"] == "amr" and loaded["abricate_db"] == "card"


def test_local_pipeline_parsers_and_mimag_boundaries(tmp_path: Path) -> None:
    fp = tmp_path / "fastp.json"
    fp.write_text(
        json.dumps(
            {
                "summary": {
                    "before_filtering": {"total_reads": 1000},
                    "after_filtering": {"total_reads": 950, "total_bases": 142500, "q30_rate": 0.9234, "gc_content": 0.5123},
                },
                "duplication": {"rate": 0.0812},
            }
        ),
        encoding="utf-8",
    )
    assert local_runner.parse_fastp_json(fp)["q30_rate_after"] == 92.34

    qt = tmp_path / "metaquast.tsv"
    qt.write_text("# contigs\t42\nTotal length\t150000\nN50\t8200\nGC (%)\t54.3\n", encoding="utf-8")
    qm = local_runner.parse_quast_tabular(qt)
    assert qm["# contigs"] == 42 and qm["N50"] == 8200 and qm["GC (%)"] == 54.3

    af = tmp_path / "amr.tsv"
    af.write_text(
        "Protein id\tContig id\tGene symbol\tClass\n"
        "p1\tctg1\tblaNDM-1\tBETA-LACTAM\n"
        "p2\tctg2\tmcr-1\tCOLISTIN\n",
        encoding="utf-8",
    )
    assert local_runner.parse_amrfinder_tsv(af) == {
        "hits": 2,
        "genes": ["blaNDM-1", "mcr-1"],
        "classes": ["BETA-LACTAM", "COLISTIN"],
        "contigs": ["ctg1", "ctg2"],
    }

    ab = tmp_path / "abricate.tsv"
    ab.write_text(
        "#FILE\tSEQUENCE\tGENE\tDATABASE\tRESISTANCE\n"
        "c.fa\tctg1\tblaCTX-M-15\tncbi\tBETA-LACTAM\n",
        encoding="utf-8",
    )
    assert local_runner.parse_abricate_tsv(ab)["genes"] == ["blaCTX-M-15"]

    ck = tmp_path / "checkm2.tsv"
    ck.write_text(
        "Name\tCompleteness\tContamination\n"
        "bin_hq\t90.0\t5.0\n"       # exact HQ boundary
        "bin_mq1\t89.99\t5.0\n"    # just below HQ -> MQ
        "bin_mq2\t50.0\t10.0\n"    # exact MQ boundary
        "bin_lq\t49.99\t10.0\n"    # just below MQ -> LQ
        "bin_bad\tnan\t0.0\n",     # ignored NaN
        encoding="utf-8",
    )
    assert local_runner.parse_checkm2_quality(ck) == {"total_bins": 4, "hq_mags": 1, "mq_mags": 2, "lq_bins": 1}


def test_galaxy_pipeline_tool_payloads_and_rocrate_api(tmp_path: Path) -> None:
    calls: list[tuple[str, dict]] = []

    class FakeResp:
        def __init__(self, status_code: int, json_val=None, body: bytes = b"") -> None:
            self.status_code = status_code
            self._json = json_val
            self._body = body

        def json(self):
            return self._json

        def iter_content(self, chunk_size: int = 1024):
            yield self._body

    class FakeGI:
        url = "https://usegalaxy.eu/api"

        class tools:
            @staticmethod
            def run_tool(_hid, tid, inputs):
                calls.append((tid, inputs))
                return {"jobs": [{"id": f"j_{len(calls)}"}]}

        @staticmethod
        def make_post_request(url, payload=None):
            return {"storage_request_id": "req_1"}

        @staticmethod
        def make_get_request(url, stream=False):
            if url.endswith("/ready"):
                return FakeResp(200, json_val=True)
            return FakeResp(200, body=b"PK\x03\x04fake")

    gi = FakeGI()
    galaxy_runner.submit_fastp_job(gi, history_id="h", fastp_tool_id="fastp", input_ref_id="pc1", is_paired_collection=True)
    galaxy_runner.submit_humann_job(
        gi,
        history_id="h",
        humann_tool_id="humann",
        reads_hda_id="r1",
        metaphlan_db_id="mpa_vJun23",
        nucleotide_db_id="chocophlan-full-3.9-29012026",
        protein_db_id="uniref-uniref90_diamond-3.9-28072025",
    )
    galaxy_runner.submit_megahit_job(gi, history_id="h", megahit_tool_id="megahit", input_ref_id="pc1", is_paired_collection=True)
    galaxy_runner.submit_quast_job(gi, history_id="h", quast_tool_id="quast", contigs_hda_id="ctg", metagenome=True)
    galaxy_runner.submit_amrfinderplus_job(gi, history_id="h", amrfinder_tool_id="amrfinder", contigs_hda_id="ctg", db_id="amrfinderplus_V4.2_2026-05-15.1")
    galaxy_runner.submit_abricate_job(gi, history_id="h", abricate_tool_id="abricate", contigs_hda_id="ctg", db="card")
    galaxy_runner.submit_plasmidfinder_job(gi, history_id="h", plasmidfinder_tool_id="pf", contigs_hda_id="ctg", db_id="pf_db")
    galaxy_runner.submit_bowtie2_job(gi, history_id="h", bowtie2_tool_id="bt2", contigs_hda_id="ctg", paired_hdca_id="pc1")
    galaxy_runner.submit_jgi_depths_job(gi, history_id="h", jgi_tool_id="jgi", sorted_bam_hda_id="bam1")
    galaxy_runner.submit_metabat2_job(gi, history_id="h", metabat2_tool_id="mb2", contigs_hda_id="ctg", depth_hda_id="dep1")
    galaxy_runner.submit_checkm2_job(gi, history_id="h", checkm2_tool_id="cm2", bin_hda_ids=["b1", "b2"], db_id="1.0.2")

    by_tool = dict(calls)
    assert by_tool["fastp"]["single_paired|paired_input"] == {"src": "hdca", "id": "pc1"}
    assert by_tool["humann"]["wf|translated_search|protein_db|protein_database"] == "uniref-uniref90_diamond-3.9-28072025"
    assert by_tool["humann"]["wf|nucleotide_search|nucleotide_db|nucleotide_database"] == "chocophlan-full-3.9-29012026"
    assert by_tool["quast"]["assembly|type"] == "metagenome"
    assert by_tool["amrfinder"]["input_option|amrfinder_db_select"] == "amrfinderplus_V4.2_2026-05-15.1"
    assert by_tool["abricate"]["adv|db"] == "card"
    assert by_tool["cm2"]["input"] == {"values": [{"src": "hda", "id": "b1"}, {"src": "hda", "id": "b2"}]}

    with pytest.raises(galaxy_runner.GalaxyRunError, match="at least one"):
        galaxy_runner.submit_checkm2_job(gi, history_id="h", checkm2_tool_id="cm2", bin_hda_ids=[])

    crate = galaxy_runner.export_history_rocrate(gi, history_id="h", target_zip=tmp_path / "gx_h.rocrate.zip")
    assert crate.exists() and crate.read_bytes().startswith(b"PK")


def test_full_pipeline_manifest_resume_and_rocrate_export(isolated_env: paths.GxPaths, tmp_path: Path) -> None:
    submitted: list[str] = []
    fail_once = {"triggered": False}

    class FakePipelineGI:
        url = "https://usegalaxy.eu/api"

        class histories:
            @staticmethod
            def create_dataset_collection(_hid, _desc):
                return {"id": "hdca_pair"}

        class tools:
            @staticmethod
            def run_tool(_hid, tid, _inputs):
                if tid == "t_megahit" and not fail_once["triggered"]:
                    fail_once["triggered"] = True
                    raise galaxy_runner.GalaxyRunError("simulated transient megahit failure")
                submitted.append(tid)
                return {"jobs": [{"id": f"job_{tid}_{len(submitted)}"}]}

        class jobs:
            @staticmethod
            def show_job(jid, full_details=False):
                return {
                    "state": "ok",
                    "outputs": {
                        "report_json": {"id": "d_fp_json"},
                        "report_html": {"id": "d_fp_html"},
                        "report_output": {"id": "d_k2_rep"},
                        "output": {"id": "d_out"},
                        "report": {"id": "d_brk"},
                        "output_file": {"id": "d_mpa"},
                        "report_tabular_meta": {"id": "d_quast_tsv"},
                        "report_html_meta": {"id": "d_quast_html"},
                        "amrfinderplus_report": {"id": "d_amr"},
                        "result_file": {"id": "d_pf"},
                        "outputDepth": {"id": "d_dep"},
                        "quality": {"id": "d_cm2"},
                    },
                    "output_collections": {
                        "output_paired_coll": {"id": "hdca_trimmed"},
                        "bins": {"id": "col_bins"},
                    },
                }

        class dataset_collections:
            @staticmethod
            def show_dataset_collection(_cid):
                return {"elements": [{"object": {"id": "bin_1"}}, {"object": {"id": "bin_2"}}]}

        class histories_unused:
            pass

        class datasets:
            @staticmethod
            def download_dataset(did, file_path, **_kw):
                samples = {
                    "d_fp_json": json.dumps({"summary": {"before_filtering": {"total_reads": 100}, "after_filtering": {"total_reads": 98, "total_bases": 14700, "q30_rate": 0.95, "gc_content": 0.5}}, "duplication": {"rate": 0.02}}),
                    "d_k2_rep": "10.00\t10\t10\tU\t0\tunclassified\n90.00\t90\t0\tR\t1\troot\n90.00\t90\t90\tS\t562\tEscherichia coli\n",
                    "d_mpa": "UNCLASSIFIED\t-1\t5.0\t\nk__Bacteria|s__Escherichia_coli\t562\t95.0\t\n",
                    "d_quast_tsv": "# contigs\t12\nN50\t4500\n",
                    "d_amr": "Protein id\tContig id\tGene symbol\tClass\np1\tctg1\tblaNDM-1\tBETA-LACTAM\n",
                    "d_brk": "name\ttaxonomy_id\tnew_est_reads\nEscherichia coli\t562\t90\n",
                    "d_cm2": "Name\tCompleteness\tContamination\nbin_1\t95.0\t1.0\n",
                }
                Path(file_path).write_text(samples.get(did, "ok\n"), encoding="utf-8")

    # Monkeypatch show_dataset onto histories
    FakePipelineGI.histories.show_dataset = staticmethod(lambda _h, did: {"id": did, "state": "ok", "file_size": 128})  # type: ignore[attr-defined]

    tools = {k: f"t_{k}" for k in set(pipeline.STEP_TOOL_MAP.values())}
    dbs = {"kraken2": "k2_pf", "bracken": "brk_pf", "metaphlan": "mpa_vjun23", "amrfinderplus": "amr_v4", "plasmidfinder": "pf_2023", "checkm2": "1.0.2"}
    steps = pipeline.resolve_pipeline_steps("full")
    out_dir = tmp_path / "run_out"
    noop_poll = lambda *_a, **_kw: {"state": "ok"}

    # First attempt fails on megahit after completing fastp, kraken2, bracken, metaphlan
    with pytest.raises(galaxy_runner.GalaxyRunError, match="simulated transient"):
        pipeline.execute_galaxy_pipeline(
            FakePipelineGI(),
            run_id="pipe1",
            server_url="https://usegalaxy.eu",
            history_id="h_pipe",
            sample_label="zymo",
            steps=steps,
            reads_ref_id="hda_r1",
            is_paired_collection=False,
            r2_hda_id="hda_r2",
            resolved_tools=tools,
            resolved_dbs=dbs,
            out_dir=out_dir,
            paths=isolated_env,
            poll_fn=noop_poll,
        )
    saved_run = state.get_run(isolated_env.state_db, "pipe1")
    assert saved_run is not None
    resume_state = json.loads(saved_run["dispatch_json"])["pipeline_state"]
    assert resume_state["completed_steps"] == ["fastp", "kraken2", "bracken", "metaphlan"]

    # Resume skips completed steps cleanly and finishes all 14 steps!
    submitted.clear()
    manifest = pipeline.execute_galaxy_pipeline(
        FakePipelineGI(),
        run_id="pipe1",
        server_url="https://usegalaxy.eu",
        history_id="h_pipe",
        sample_label="zymo",
        steps=steps,
        reads_ref_id="hda_r1",
        is_paired_collection=False,
        r2_hda_id="hda_r2",
        resolved_tools=tools,
        resolved_dbs=dbs,
        out_dir=out_dir,
        paths=isolated_env,
        resume_state=resume_state,
        poll_fn=noop_poll,
    )
    assert "t_fastp" not in submitted and "t_kraken2" in submitted  # contig_kraken2 runs!
    assert len(manifest["completed_steps"]) == 14
    assert manifest["summaries"]["checkm2"]["hq_mags"] == 1
    assert manifest["summaries"]["amrfinderplus"]["genes"] == ["blaNDM-1"]
    assert (out_dir / "manifest.json").exists() and (out_dir / "SHA256SUMS").exists()

    # Verify SHA256SUMS match actual bytes
    for line in (out_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected_sha, fname = line.split("  ", 1)
        actual_sha = hashlib.sha256((out_dir / fname).read_bytes()).hexdigest()
        assert actual_sha == expected_sha

    # Verify in-flight job checkpoint re-attaches without re-submitting `run_tool`
    submitted.clear()
    in_flight_state = {
        **resume_state,
        "completed_steps": ["fastp", "kraken2", "bracken", "metaphlan"],
        "in_flight": {"step": "megahit", "job_id": "existing_megahit_job_99"},
    }
    polled_ids: list[str] = []
    pipeline.execute_galaxy_pipeline(
        FakePipelineGI(),
        run_id="pipe_inflight",
        server_url="https://usegalaxy.eu",
        history_id="h_pipe",
        sample_label="zymo",
        steps=("fastp", "kraken2", "bracken", "metaphlan", "megahit"),
        reads_ref_id="hda_r1",
        is_paired_collection=False,
        r2_hda_id="hda_r2",
        resolved_tools=tools,
        resolved_dbs=dbs,
        out_dir=out_dir,
        paths=isolated_env,
        resume_state=in_flight_state,
        poll_fn=lambda *_a, **kw: (polled_ids.append(kw["job_id"]), {"state": "ok"})[1],
    )
    assert polled_ids == ["existing_megahit_job_99"]
    assert "t_megahit" not in submitted

    # Export RO-Crate 1.1 zip and verify structure
    crate_zip = tmp_path / "zymo.rocrate.zip"
    pipeline.build_rocrate_zip("pipe1", crate_zip, paths=isolated_env)
    with zipfile.ZipFile(crate_zip, "r") as zf:
        names = set(zf.namelist())
        assert {"ro-crate-metadata.json", "manifest.json", "step_logs.json", "SHA256SUMS"} <= names
        meta = json.loads(zf.read("ro-crate-metadata.json").decode("utf-8"))
        assert meta["@context"] == "https://w3id.org/ro/crate/1.1/context"
        assert any(g.get("@id") == "./" for g in meta["@graph"])


def test_cli_pipeline_subcommands_dry_run_and_multicall(
    monkeypatch: pytest.MonkeyPatch, isolated_env: paths.GxPaths, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with cache.connect_catalog(isolated_env.catalog_db) as conn:
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "kraken2", "k2_pf", "pluspf", "PlusPF", 116.1, 145.6, "[]", 9999999999),
        )
        conn.execute(
            "INSERT INTO databases VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("https://usegalaxy.eu", "metaphlan", "mpa_vjun23_id", "mpa-vjun23", "vJun23", 26.3, 25.0, "[]", 9999999999),
        )
    isolated_env.completion_index.write_text(
        json.dumps({"updated_at": 9999999999, "server_url": "https://usegalaxy.eu", "dbs": {}, "tools": [], "histories": []}),
        encoding="utf-8",
    )

    fa = tmp_path / "contigs.fa"
    fa.write_text(">contig_1\nACGTACGTACGT\n", encoding="ascii")

    runner = CliRunner()
    for args in (
        ["fastp", "--ena", "ERR2984773", "--dry-run"],
        ["humann", "--ena", "ERR2984773", "--dry-run"],
        ["megahit", "--ena", "ERR2984773", "--dry-run"],
        ["quast", "--contigs", str(fa), "--dry-run"],
        ["amr", "--contigs", str(fa), "--dry-run"],
        ["mag", "--ena", "ERR2984773", "--dry-run"],
        ["pipeline", "--preset", "full", "--ena", "ERR2984773", "--dry-run"],
    ):
        res = runner.invoke(cli.app, args)
        assert res.exit_code == 0, (args, res.output)
        assert "Plan" in res.output

    # Verify multicall `--help` banners for all new pipeline binaries
    import re as _re
    for binary in ("gx-fastp", "gx-humann", "gx-megahit", "gx-quast", "gx-amr", "gx-mag"):
        monkeypatch.setattr(sys, "argv", [f"/usr/local/bin/{binary}", "--help"])
        with pytest.raises(SystemExit) as exc:
            cli.main()
        assert exc.value.code == 0
        assert f"Usage: {binary} [OPTIONS]" in _re.sub(r"\x1b\[[0-9;]*m", "", capsys.readouterr().out)
