"""Opt-in live integration smoke test against usegalaxy.eu (run with GX_RUN_LIVE=1)."""

from __future__ import annotations

import gzip
import os
from pathlib import Path

import pytest
from typer.testing import CliRunner

from gx import auth, cache, cli, galaxy_runner, paths


def _write_mini_viral_reads(r1: Path, r2: Path) -> None:
    # 4 short paired synthetic reads so upload + viral DB classification runs fast and uses <1 MB quota
    recs_r1 = [
        ("READ1/1", "ATGGCTAGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG", "I" * 50),
        ("READ2/1", "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC", "I" * 50),
        ("READ3/1", "TTAGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG", "I" * 50),
        ("READ4/1", "CCGGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGAT", "I" * 50),
    ]
    recs_r2 = [
        ("READ1/2", "CGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGCTAGCCAT", "I" * 50),
        ("READ2/2", "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC", "I" * 50),
        ("READ3/2", "CGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGCTAA", "I" * 50),
        ("READ4/2", "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCCGG", "I" * 50),
    ]
    with gzip.open(r1, "wt", encoding="ascii") as fh:
        fh.write("".join(f"@{i}\n{s}\n+\n{q}\n" for i, s, q in recs_r1))
    with gzip.open(r2, "wt", encoding="ascii") as fh:
        fh.write("".join(f"@{i}\n{s}\n+\n{q}\n" for i, s, q in recs_r2))


@pytest.mark.live
@pytest.mark.skipif(os.getenv("GX_RUN_LIVE") != "1", reason="Set GX_RUN_LIVE=1 after `gx auth login` to run live Galaxy smoke test.")
def test_live_usegalaxy_eu_smoke(tmp_path: Path) -> None:
    p = paths.get_paths()
    st = auth.get_auth_status(paths=p)
    assert st.api_key, "Run `gx auth login` first."

    cache.sync_cache(server=st.server_url, with_histories=False, paths=p)
    r1 = tmp_path / "mini_R1.fq.gz"
    r2 = tmp_path / "mini_R2.fq.gz"
    _write_mini_viral_reads(r1, r2)
    out = tmp_path / "mini.kraken2.report"

    runner = CliRunner()
    res = runner.invoke(
        cli.app,
        ["kraken2", "--r1", str(r1), "--r2", str(r2), "--db", "viral", "-o", str(out), "--purge"],
    )
    assert res.exit_code == 0, res.output
    assert out.exists() and out.with_suffix(".summary.tsv").exists()

    # Clean up the smoke-test run history completely
    with auth.make_client(st.server_url, st.api_key) as gi:
        res_clean = runner.invoke(cli.app, ["clean", "--yes"])
        assert res_clean.exit_code == 0
        assert galaxy_runner.check_quota_before_run(gi)[1]
