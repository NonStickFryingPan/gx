"""Unit tests for Milestone 1-2 (paths, state, auth, cache, and CLI completion)."""

from __future__ import annotations

import json
import os
import stat
from pathlib import Path
from types import SimpleNamespace

import keyring
import pytest
from bioblend import ConnectionError as BioBlendConnectionError
from keyring.errors import NoKeyringError
from typer.testing import CliRunner

from gx import auth, cache, cli, paths, state


@pytest.fixture()
def isolated_paths(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> paths.GxPaths:
    monkeypatch.setenv("GX_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("GX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("GX_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.delenv("GX_API_KEY", raising=False)
    p = paths.get_paths()
    p.ensure_dirs()
    return p


def test_paths_never_use_tmp(monkeypatch: pytest.MonkeyPatch, isolated_paths: paths.GxPaths) -> None:
    assert isolated_paths.staging_dir.exists()
    assert isolated_paths.tus_dir.exists()
    for var in ("GX_CONFIG_DIR", "GX_CACHE_DIR", "GX_DATA_DIR"):
        monkeypatch.delenv(var, raising=False)
    default_paths = paths.get_paths()
    assert not str(default_paths.staging_dir).startswith("/tmp")
    assert not str(default_paths.tus_dir).startswith("/tmp")


def test_state_crud_and_reminders(isolated_paths: paths.GxPaths) -> None:
    db = isolated_paths.state_db
    state.record_run(db, "run_1", "gx kraken2", "https://usegalaxy.eu", status="queued", history_id="h1")
    state.record_run(db, "run_1", "gx kraken2", "https://usegalaxy.eu", status="ok", job_id="j1")
    run = state.get_run(db, "run_1")
    assert run is not None
    assert run["status"] == "ok"
    assert run["history_id"] == "h1"
    assert run["job_id"] == "j1"
    assert len(state.list_runs(db)) == 1

    state.upsert_dataset_cache(db, "https://usegalaxy.eu", "deadbeef", "d1", "h_in", "r1.fq.gz", 1024)
    hit = state.lookup_dataset_cache(db, "https://usegalaxy.eu", "deadbeef")
    assert hit is not None and hit["galaxy_dataset_id"] == "d1"

    state.add_reminder(db, "run_1", "https://usegalaxy.eu", "Purge 4.2 GB scratch", history_id="h1")
    reminders = state.list_reminders(db)
    assert len(reminders) == 1 and "4.2 GB" in reminders[0]["message"]

    state.log_step(db, "run_1", "preflight", "local", details={"read_len": 150})


def test_server_normalization_and_config_roundtrip(isolated_paths: paths.GxPaths) -> None:
    assert auth.normalize_server_url("eu") == "https://usegalaxy.eu"
    assert auth.normalize_server_url("usegalaxy.org/") == "https://usegalaxy.org"
    with pytest.raises(auth.AuthError):
        auth.normalize_server_url("ftp://bad.example.com")

    cfg = {
        "active_server": "https://usegalaxy.eu",
        "purge_policy": "ask",
        "servers": {"https://usegalaxy.eu": {"email": "u@example.org", "username": "u"}},
    }
    auth.save_config(cfg, isolated_paths)
    loaded = auth.load_config(isolated_paths)
    assert loaded["active_server"] == "https://usegalaxy.eu"
    assert loaded["servers"]["https://usegalaxy.eu"]["email"] == "u@example.org"


def test_auth_keyring_fallback_and_permissions(monkeypatch: pytest.MonkeyPatch, isolated_paths: paths.GxPaths) -> None:
    def fail_keyring(*_args, **_kwargs):
        raise NoKeyringError("no dbus")

    monkeypatch.setattr(keyring, "set_password", fail_keyring)
    monkeypatch.setattr(keyring, "get_password", fail_keyring)
    monkeypatch.setattr(keyring, "delete_password", fail_keyring)

    backend = auth.save_api_key("https://usegalaxy.eu", "secret-key-123", paths=isolated_paths)
    assert backend == "file (0600)"
    assert isolated_paths.credentials_file.exists()
    if os.name == "posix":
        assert stat.S_IMODE(isolated_paths.credentials_file.stat().st_mode) == 0o600

    key, src = auth.load_api_key("https://usegalaxy.eu", paths=isolated_paths)
    assert key == "secret-key-123"
    assert src == "file (0600)"

    # Env override wins over file
    monkeypatch.setenv("GX_API_KEY", "env-key-999")
    key, src = auth.load_api_key("https://usegalaxy.eu", paths=isolated_paths)
    assert key == "env-key-999" and src == "env"
    monkeypatch.delenv("GX_API_KEY")

    # Unsafe file permissions must raise AuthError
    if os.name == "posix":
        os.chmod(isolated_paths.credentials_file, 0o644)
        with pytest.raises(auth.AuthError, match="Unsafe permissions"):
            auth.load_api_key("https://usegalaxy.eu", paths=isolated_paths)
        os.chmod(isolated_paths.credentials_file, 0o600)

    assert auth.delete_api_key("https://usegalaxy.eu", paths=isolated_paths) is True
    assert auth.load_api_key("https://usegalaxy.eu", paths=isolated_paths) == (None, "missing")


def test_retry_galaxy_call_and_baseauth(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(auth.time, "sleep", lambda _s: None)
    attempts = {"n": 0}

    def flaky():
        attempts["n"] += 1
        if attempts["n"] < 3:
            raise BioBlendConnectionError("bad gateway", status_code=502)
        return {"ok": True}

    assert auth.retry_galaxy_call(flaky) == {"ok": True}
    assert attempts["n"] == 3

    def unauthorized():
        raise BioBlendConnectionError("denied", status_code=401)

    with pytest.raises(BioBlendConnectionError):
        auth.retry_galaxy_call(unauthorized)


def test_cache_tool_resolution_and_bracken_boundary() -> None:
    ids = [
        "toolshed.g2.bx.psu.edu/repos/iuc/metaphlan/metaphlan/4.2.6+galaxy1",
        "toolshed.g2.bx.psu.edu/repos/iuc/metaphlan/metaphlan/4.3+galaxy0",
    ]
    assert cache.resolve_latest_tool_id(ids, "/repos/iuc/metaphlan/metaphlan/") == ids[1]

    bracken = cache.parse_bracken_entries(
        [
            {"value": "uuid-pf8", "label": "PlusPF-8 (Version: 2024-01-12, K-mer: 35, Read: 100)"},
            {"value": "uuid-std", "label": "Prebuilt Refseq indexes: Standard-Full (version: 2024-09-04) - Read length: 100"},
        ]
    )
    # Must match exact family, NOT substring (pluspf must not match pluspf-8)
    pluspf_full = cache.enrich_database_entry(
        "kraken2",
        "2024-07-15T185612Z_standard_prebuilt_pluspf_2024-01-12",
        "Prebuilt Refseq indexes:  PlusPF (Standard plus protozoa and fungi) (Version:  2024-01-12)",
        bracken,
    )
    assert pluspf_full["alias_base"] == "pluspf"
    assert pluspf_full["bracken_matches"] == []

    pluspf_8 = cache.enrich_database_entry(
        "kraken2",
        "2024-07-15T083656Z_standard_prebuilt_pluspf_08gb_2024-01-12",
        "Prebuilt Refseq indexes:  PlusPF-8 (PlusPF with DB capped at 8 GB) (Version:  2024-01-12)",
        bracken,
    )
    assert pluspf_8["alias_base"] == "pluspf-8"
    assert pluspf_8["est_disk_gb"] == 7.5
    assert len(pluspf_8["bracken_matches"]) == 1 and pluspf_8["bracken_matches"][0]["id"] == "uuid-pf8"


def test_cli_auth_and_completion(monkeypatch: pytest.MonkeyPatch, isolated_paths: paths.GxPaths) -> None:
    runner = CliRunner()

    # Non-TTY auth login without --api-key fails fast
    res_fail = runner.invoke(cli.app, ["auth", "login"])
    assert res_fail.exit_code == 2

    # Mock Galaxy verification and cache sync for CLI flow
    monkeypatch.setattr(
        auth,
        "verify_credentials",
        lambda url, key: {"id": "u1", "email": "biostudent@example.edu", "nice_total_disk_usage": "1.2 GB", "quota_percent": 1},
    )
    monkeypatch.setattr(keyring, "set_password", lambda *_a: None)
    monkeypatch.setattr(keyring, "get_password", lambda *_a: "k-valid")
    monkeypatch.setattr(keyring, "delete_password", lambda *_a: None)

    res_login = runner.invoke(cli.app, ["auth", "login", "--api-key", "k-valid", "--no-sync"])
    assert res_login.exit_code == 0, res_login.output
    assert "biostudent@example.edu" in res_login.output

    res_status = runner.invoke(cli.app, ["auth", "status"])
    assert res_status.exit_code == 0
    assert "1.2 GB" in res_status.output

    # Verify completion callback reads completion_index.json cleanly
    isolated_paths.completion_index.write_text(
        json.dumps(
            {
                "dbs": {"kraken2": [{"value": "standard-8", "raw_id": "2023_std_8", "help": "~7.5 GB | ~10 GB RAM"}]},
                "tools": [{"value": "kraken2", "help": "toolshed.../kraken2/2.17.2+galaxy0"}],
            }
        ),
        encoding="utf-8",
    )
    ctx = SimpleNamespace(params={"tool": "kraken2"}, command=SimpleNamespace(name="kraken2"))
    db_hits = cli._complete_cached_dbs(ctx, "std")  # type: ignore[arg-type]
    assert db_hits == [("standard-8", "~7.5 GB | ~10 GB RAM")]
    tool_hits = cli._complete_tools(ctx, "kra")  # type: ignore[arg-type]
    assert tool_hits == [("kraken2", "toolshed.../kraken2/2.17.2+galaxy0")]
