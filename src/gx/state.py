"""SQLite persistence for runs, dataset deduplication cache, reminders, and provenance."""

from __future__ import annotations

import json
import sqlite3
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator

_SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    run_id TEXT PRIMARY KEY,
    command TEXT NOT NULL,
    server_url TEXT NOT NULL,
    history_id TEXT,
    job_id TEXT,
    status TEXT NOT NULL,
    dispatch_json TEXT,
    created_at INTEGER NOT NULL,
    updated_at INTEGER NOT NULL
);

CREATE TABLE IF NOT EXISTS dataset_cache (
    server_url TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    galaxy_dataset_id TEXT NOT NULL,
    history_id TEXT NOT NULL,
    filename TEXT NOT NULL,
    file_size INTEGER NOT NULL,
    created_at INTEGER NOT NULL,
    PRIMARY KEY (server_url, sha256)
);

CREATE TABLE IF NOT EXISTS reminders (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id TEXT NOT NULL,
    server_url TEXT NOT NULL,
    history_id TEXT,
    message TEXT NOT NULL,
    created_at INTEGER NOT NULL
);

CREATE TABLE IF NOT EXISTS step_logs (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id TEXT NOT NULL,
    step_name TEXT NOT NULL,
    location TEXT NOT NULL,
    tool_id TEXT,
    details_json TEXT,
    started_at INTEGER NOT NULL,
    ended_at INTEGER,
    FOREIGN KEY (run_id) REFERENCES runs(run_id) ON DELETE CASCADE
);
"""


@contextmanager
def connect_state(db_path: Path) -> Iterator[sqlite3.Connection]:
    """Open state.db with schema initialized and foreign keys enabled."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(_SCHEMA)
        yield conn
        conn.commit()
    finally:
        conn.close()


def init_state_db(db_path: Path) -> None:
    """Create state.db tables if they do not exist."""
    with connect_state(db_path):
        pass


def record_run(
    db_path: Path,
    run_id: str,
    command: str,
    server_url: str,
    status: str = "pending",
    history_id: str | None = None,
    job_id: str | None = None,
    dispatch: dict[str, Any] | None = None,
) -> None:
    """Insert or replace a run record."""
    now = int(time.time())
    payload = json.dumps(dispatch) if dispatch is not None else None
    with connect_state(db_path) as conn:
        conn.execute(
            """
            INSERT INTO runs (run_id, command, server_url, history_id, job_id, status, dispatch_json, created_at, updated_at)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
            ON CONFLICT(run_id) DO UPDATE SET
                history_id = COALESCE(excluded.history_id, runs.history_id),
                job_id = COALESCE(excluded.job_id, runs.job_id),
                status = excluded.status,
                dispatch_json = COALESCE(excluded.dispatch_json, runs.dispatch_json),
                updated_at = excluded.updated_at
            """,
            (run_id, command, server_url, history_id, job_id, status, payload, now, now),
        )


def get_run(db_path: Path, run_id: str) -> dict[str, Any] | None:
    """Fetch a single run by run_id."""
    if not db_path.exists():
        return None
    with connect_state(db_path) as conn:
        row = conn.execute("SELECT * FROM runs WHERE run_id = ?", (run_id,)).fetchone()
        return dict(row) if row else None


def list_runs(db_path: Path, limit: int = 20) -> list[dict[str, Any]]:
    """Return recent runs ordered newest-first."""
    if not db_path.exists():
        return []
    with connect_state(db_path) as conn:
        rows = conn.execute(
            "SELECT * FROM runs ORDER BY updated_at DESC, created_at DESC LIMIT ?",
            (limit,),
        ).fetchall()
        return [dict(r) for r in rows]


def upsert_dataset_cache(
    db_path: Path,
    server_url: str,
    sha256: str,
    galaxy_dataset_id: str,
    history_id: str,
    filename: str,
    file_size: int,
) -> None:
    """Record a SHA-256 -> Galaxy dataset ID mapping for upload deduplication."""
    now = int(time.time())
    with connect_state(db_path) as conn:
        conn.execute(
            """
            INSERT INTO dataset_cache (server_url, sha256, galaxy_dataset_id, history_id, filename, file_size, created_at)
            VALUES (?, ?, ?, ?, ?, ?, ?)
            ON CONFLICT(server_url, sha256) DO UPDATE SET
                galaxy_dataset_id = excluded.galaxy_dataset_id,
                history_id = excluded.history_id,
                filename = excluded.filename,
                file_size = excluded.file_size,
                created_at = excluded.created_at
            """,
            (server_url, sha256, galaxy_dataset_id, history_id, filename, file_size, now),
        )


def lookup_dataset_cache(db_path: Path, server_url: str, sha256: str) -> dict[str, Any] | None:
    """Look up a previously staged dataset by server and SHA-256 digest."""
    if not db_path.exists():
        return None
    with connect_state(db_path) as conn:
        row = conn.execute(
            "SELECT * FROM dataset_cache WHERE server_url = ? AND sha256 = ?",
            (server_url, sha256),
        ).fetchone()
        return dict(row) if row else None


def add_reminder(
    db_path: Path,
    run_id: str,
    server_url: str,
    message: str,
    history_id: str | None = None,
) -> None:
    """Store a 'Remind me later' cleanup reminder."""
    now = int(time.time())
    with connect_state(db_path) as conn:
        conn.execute(
            "INSERT INTO reminders (run_id, server_url, history_id, message, created_at) VALUES (?, ?, ?, ?, ?)",
            (run_id, server_url, history_id, message, now),
        )


def list_reminders(db_path: Path) -> list[dict[str, Any]]:
    """Return all pending cleanup reminders."""
    if not db_path.exists():
        return []
    with connect_state(db_path) as conn:
        rows = conn.execute("SELECT * FROM reminders ORDER BY created_at DESC").fetchall()
        return [dict(r) for r in rows]


def log_step(
    db_path: Path,
    run_id: str,
    step_name: str,
    location: str,
    tool_id: str | None = None,
    details: dict[str, Any] | None = None,
    started_at: int | None = None,
    ended_at: int | None = None,
) -> None:
    """Append a local or cloud step record for hybrid provenance."""
    now = int(time.time())
    with connect_state(db_path) as conn:
        conn.execute(
            """
            INSERT INTO step_logs (run_id, step_name, location, tool_id, details_json, started_at, ended_at)
            VALUES (?, ?, ?, ?, ?, ?, ?)
            """,
            (
                run_id,
                step_name,
                location,
                tool_id,
                json.dumps(details) if details is not None else None,
                started_at or now,
                ended_at,
            ),
        )
