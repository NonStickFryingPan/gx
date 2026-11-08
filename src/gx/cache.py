"""Galaxy tool resolution, CVMFS database metadata enrichment, and <50 ms completion cache."""

from __future__ import annotations

import json
import os
import re
import shutil
import sqlite3
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterator
from urllib.parse import quote

from gx import __version__
from gx.auth import DEFAULT_SERVER_URL, load_api_key, load_config, make_client, normalize_server_url, retry_galaxy_call
from gx.paths import GxPaths, get_paths

_CATALOG_SCHEMA = """
CREATE TABLE IF NOT EXISTS tools (
    server_url TEXT NOT NULL,
    name TEXT NOT NULL,
    tool_id TEXT NOT NULL,
    version TEXT NOT NULL,
    updated_at INTEGER NOT NULL,
    PRIMARY KEY (server_url, name)
);

CREATE TABLE IF NOT EXISTS databases (
    server_url TEXT NOT NULL,
    tool_name TEXT NOT NULL,
    db_id TEXT NOT NULL,
    alias TEXT,
    label TEXT NOT NULL,
    est_disk_gb REAL,
    est_ram_gb REAL,
    bracken_json TEXT,
    updated_at INTEGER NOT NULL,
    PRIMARY KEY (server_url, tool_name, db_id)
);

CREATE TABLE IF NOT EXISTS histories (
    server_url TEXT NOT NULL,
    history_id TEXT PRIMARY KEY,
    name TEXT NOT NULL,
    size_bytes INTEGER,
    updated_at INTEGER NOT NULL
);
"""


@dataclass(frozen=True)
class ToolSpec:
    """Target Galaxy tool discovery configuration."""

    name: str
    query: str
    repo_prefix: str
    db_param: str | None = None
    data_table: str | None = None


TARGET_TOOLS: tuple[ToolSpec, ...] = (
    ToolSpec("kraken2", "kraken2", "/repos/iuc/kraken2/kraken2/", "kraken2_database", "kraken2_databases"),
    ToolSpec("bracken", "bracken", "/repos/iuc/bracken/est_abundance/", "kmer_distr", "bracken_databases"),
    ToolSpec("fasterq_dump", "fasterq_dump", "/repos/iuc/sra_tools/fasterq_dump/"),
    ToolSpec("fastp", "fastp", "/repos/iuc/fastp/fastp/"),
    ToolSpec("metaphlan", "metaphlan", "/repos/iuc/metaphlan/metaphlan/", "inputs|db|cached_db", "metaphlan_database_versioned"),
    ToolSpec("humann", "humann", "/repos/iuc/humann/humann/", "nucleotide_database", "humann_nucleotide_database"),
    ToolSpec("megahit", "megahit", "/repos/iuc/megahit/megahit/"),
    ToolSpec("metaspades", "metaspades", "/repos/nml/metaspades/metaspades/"),
    ToolSpec("metabat2", "metabat2", "/repos/iuc/metabat2/metabat2/"),
    ToolSpec("maxbin2", "maxbin2", "/repos/mbernt/maxbin2/maxbin2/"),
    ToolSpec("semibin", "semibin", "/repos/iuc/semibin/semibin/"),
    ToolSpec("concoct", "concoct", "/repos/iuc/concoct/concoct/"),
    ToolSpec("checkm2", "checkm2", "/repos/iuc/checkm2/checkm2/", None, "checkm2"),
)

# Curated disk footprint baselines (GB) synced to Ben Langmead aws-indexes/k2 (2026-10)
# when Galaxy data tables omit size columns.
_CURATED_FAMILY_DISK_GB: tuple[tuple[str, float, str], ...] = (
    ("core_nt", 316.2, "core_nt"),
    ("pluspfp-16", 15.5, "pluspfp-16"),
    ("pluspfp-8", 7.5, "pluspfp-8"),
    ("pluspfp", 270.0, "pluspfp"),
    ("pluspf-16", 15.5, "pluspf-16"),
    ("pluspf-8", 7.5, "pluspf-8"),
    ("pluspf", 116.1, "pluspf"),
    ("standard-16", 15.5, "standard-16"),
    ("standard-8", 7.5, "standard-8"),
    ("standard-full", 109.4, "standard-full"),
    ("standard", 109.4, "standard"),
    ("minusb", 8.0, "minusb"),
    ("gtdb", 644.0, "gtdb"),
    ("silva", 0.2, "silva"),
    ("greengenes", 0.2, "greengenes"),
    ("rdp", 0.2, "rdp"),
    ("viral", 0.6, "viral"),
    ("fungi", 1.5, "fungi"),
    ("plasmid", 0.5, "plasmid"),
    ("mycobacterium", 2.0, "mycobacterium"),
    ("kalamari", 3.0, "kalamari"),
    ("minikraken2", 8.0, "minikraken2"),
)

_CAPPED_RE = re.compile(r"capped at\s+(\d+(?:\.\d+)?)\s*GB", re.IGNORECASE)
_VERSION_RE = re.compile(r"Version:\s*(\d{4}-\d{2}-\d{2})", re.IGNORECASE)
_READ_LEN_RE = re.compile(r"(?:Read(?:\s+length)?|read_length)[:_\s]+(\d+)", re.IGNORECASE)


@contextmanager
def connect_catalog(db_path: Path) -> Iterator[sqlite3.Connection]:
    """Open catalog.sqlite with schema ensured."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        conn.executescript(_CATALOG_SCHEMA)
        yield conn
        conn.commit()
    finally:
        conn.close()


_GALAXY_REV_RE = re.compile(r"^galaxy(\d+)(.*)$", re.IGNORECASE)
_PRERELEASE_RE = re.compile(r"^([0-9]+(?:\.[0-9]+)*)(?:[-_.]?(a|alpha|b|beta|rc|dev)(.*))?$", re.IGNORECASE)


def _natural_tokens(s: str) -> tuple[tuple[int, int | str], ...]:
    return tuple((1, int(p)) if p.isdigit() else (0, p.lower()) for p in re.findall(r"\d+|[A-Za-z]+", s))


def _version_sort_key(tool_id: str) -> tuple[Any, ...]:
    s = tool_id.rsplit("/", 1)[-1]
    upstream_str, local_str = s.split("+", 1) if "+" in s else (s, "")
    m_pre = _PRERELEASE_RE.match(upstream_str)
    if m_pre:
        nums = [int(p) for p in m_pre.group(1).split(".")]
        while len(nums) > 1 and nums[-1] == 0:
            nums.pop()
        tag = (0, _natural_tokens(m_pre.group(2) + (m_pre.group(3) or ""))) if m_pre.group(2) else (1, ())
        upstream_key = (tuple((1, x) for x in nums), tag)
    else:
        upstream_key = (_natural_tokens(upstream_str), (1, ()))

    if not local_str:
        return (upstream_key, -1, ())
    m_gal = _GALAXY_REV_RE.match(local_str)
    if m_gal:
        return (upstream_key, int(m_gal.group(1)), _natural_tokens(m_gal.group(2)))
    return (upstream_key, 0, _natural_tokens(local_str))


def extract_tool_ids(payload: Any) -> list[str]:
    """Extract tool IDs from either /api/tools?q= (list[str]) or section dict payloads."""
    if isinstance(payload, list):
        ids: list[str] = []
        for item in payload:
            if isinstance(item, str):
                ids.append(item)
            elif isinstance(item, dict):
                if isinstance(item.get("id"), str) and "elems" not in item:
                    ids.append(item["id"])
                for elem in item.get("elems", []):
                    if isinstance(elem, dict) and isinstance(elem.get("id"), str):
                        ids.append(elem["id"])
        return ids
    return []


def resolve_latest_tool_id(candidate_ids: list[str], repo_prefix: str) -> str | None:
    """Pick the highest-versioned tool ID matching repo_prefix."""
    matches = [tid for tid in candidate_ids if repo_prefix in tid]
    if not matches:
        return None
    return max(matches, key=_version_sort_key)


def _extract_param_options(inputs: list[dict[str, Any]], target_param: str) -> list[dict[str, str]]:
    """Recursively locate options from a Galaxy tool io_details parameter tree."""
    leaf_name = target_param.split("|")[-1]
    for param in inputs:
        if not isinstance(param, dict):
            continue
        name = param.get("name")
        if name in {target_param, leaf_name} and isinstance(param.get("options"), list):
            out: list[dict[str, str]] = []
            for opt in param["options"]:
                if isinstance(opt, (list, tuple)) and len(opt) >= 2:
                    out.append({"label": str(opt[0]), "value": str(opt[1])})
            return out
        for subkey in ("inputs",):
            if isinstance(param.get(subkey), list):
                found = _extract_param_options(param[subkey], target_param)
                if found:
                    return found
        for case in param.get("cases", []):
            if isinstance(case, dict) and isinstance(case.get("inputs"), list):
                found = _extract_param_options(case["inputs"], target_param)
                if found:
                    return found
    return []


