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
    ToolSpec("humann", "humann", "/repos/iuc/humann/humann/", "wf|nucleotide_search|nucleotide_db|nucleotide_database", "humann_nucleotide_database"),
    ToolSpec("humann_protein", "humann", "/repos/iuc/humann/humann/", "wf|translated_search|protein_db|protein_database", "humann_protein_database"),
    ToolSpec("megahit", "megahit", "/repos/iuc/megahit/megahit/"),
    ToolSpec("metaspades", "metaspades", "/repos/nml/metaspades/metaspades/"),
    ToolSpec("quast", "quast", "/repos/iuc/quast/quast/"),
    ToolSpec("amrfinderplus", "amrfinderplus", "/repos/iuc/amrfinderplus/amrfinderplus/", "input_option|amrfinder_db_select", "amrfinderplus_versioned_database"),
    ToolSpec("abricate", "abricate", "/repos/iuc/abricate/abricate/"),
    ToolSpec("plasmidfinder", "plasmidfinder", "/repos/iuc/plasmidfinder/plasmidfinder/", "input|database_name", "plasmidfinder_database"),
    ToolSpec("bowtie2", "bowtie2", "/repos/devteam/bowtie2/bowtie2/"),
    ToolSpec("jgi_depths", "metabat2_jgi_summarize_bam_contig_depths", "/repos/iuc/metabat2_jgi_summarize_bam_contig_depths/metabat2_jgi_summarize_bam_contig_depths/"),
    ToolSpec("metabat2", "metabat2", "/repos/iuc/metabat2/metabat2/"),
    ToolSpec("maxbin2", "maxbin2", "/repos/mbernt/maxbin2/maxbin2/"),
    ToolSpec("semibin", "semibin", "/repos/iuc/semibin/semibin/"),
    ToolSpec("concoct", "concoct", "/repos/iuc/concoct/concoct/"),
    ToolSpec("checkm2", "checkm2", "/repos/iuc/checkm2/checkm2/", "database", "checkm2"),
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

# Curated MetaPhlAn 4 disk (GB) and min RAM (GB) from cmprod1.cibio.unitn.it HEAD
# and github.com/biobakery/MetaPhlAn wiki (verified 2026-12-26).
_METAPHLAN_CURATED_SIZES: tuple[tuple[str, float, float, str], ...] = (
    ("toy", 0.03, 1.0, "mpa-toy"),
    ("vjan26", 68.0, 30.0, "mpa-vjan26"),
    ("vjan25", 40.2, 30.0, "mpa-vjan25"),
    ("vjun23", 26.3, 25.0, "mpa-vjun23"),
    ("voct22_chocophlansgb_202403", 22.5, 20.0, "mpa-voct22"),
    ("voct22", 24.4, 20.0, "mpa-voct22"),
    ("vjan21", 23.6, 15.0, "mpa-vjan21"),
)

_CAPPED_RE = re.compile(r"capped at\s+(\d+(?:\.\d+)?)\s*GB", re.IGNORECASE)
_VERSION_RE = re.compile(r"Version:\s*(\d{4}-\d{2}-\d{2})", re.IGNORECASE)
_MPA_INSTALL_DATE_RE = re.compile(r"-(\d{2})(\d{2})(\d{4})$")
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


def parse_bracken_entries(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    """Normalize bracken_databases options with family/version/read_length hints."""
    entries: list[dict[str, Any]] = []
    for row in rows:
        label = row["label"]
        ver_m = _VERSION_RE.search(label) or re.search(r"(\d{4}-\d{2}-\d{2})", label)
        rl_m = _READ_LEN_RE.search(label)
        entries.append(
            {
                "id": row["value"],
                "label": label,
                "version": ver_m.group(1) if ver_m else None,
                "read_length": int(rl_m.group(1)) if rl_m else None,
            }
        )
    return entries


def enrich_database_entry(
    tool_name: str,
    db_id: str,
    label: str,
    bracken_entries: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Infer alias, disk footprint, RAM estimate, and matching Bracken DBs from label/ID."""
    combined = f"{db_id} {label}".lower()
    normalized = re.sub(r"([a-z])[\s_-]+0?(8|16)(?:gb)?(?![a-z0-9])", r"\1-\2", combined)
    disk_gb: float | None = None
    est_ram: float | None = None
    alias_base: str | None = None

    if tool_name == "metaphlan":
        for pattern, size_gb, ram_gb, slug in _METAPHLAN_CURATED_SIZES:
            if pattern in combined:
                disk_gb = size_gb
                est_ram = ram_gb
                alias_base = slug
                break
        if disk_gb is None:
            disk_gb = 26.3
            est_ram = 25.0
    elif tool_name in {"humann", "humann_protein"}:
        if "demo" in combined:
            disk_gb, est_ram, alias_base = 0.2, 2.0, "humann-demo" if tool_name == "humann" else "uniref-demo"
        elif "uniref50" in combined:
            is_ec = "ec" in combined
            disk_gb, est_ram = (0.9, 6.0) if is_ec else (12.0, 20.0)
            alias_base = "uniref50-ec" if is_ec else "uniref50"
        elif "uniref90" in combined:
            is_ec = "ec" in combined
            disk_gb, est_ram = (1.6, 8.0) if is_ec else (35.0, 32.0)
            alias_base = "uniref90-ec" if is_ec else "uniref90"
        else:
            disk_gb, est_ram, alias_base = 30.0, 32.0, "chocophlan-full"
    elif tool_name == "checkm2":
        disk_gb, est_ram, alias_base = 8.0, 12.0, "checkm2"
    elif tool_name == "amrfinderplus":
        disk_gb, est_ram, alias_base = 0.4, 4.0, "amrfinderplus"
    elif tool_name == "plasmidfinder":
        disk_gb, est_ram, alias_base = 0.2, 2.0, "plasmidfinder"
    else:
        for pattern, size_gb, slug in _CURATED_FAMILY_DISK_GB:
            if re.search(rf"(?<![a-z]){re.escape(pattern)}(?![a-z-]|0?8|16)", normalized):
                disk_gb = size_gb
                alias_base = slug
                break

        if tool_name == "kraken2":
            capped = _CAPPED_RE.search(label)
            if capped:
                cap_val = float(capped.group(1))
                disk_gb = min(disk_gb, cap_val) if disk_gb else cap_val

        est_ram = round(1.25 * disk_gb + 0.5, 1) if disk_gb is not None else None

    ver_m = (
        _VERSION_RE.search(label)
        or re.search(r"(\d{4}-\d{2}-\d{2})", db_id)
        or re.search(r"\((\d{4}(?:-\d{2})?)\)", label)
    )
    version = ver_m.group(1) if ver_m else None
    if tool_name == "metaphlan" and version is None:
        inst_m = _MPA_INSTALL_DATE_RE.search(db_id)
        if inst_m:
            dd, mm, yyyy = inst_m.groups()
            version = f"{yyyy}-{mm}-{dd}"

    matching_bracken: list[dict[str, Any]] = []
    if tool_name == "kraken2" and bracken_entries and alias_base:
        fam_re = re.compile(rf"(?<![a-z0-9-]){re.escape(alias_base)}(?![a-z0-9-])")
        for b in bracken_entries:
            bl = b["label"].lower()
            if fam_re.search(bl) and (not version or not b["version"] or version == b["version"]):
                matching_bracken.append(b)

    return {
        "db_id": db_id,
        "alias_base": alias_base,
        "version": version,
        "label": label,
        "est_disk_gb": disk_gb,
        "est_ram_gb": est_ram,
        "bracken_matches": matching_bracken,
    }


def _assign_unique_aliases(enriched: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Assign clean unique aliases, giving newest version the bare slug."""
    by_base: dict[str, list[dict[str, Any]]] = {}
    for item in enriched:
        base = item.get("alias_base")
        if base:
            by_base.setdefault(base, []).append(item)

    seen_aliases: set[str] = set()
    for base, items in by_base.items():
        items.sort(key=lambda x: (x.get("version") or "", x["db_id"]), reverse=True)
        for idx, item in enumerate(items):
            if idx == 0 and base not in seen_aliases:
                candidate = base
            else:
                suffix = item.get("version") or str(idx + 1)
                candidate = f"{base}@{suffix}"
                if candidate in seen_aliases:
                    candidate = f"{base}@{suffix}-{item['db_id'][:6]}"
            item["alias"] = candidate
            seen_aliases.add(candidate)
    for item in enriched:
        item.setdefault("alias", None)
    return enriched


def sync_cache(
    *,
    server: str | None = None,
    with_histories: bool = True,
    paths: GxPaths | None = None,
) -> dict[str, Any]:
    """Fetch tool IDs, CVMFS DB lists, and optional histories from Galaxy into cache."""
    import requests

    paths = paths or get_paths()
    paths.ensure_dirs()
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))

    def _http_get_with_retry(session: requests.Session, url: str, params: dict[str, str] | None = None) -> requests.Response:
        last_resp: requests.Response | None = None
        for attempt in range(4):
            try:
                resp = session.get(url, params=params, timeout=15)
                if resp.status_code not in {429, 502, 503, 504}:
                    return resp
                last_resp = resp
            except requests.RequestException:
                if attempt >= 3:
                    raise
            time.sleep(1.0 * (2**attempt))
        assert last_resp is not None
        return last_resp

    def fetch_tool(spec: ToolSpec) -> tuple[ToolSpec, str | None, list[dict[str, str]]]:
        with requests.Session() as session:
            session.headers["User-Agent"] = f"gx-cli/{__version__}"
            r = _http_get_with_retry(session, f"{server_url}/api/tools", params={"q": spec.query})
            r.raise_for_status()
            tool_id = resolve_latest_tool_id(extract_tool_ids(r.json()), spec.repo_prefix)
            options: list[dict[str, str]] = []
            if tool_id and spec.db_param:
                encoded = quote(tool_id, safe="")
                rd = _http_get_with_retry(session, f"{server_url}/api/tools/{encoded}", params={"io_details": "true"})
                if rd.status_code == 200:
                    options = _extract_param_options(rd.json().get("inputs", []), spec.db_param)
            if not options and spec.data_table:
                rt = _http_get_with_retry(session, f"{server_url}/api/tool_data/{spec.data_table}")
                if rt.status_code == 200:
                    for row in rt.json().get("fields", []):
                        if isinstance(row, list) and len(row) >= 2:
                            options.append({"value": str(row[0]), "label": str(row[1])})
            return spec, tool_id, options

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(fetch_tool, TARGET_TOOLS))

    raw_dbs_by_tool: dict[str, list[dict[str, str]]] = {}
    resolved_tools: dict[str, str] = {}
    for spec, tid, opts in results:
        if tid:
            resolved_tools[spec.name] = tid
        if opts:
            raw_dbs_by_tool[spec.name] = opts

    bracken_parsed = parse_bracken_entries(raw_dbs_by_tool.get("bracken", []))
    now = int(time.time())

    db_rows_by_tool: dict[str, list[dict[str, Any]]] = {}
    for tool_name, opts in raw_dbs_by_tool.items():
        enriched = [
            enrich_database_entry(
                tool_name,
                opt["value"],
                opt["label"],
                bracken_parsed if tool_name == "kraken2" else None,
            )
            for opt in opts
        ]
        db_rows_by_tool[tool_name] = _assign_unique_aliases(enriched)

    cached_histories: list[dict[str, Any]] = []
    if with_histories:
        api_key, _ = load_api_key(server_url, paths=paths)
        if api_key:
            with make_client(server_url, api_key) as gi:
                hist_list = retry_galaxy_call(lambda: gi.histories.get_histories(deleted=False))
                for h in hist_list[:50]:
                    cached_histories.append(
                        {
                            "history_id": str(h["id"]),
                            "name": str(h.get("name") or "Unnamed"),
                            "size_bytes": h.get("size"),
                        }
                    )

    with connect_catalog(paths.catalog_db) as conn:
        conn.execute("DELETE FROM tools WHERE server_url = ?", (server_url,))
        for name, tid in resolved_tools.items():
            ver = tid.rsplit("/", 1)[-1]
            conn.execute(
                "INSERT INTO tools (server_url, name, tool_id, version, updated_at) VALUES (?, ?, ?, ?, ?)",
                (server_url, name, tid, ver, now),
            )

        conn.execute("DELETE FROM databases WHERE server_url = ?", (server_url,))
        for tool_name, entries in db_rows_by_tool.items():
            for entry in entries:
                conn.execute(
                    """
                    INSERT INTO databases (server_url, tool_name, db_id, alias, label, est_disk_gb, est_ram_gb, bracken_json, updated_at)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        server_url,
                        tool_name,
                        entry["db_id"],
                        entry["alias"],
                        entry["label"],
                        entry["est_disk_gb"],
                        entry["est_ram_gb"],
                        json.dumps(entry["bracken_matches"]),
                        now,
                    ),
                )

        if with_histories and cached_histories:
            conn.execute("DELETE FROM histories WHERE server_url = ?", (server_url,))
            for h in cached_histories:
                conn.execute(
                    "INSERT OR REPLACE INTO histories (server_url, history_id, name, size_bytes, updated_at) VALUES (?, ?, ?, ?, ?)",
                    (server_url, h["history_id"], h["name"], h["size_bytes"], now),
                )

    completion_dbs: dict[str, list[dict[str, str]]] = {}
    for tool_name, entries in db_rows_by_tool.items():
        items: list[dict[str, str]] = []
        for entry in entries:
            ram_str = f"~{entry['est_ram_gb']:.0f} GB RAM" if entry["est_ram_gb"] else "RAM unknown"
            disk_str = f"~{entry['est_disk_gb']:.1f} GB" if entry["est_disk_gb"] else "size unknown"
            help_text = f"{disk_str} | {ram_str} | {entry['label'][:55]}"
            val = entry["alias"] or entry["db_id"]
            items.append({"value": val, "raw_id": entry["db_id"], "help": help_text})
        completion_dbs[tool_name] = items

    index_payload = {
        "updated_at": now,
        "server_url": server_url,
        "local_kraken2": bool(shutil.which("kraken2")),
        "local_metaphlan": bool(shutil.which("metaphlan")),
        "dbs": completion_dbs,
        "tools": [{"value": name, "help": tid} for name, tid in sorted(resolved_tools.items())],
        "histories": [{"value": h["history_id"], "help": h["name"]} for h in cached_histories],
    }
    tmp_idx = paths.cache_dir / f".completion_index.{os.getpid()}.json"
    tmp_idx.write_text(json.dumps(index_payload, indent=2), encoding="utf-8")
    os.replace(tmp_idx, paths.completion_index)

    return {
        "server_url": server_url,
        "tools_count": len(resolved_tools),
        "databases_count": sum(len(v) for v in db_rows_by_tool.values()),
        "kraken2_dbs_count": len(db_rows_by_tool.get("kraken2", [])),
        "histories_count": len(cached_histories),
    }


def list_cached_databases(
    tool_name: str = "kraken2",
    *,
    server: str | None = None,
    paths: GxPaths | None = None,
) -> list[dict[str, Any]]:
    """Query cached databases for a tool from catalog.sqlite."""
    paths = paths or get_paths()
    if not paths.catalog_db.exists():
        return []
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    with connect_catalog(paths.catalog_db) as conn:
        rows = conn.execute(
            """
            SELECT db_id, alias, label, est_disk_gb, est_ram_gb, bracken_json
            FROM databases
            WHERE server_url = ? AND tool_name = ?
            ORDER BY COALESCE(est_ram_gb, 9999), alias, db_id
            """,
            (server_url, tool_name),
        ).fetchall()
        out = []
        for r in rows:
            d = dict(r)
            d["bracken_matches"] = json.loads(d.pop("bracken_json") or "[]")
            out.append(d)
        return out


def resolve_db_identifier(
    db_arg: str,
    tool_name: str = "kraken2",
    *,
    server: str | None = None,
    paths: GxPaths | None = None,
) -> dict[str, Any] | None:
    """Resolve an alias (e.g. standard-8) or exact Galaxy DB ID from catalog.sqlite."""
    paths = paths or get_paths()
    if not paths.catalog_db.exists():
        return None
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    with connect_catalog(paths.catalog_db) as conn:
        row = conn.execute(
            """
            SELECT db_id, alias, label, est_disk_gb, est_ram_gb, bracken_json
            FROM databases
            WHERE server_url = ? AND tool_name = ? AND (LOWER(alias) = LOWER(?) OR db_id = ?)
            LIMIT 1
            """,
            (server_url, tool_name, db_arg, db_arg),
        ).fetchone()
        if not row:
            return None
        d = dict(row)
        d["bracken_matches"] = json.loads(d.pop("bracken_json") or "[]")
        return d


def get_tool_id(
    tool_name: str,
    *,
    server: str | None = None,
    paths: GxPaths | None = None,
) -> str | None:
    """Look up the cached Galaxy tool ID for tool_name on server."""
    paths = paths or get_paths()
    if not paths.catalog_db.exists():
        return None
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    with connect_catalog(paths.catalog_db) as conn:
        row = conn.execute(
            "SELECT tool_id FROM tools WHERE server_url = ? AND name = ? LIMIT 1",
            (server_url, tool_name),
        ).fetchone()
        return str(row["tool_id"]) if row else None


def list_cached_tools(
    *,
    server: str | None = None,
    paths: GxPaths | None = None,
) -> list[dict[str, str]]:
    """Return cached resolved tools from catalog.sqlite."""
    paths = paths or get_paths()
    if not paths.catalog_db.exists():
        return []
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    with connect_catalog(paths.catalog_db) as conn:
        rows = conn.execute(
            "SELECT name, tool_id, version FROM tools WHERE server_url = ? ORDER BY name",
            (server_url,),
        ).fetchall()
        return [dict(r) for r in rows]


DEFAULT_CACHE_TTL_SECONDS = 7 * 86400


def is_cache_stale(
    *,
    server: str | None = None,
    ttl_seconds: int = DEFAULT_CACHE_TTL_SECONDS,
    paths: GxPaths | None = None,
) -> bool:
    """Return True when local catalog cache is missing, for another server, or older than ttl_seconds."""
    paths = paths or get_paths()
    if not paths.catalog_db.exists() or not paths.completion_index.exists():
        return True
    config = load_config(paths)
    server_url = normalize_server_url(server or str(config.get("active_server", DEFAULT_SERVER_URL)))
    try:
        idx = json.loads(paths.completion_index.read_text(encoding="utf-8"))
        if idx.get("server_url") != server_url:
            return True
        updated_at = int(idx.get("updated_at") or 0)
        if (time.time() - updated_at) > ttl_seconds:
            return True
    except (OSError, ValueError, TypeError):
        return True
    return len(list_cached_databases("kraken2", server=server_url, paths=paths)) == 0


def ensure_cache_fresh(
    *,
    server: str | None = None,
    ttl_seconds: int = DEFAULT_CACHE_TTL_SECONDS,
    paths: GxPaths | None = None,
) -> bool:
    """Auto-sync Galaxy metadata when missing or expired; returns True if a sync ran."""
    paths = paths or get_paths()
    if not is_cache_stale(server=server, ttl_seconds=ttl_seconds, paths=paths):
        return False
    sync_cache(server=server, with_histories=False, paths=paths)
    return True

