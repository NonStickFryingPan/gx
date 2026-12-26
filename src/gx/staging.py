"""Tier 1 pre-flight FASTQ sampling, XDG gzip staging, 4 MiB SHA-256, Tus upload, and ENA/SRA fetch."""

from __future__ import annotations

import bz2
import gzip
import hashlib
import os
import re
import shutil
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gx import state
from gx.auth import retry_galaxy_call
from gx.paths import GxPaths, get_paths


class StagingError(RuntimeError):
    """Raised when input validation, disk checks, or staging fail."""


@dataclass(frozen=True)
class FastqPreflight:
    """Result of streaming first-N-reads pre-flight inspection."""

    path: Path
    compressed: bool
    read_count_sampled: int
    modal_read_len: int
    phred_scale: str
    first_read_id: str
    size_bytes: int
    seq_format: str = "fastq"
    compression: str = "none"


def detect_seq_compression(path: Path) -> str:
    """Detect gzip, bzip2, or uncompressed input via leading magic bytes."""
    with path.open("rb") as fh:
        magic = fh.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return "gzip"
    if magic.startswith(b"BZh"):
        return "bzip2"
    return "none"


def _open_seq_text(path: Path, compression: str):
    if compression == "gzip":
        return gzip.open(path, "rt", encoding="ascii", errors="strict")
    if compression == "bzip2":
        return bz2.open(path, "rt", encoding="ascii", errors="strict")
    return open(path, "rt", encoding="ascii", errors="strict")


def _normalize_read_id(header: str) -> str:
    parts = header[1:].strip().split()
    if not parts:
        raise StagingError("Empty FASTQ read identifier.")
    tok = parts[0]
    for suffix in ("/1", "/2"):
        if tok.endswith(suffix):
            return tok[: -len(suffix)]
    return tok


def preflight_fastq(path: Path, *, max_reads: int = 500) -> FastqPreflight:
    """Stream up to max_reads from FASTQ/FASTA (plain, .gz, or .bz2) via magic-byte detection."""
    if not path.is_file():
        raise StagingError(f"FASTQ/FASTA file not found: {path}")
    size = path.stat().st_size
    if size == 0:
        raise StagingError(f"FASTQ/FASTA file is empty: {path}")

    try:
        compression = detect_seq_compression(path)
    except OSError as exc:
        raise StagingError(f"Unreadable input file {path.name}: {exc}") from exc

    lower_name = path.name.lower()
    if lower_name.endswith(".gz") and compression != "gzip":
        raise StagingError(f"Corrupt or non-gzip file with .gz extension: {path.name}")
    if lower_name.endswith(".bz2") and compression != "bzip2":
        raise StagingError(f"Corrupt or non-bzip2 file with .bz2 extension: {path.name}")

    lengths: list[int] = []
    max_qual = 0
    first_id = ""
    seq_format = "fastq"

    try:
        with _open_seq_text(path, compression) as fh:
            first_line = fh.readline()
            while first_line and not first_line.strip():
                first_line = fh.readline()
            if not first_line:
                raise StagingError(f"No sequence records found in {path.name}")

            if first_line.startswith(">"):
                seq_format = "fasta"
                cur_header = first_line.rstrip("\r\n")
                cur_len = 0
                for raw in fh:
                    line = raw.rstrip("\r\n")
                    if not line:
                        continue
                    if line.startswith(">"):
                        if cur_len == 0:
                            raise StagingError(f"Empty FASTA sequence at record #{len(lengths) + 1} in {path.name}")
                        if not first_id:
                            first_id = _normalize_read_id(cur_header)
                        lengths.append(cur_len)
                        if len(lengths) >= max_reads:
                            cur_header = ""
                            cur_len = 0
                            break
                        cur_header = line
                        cur_len = 0
                    else:
                        if any(ch.isspace() for ch in line):
                            raise StagingError(f"Invalid whitespace inside FASTA sequence #{len(lengths) + 1} in {path.name}")
                        cur_len += len(line)
                if cur_header:
                    if cur_len == 0:
                        raise StagingError(f"Empty FASTA sequence at record #{len(lengths) + 1} in {path.name}")
                    if not first_id:
                        first_id = _normalize_read_id(cur_header)
                    lengths.append(cur_len)
            elif first_line.startswith("@"):
                seq_format = "fastq"
                for idx in range(max_reads):
                    h = first_line if idx == 0 else fh.readline()
                    if not h:
                        break
                    seq = fh.readline()
                    plus = fh.readline()
                    qual = fh.readline()
                    if not (seq and plus and qual):
                        raise StagingError(f"Truncated FASTQ record at read #{idx + 1} in {path.name}")
                    h = h.rstrip("\r\n")
                    seq = seq.rstrip("\r\n")
                    plus = plus.rstrip("\r\n")
                    qual = qual.rstrip("\r\n")
                    if not h.startswith("@") or not plus.startswith("+"):
                        raise StagingError(f"Invalid FASTQ format at read #{idx + 1} in {path.name}")
                    if not seq or any(ch.isspace() for ch in seq):
                        raise StagingError(f"Invalid whitespace or empty sequence at read #{idx + 1} in {path.name}")
                    if len(seq) != len(qual):
                        raise StagingError(f"Sequence/quality length mismatch at read #{idx + 1} in {path.name}")
                    for ch in qual:
                        code = ord(ch)
                        if code < 33 or code > 126:
                            raise StagingError(f"Invalid quality ASCII {code} at read #{idx + 1} in {path.name}")
                        if code > max_qual:
                            max_qual = code
                    if idx == 0:
                        first_id = _normalize_read_id(h)
                    lengths.append(len(seq))
            else:
                raise StagingError(
                    f"Invalid sequence format in {path.name}: expected FASTQ ('@') or FASTA ('>')."
                )
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        raise StagingError(f"Corrupt or unreadable {seq_format.upper()} {path.name}: {exc}") from exc

    if not lengths:
        raise StagingError(f"No sequence records found in {path.name}")

    modal_len = max(set(lengths), key=lengths.count)
    phred = "N/A" if seq_format == "fasta" else ("Phred+64" if max_qual > 76 else "Phred+33")
    return FastqPreflight(
        path=path,
        compressed=compression != "none",
        read_count_sampled=len(lengths),
        modal_read_len=modal_len,
        phred_scale=phred,
        first_read_id=first_id,
        size_bytes=size,
        seq_format=seq_format,
        compression=compression,
    )


def validate_paired_fastqs(r1: Path, r2: Path | None) -> tuple[FastqPreflight, FastqPreflight | None]:
    """Validate single or paired FASTQ/FASTA files, checking format and R1/R2 read ID alignment."""
    pf1 = preflight_fastq(r1)
    if r2 is None:
        return pf1, None
    pf2 = preflight_fastq(r2)
    if r1.resolve() == r2.resolve():
        raise StagingError(f"R1 and R2 point to the same file: {r1}")
    if pf1.seq_format != pf2.seq_format:
        raise StagingError(
            f"Mixed input formats are not supported ({pf1.seq_format.upper()} vs {pf2.seq_format.upper()})."
        )
    if pf1.first_read_id != pf2.first_read_id:
        raise StagingError(
            f"Paired {pf1.seq_format.upper()} read IDs do not match ({pf1.first_read_id!r} vs {pf2.first_read_id!r})."
        )
    return pf1, pf2


def compute_sha256(path: Path) -> str:
    """Compute SHA-256 digest in 4 MiB chunks via stdlib hashlib.file_digest."""
    size_bytes = path.stat().st_size
    if size_bytes >= 32 * 1024 * 1024:
        from rich.console import Console

        with Console(stderr=True).status(f"Hashing {path.name} ({size_bytes / (1024**3):.2f} GB) for dedup..."):
            with path.open("rb") as fh:
                return hashlib.file_digest(fh, "sha256").hexdigest()
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def ensure_gzip_staged(
    path: Path,
    paths: GxPaths | None = None,
    *,
    seq_format: str = "fastq",
) -> tuple[Path, bool]:
    """Return (.gz path, created_in_staging) compressing plain or bzip2 reads deterministically onto XDG disk."""
    compression = detect_seq_compression(path)
    if compression == "gzip" and path.name.lower().endswith(".gz"):
        return path, False
    paths = paths or get_paths()
    paths.ensure_dirs()
    raw_size = path.stat().st_size
    factor = 1.15 if compression == "bzip2" else 0.45
    need_bytes = int(raw_size * factor) + 500 * 1024 * 1024
    free_bytes = shutil.disk_usage(paths.staging_dir).free
    if free_bytes < need_bytes:
        raise StagingError(
            f"Insufficient disk space in {paths.staging_dir} to stage {path.name} "
            f"(free: {free_bytes / (1024**3):.2f} GB, need >= {need_bytes / (1024**3):.2f} GB)."
        )

    from rich.console import Console

    ext = "fasta.gz" if seq_format == "fasta" else "fastq.gz"
    base_stem = path.name[:-4] if path.name.lower().endswith(".bz2") else path.stem
    staged = paths.staging_dir / f"{base_stem}_{os.getpid()}.{ext}"
    part = paths.staging_dir / f".{staged.name}.part"
    if compression == "gzip":
        shutil.copyfile(path, part)
        os.replace(part, staged)
        return staged, True

    opener = bz2.open if compression == "bzip2" else open
    label = f"Re-compressing {path.name} (bzip2 -> gzip)" if compression == "bzip2" else f"Compressing {path.name}"
    with Console(stderr=True).status(f"{label} onto staging disk..."):
        with opener(path, "rb") as src, gzip.GzipFile(part, "wb", compresslevel=3, mtime=0) as dst:
            shutil.copyfileobj(src, dst, length=4 * 1024 * 1024)
    os.replace(part, staged)
    return staged, True


def upload_local_fastq_with_dedup(
    gi: Any,
    *,
    server_url: str,
    inputs_history_id: str,
    local_path: Path,
    display_name: str,
    paths: GxPaths,
    file_type: str = "fastqsanger.gz",
) -> tuple[str, bool]:
    """Upload a local FASTQ.gz via two-step Tus (or reuse live SHA-256 match). Returns (hda_id, cached)."""
    from bioblend import ConnectionError as BioBlendConnectionError
    from tusclient.exceptions import TusCommunicationError
    import requests

    sha = compute_sha256(local_path)
    file_size = local_path.stat().st_size

    hit = state.lookup_dataset_cache(paths.state_db, server_url, sha)
    if hit:
        try:
            ds = retry_galaxy_call(lambda: gi.histories.show_dataset(hit["history_id"], hit["galaxy_dataset_id"]))
            if (
                not ds.get("deleted")
                and not ds.get("purged")
                and ds.get("state") == "ok"
                and int(ds.get("file_size") or -1) == file_size
            ):
                return str(hit["galaxy_dataset_id"]), True
        except BioBlendConnectionError:
            pass

    tus_store = str(paths.tus_dir / f"{sha[:16]}.tus")
    try:
        uploader = gi.get_tus_uploader(
            str(local_path),
            storage=tus_store,
            chunk_size=5_000_000,
        )
    except BioBlendConnectionError as exc:
        if getattr(exc, "status_code", None) in {404, 410}:
            Path(tus_store).unlink(missing_ok=True)
            uploader = gi.get_tus_uploader(
                str(local_path),
                storage=tus_store,
                chunk_size=5_000_000,
            )
        else:
            raise

    from rich.progress import BarColumn, DownloadColumn, Progress, TextColumn, TransferSpeedColumn

    upload_done = False
    try:
        with Progress(
            TextColumn("[bold blue]{task.description}"),
            BarColumn(),
            DownloadColumn(),
            TransferSpeedColumn(),
        ) as progress:
            delays = (5, 15, 30)
            task = progress.add_task(f"Uploading {display_name}", total=file_size, completed=uploader.offset)
            while uploader.offset < file_size:
                for attempt in range(1, len(delays) + 2):
                    try:
                        uploader.upload_chunk()
                        progress.update(task, description=f"Uploading {display_name}", completed=uploader.offset)
                        break
                    except (TusCommunicationError, requests.exceptions.RequestException) as exc:
                        if attempt > len(delays):
                            raise StagingError(f"Tus upload failed for {display_name}: {exc}") from exc
                        delay = delays[attempt - 1]
                        progress.update(task, description=f"Retrying {display_name} in {delay}s ({attempt}/{len(delays)})...")
                        time.sleep(delay)
                        try:
                            uploader.offset = uploader.get_offset()
                        except (TusCommunicationError, requests.exceptions.RequestException):
                            pass

        fetch_res = retry_galaxy_call(
            lambda: gi.tools.post_to_fetch(
                str(local_path),
                inputs_history_id,
                uploader.session_id,
                file_name=display_name,
                file_type=file_type,
                to_posix_lines=False,
                auto_decompress=False,
            )
        )
        hda_id = _extract_fetched_hda_id(fetch_res)
        wait_for_dataset_ok(gi, inputs_history_id, hda_id)
        upload_done = True
        state.upsert_dataset_cache(paths.state_db, server_url, sha, hda_id, inputs_history_id, display_name, file_size)
        return hda_id, False
    finally:
        url_storage = getattr(uploader, "url_storage", None)
        if url_storage is not None and hasattr(url_storage, "close"):
            url_storage.close()
        if upload_done:
            Path(tus_store).unlink(missing_ok=True)


def _extract_fetched_hda_id(fetch_res: dict[str, Any]) -> str:
    outputs = fetch_res.get("outputs") or []
    if not outputs:
        raise StagingError(f"Galaxy fetch returned no output datasets: {fetch_res}")
    return str(outputs[0]["id"])


def wait_for_dataset_ok(
    gi: Any,
    history_id: str,
    dataset_id: str,
    *,
    label: str = "Galaxy dataset",
    poll_s: float = 2.0,
) -> dict[str, Any]:
    """Poll Galaxy dataset until state == 'ok'."""
    from rich.console import Console

    started = time.monotonic()
    with Console(stderr=True).status(f"Staging {label} ({dataset_id})...") as status:
        while True:
            ds = retry_galaxy_call(lambda: gi.histories.show_dataset(history_id, dataset_id))
            st = str(ds.get("state") or "queued")
            elapsed = int(time.monotonic() - started)
            status.update(
                f"Staging {label} ([cyan]{dataset_id}[/cyan]) state: [bold]{st}[/bold] | "
                f"{elapsed // 60:02d}:{elapsed % 60:02d} (Ctrl+C to abort)"
            )
            if st == "ok":
                return ds
            if st in {"error", "failed_metadata", "discarded"}:
                raise StagingError(f"Galaxy dataset {dataset_id} failed in state {st!r}: {ds.get('misc_info', '')}")
            time.sleep(poll_s)
            poll_s = min(15.0, poll_s * 1.5)


def resolve_ena_fastq_urls(accession: str) -> dict[str, Any] | None:
    """Query ENA Portal API for direct FASTQ URLs, MD5s, and layout."""
    import requests

    try:
        r = requests.get(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            params={
                "accession": accession.strip(),
                "result": "read_run",
                "fields": "run_accession,fastq_ftp,fastq_md5,fastq_bytes,library_layout",
                "format": "json",
            },
            timeout=(10, 20),
        )
        if r.status_code != 200:
            return None
        rows = r.json()
    except (requests.RequestException, ValueError):
        return None

    if not isinstance(rows, list) or not rows:
        return None
    row = rows[0]
    raw_ftp = (row.get("fastq_ftp") or "").strip()
    if not raw_ftp:
        return None
    raw_urls = [u.strip() for u in raw_ftp.split(";")]
    raw_md5s = [m.strip() for m in (row.get("fastq_md5") or "").split(";")] if row.get("fastq_md5") else []
    raw_bytes = [b.strip() for b in (row.get("fastq_bytes") or "").split(";")] if row.get("fastq_bytes") else []
    entries: list[tuple[str, str, int]] = []
    for idx, u in enumerate(raw_urls):
        if not u:
            continue
        url = u if "://" in u else f"ftp://{u.lstrip('/')}"
        md5 = raw_md5s[idx] if idx < len(raw_md5s) else ""
        try:
            nbytes = int(raw_bytes[idx]) if idx < len(raw_bytes) and raw_bytes[idx] else 0
        except ValueError:
            nbytes = 0
        entries.append((url, md5, nbytes))
    if not entries:
        return None
    layout = (row.get("library_layout") or "").upper()

    mate_re = re.compile(r"_(?:R)?([12])(?:\.(?:fastq|fq)(?:\.gz|\.bz2)?)$", re.IGNORECASE)
    if len(entries) >= 2:
        mates: dict[str, tuple[str, str, int]] = {}
        unpaired: list[tuple[str, str, int]] = []
        for url, md5, nbytes in entries:
            m = mate_re.search(url.rsplit("/", 1)[-1])
            if m and m.group(1) not in mates:
                mates[m.group(1)] = (url, md5, nbytes)
            else:
                unpaired.append((url, md5, nbytes))
        if layout == "SINGLE" and len(entries) == 3 and unpaired:
            entries = [unpaired[0]]
        elif "1" in mates and "2" in mates:
            entries = [mates["1"], mates["2"]]

    return {
        "accession": row.get("run_accession", accession),
        "urls": [u for u, _, _ in entries],
        "md5s": [m for _, m, _ in entries],
        "layout": layout,
        "total_bytes": sum(nb for _, _, nb in entries),
    }


def fetch_ena_urls_to_galaxy(
    gi: Any,
    history_id: str,
    ena_info: dict[str, Any],
) -> tuple[list[str], bool]:
    """Ingest ENA FASTQ URLs directly via Galaxy POST /api/tools/fetch (0 MB client upload)."""
    urls: list[str] = ena_info["urls"]
    md5s: list[str] = ena_info.get("md5s", [])
    elements = []
    for idx, url in enumerate(urls):
        fname = url.rsplit("/", 1)[-1]
        ext = "fastqsanger.gz" if fname.lower().endswith(".gz") else "fastqsanger"
        elem: dict[str, Any] = {
            "src": "url",
            "url": url,
            "ext": ext,
            "to_posix_lines": False,
            "name": fname,
        }
        if idx < len(md5s) and md5s[idx]:
            elem["MD5"] = md5s[idx]
        elements.append(elem)

    payload = {
        "history_id": history_id,
        "targets": [{"destination": {"type": "hdas"}, "elements": elements}],
        "auto_decompress": False,
    }
    res = retry_galaxy_call(lambda: gi.tools._post(payload, url=f"{gi.url}/tools/fetch"))
    outputs = res.get("outputs") or []
    if len(outputs) < len(urls):
        raise StagingError(f"Galaxy URL fetch returned {len(outputs)} outputs for {len(urls)} URLs.")
    hda_ids = [str(o["id"]) for o in outputs[: len(urls)]]
    for idx, hid in enumerate(hda_ids, start=1):
        wait_for_dataset_ok(gi, history_id, hid, label=f"ENA file {idx}/{len(hda_ids)}")
    return hda_ids, len(hda_ids) >= 2


def fetch_accession_via_fasterq(
    gi: Any,
    history_id: str,
    accession: str,
    fasterq_tool_id: str,
) -> tuple[str, bool]:
    """Fallback ingestion via fasterq_dump; unwraps list:paired into nested paired HDCA or single HDA."""
    res = retry_galaxy_call(
        lambda: gi.tools.run_tool(
            history_id,
            fasterq_tool_id,
            {"input|input_select": "accession_number", "input|accession": accession},
        )
    )
    jobs = res.get("jobs") or []
    if not jobs:
        raise StagingError("fasterq_dump did not create a Galaxy job.")
    job_id = str(jobs[0]["id"])
    # Wait for fasterq_dump job
    from rich.console import Console

    delay = 2.0
    started = time.monotonic()
    with Console(stderr=True).status(f"Running fasterq_dump ({job_id})...") as status:
        while True:
            job = retry_galaxy_call(lambda: gi.jobs.show_job(job_id))
            st = str(job.get("state") or "queued")
            elapsed = int(time.monotonic() - started)
            status.update(
                f"fasterq_dump job [cyan]{job_id}[/cyan] state: [bold]{st}[/bold] | "
                f"{elapsed // 60:02d}:{elapsed % 60:02d} (Ctrl+C to abort)"
            )
            if st == "ok":
                break
            if st in {"error", "deleted", "failed"}:
                detail = retry_galaxy_call(lambda: gi.jobs.show_job(job_id, full_details=True))
                raise StagingError(f"fasterq_dump failed: {detail.get('stderr', '')[:300]}")
            time.sleep(delay)
            delay = min(30.0, delay * 1.5)

    for col in res.get("output_collections") or []:
        if col.get("collection_type") == "list:paired":
            detail = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(col["id"]))
            for elem in detail.get("elements", []):
                obj = elem.get("object") or {}
                if obj.get("collection_type") == "paired":
                    sub_elems = {
                        str(se.get("element_identifier")): str((se.get("object") or {}).get("id"))
                        for se in (obj.get("elements") or [])
                        if (se.get("object") or {}).get("id")
                    }
                    if "forward" in sub_elems and "reverse" in sub_elems:
                        from bioblend.galaxy.dataset_collections import CollectionDescription, HistoryDatasetElement

                        desc = CollectionDescription(
                            name=f"{accession}_paired",
                            type="paired",
                            elements=[
                                HistoryDatasetElement(name="forward", id=sub_elems["forward"]),
                                HistoryDatasetElement(name="reverse", id=sub_elems["reverse"]),
                            ],
                        )
                        top_col = retry_galaxy_call(lambda: gi.histories.create_dataset_collection(history_id, desc))
                        return str(top_col["id"]), True
                    return str(obj["id"]), True
        elif col.get("collection_type") == "list":
            detail = retry_galaxy_call(lambda: gi.dataset_collections.show_dataset_collection(col["id"]))
            for elem in detail.get("elements", []):
                obj = elem.get("object") or {}
                if obj.get("id"):
                    return str(obj["id"]), False

    raise StagingError(f"Could not unwrap fasterq_dump output collections for {accession}.")
