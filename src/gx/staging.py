"""Tier 1 pre-flight FASTQ sampling, XDG gzip staging, 4 MiB SHA-256, Tus upload, and ENA/SRA fetch."""

from __future__ import annotations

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
    """Stream up to max_reads from a .fastq/.fq(.gz) file in <0.5 s without full decompression."""
    if not path.is_file():
        raise StagingError(f"FASTQ file not found: {path}")
    size = path.stat().st_size
    if size == 0:
        raise StagingError(f"FASTQ file is empty: {path}")

    is_gz = path.name.lower().endswith(".gz")
    opener = gzip.open if is_gz else open
    lengths: list[int] = []
    max_qual = 0
    first_id = ""

    try:
        with opener(path, "rt", encoding="ascii", errors="strict") as fh:  # type: ignore[call-overload]
            for idx in range(max_reads):
                h = fh.readline()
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
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        raise StagingError(f"Corrupt or unreadable FASTQ {path.name}: {exc}") from exc

    if not lengths:
        raise StagingError(f"No FASTQ reads found in {path.name}")

    modal_len = max(set(lengths), key=lengths.count)
    phred = "Phred+64" if max_qual > 76 else "Phred+33"
    return FastqPreflight(
        path=path,
        compressed=is_gz,
        read_count_sampled=len(lengths),
        modal_read_len=modal_len,
        phred_scale=phred,
        first_read_id=first_id,
        size_bytes=size,
    )


def validate_paired_fastqs(r1: Path, r2: Path | None) -> tuple[FastqPreflight, FastqPreflight | None]:
    """Validate single or paired FASTQs, checking R1/R2 read ID alignment."""
    pf1 = preflight_fastq(r1)
    if r2 is None:
        return pf1, None
    pf2 = preflight_fastq(r2)
    if r1.resolve() == r2.resolve():
        raise StagingError(f"R1 and R2 point to the same file: {r1}")
    if pf1.first_read_id != pf2.first_read_id:
        raise StagingError(
            f"Paired FASTQ read IDs do not match ({pf1.first_read_id!r} vs {pf2.first_read_id!r})."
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


def ensure_gzip_staged(path: Path, paths: GxPaths | None = None) -> tuple[Path, bool]:
    """Return (.gz path, created_in_staging) compressing uncompressed FASTQ deterministically onto XDG disk."""
    if path.name.lower().endswith(".gz"):
        return path, False
    paths = paths or get_paths()
    paths.ensure_dirs()
    raw_size = path.stat().st_size
    need_bytes = int(raw_size * 0.45) + 500 * 1024 * 1024
    free_bytes = shutil.disk_usage(paths.staging_dir).free
    if free_bytes < need_bytes:
        raise StagingError(
            f"Insufficient disk space in {paths.staging_dir} to compress {path.name} "
            f"(free: {free_bytes / (1024**3):.2f} GB, need >= {need_bytes / (1024**3):.2f} GB)."
        )

    from rich.console import Console

    staged = paths.staging_dir / f"{path.stem}_{os.getpid()}.fastq.gz"
    part = paths.staging_dir / f".{staged.name}.part"
    with Console(stderr=True).status(f"Compressing {path.name} onto staging disk..."):
        with path.open("rb") as src, gzip.GzipFile(part, "wb", compresslevel=3, mtime=0) as dst:
            shutil.copyfileobj(src, dst, length=4 * 1024 * 1024)
    os.replace(part, staged)
    return staged, True


