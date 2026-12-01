"""Interactive fuzzy finder (prompt_toolkit default + optional PATH fzf) and FASTQ auto-pairer."""

from __future__ import annotations

import gzip
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

_FASTQ_EXT_RE = re.compile(r"\.(?:fastq|fq)(?:\.gz)?$", re.IGNORECASE)
_PAIR_RE = re.compile(
    r"^(?P<prefix>.+?)(?P<sep>[._-])(?P<tag>R?[12]|fwd|rev)(?P<suffix>(?:_001)?)\.(?P<ext>(?:fastq|fq)(?:\.gz)?)$",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class PickItem:
    """Selectable entry shown in fuzzy finder with live preview text."""

    value: str
    label: str
    preview: str
    search_text: str = ""


@dataclass(frozen=True)
class FastqCandidate:
    """Auto-paired or single/orphan local FASTQ entry."""

    sample: str
    r1: Path
    r2: Path | None
    total_bytes: int
    compressed: bool
    is_orphan: bool = False

    @property
    def label(self) -> str:
        mb = self.total_bytes / (1024 * 1024)
        gz = "gz" if self.compressed else "RAW"
        if self.r2:
            return f"[PAIRED] {self.sample} ({mb:.1f} MB, {gz})"
        if self.is_orphan:
            return f"[ORPHAN R1] {self.sample} ({mb:.1f} MB, {gz})"
        return f"[SINGLE] {self.sample} ({mb:.1f} MB, {gz})"


def is_interactive_tty(*, no_interactive: bool = False) -> bool:
    """Return True only when stdin and stdout are interactive TTYs outside CI."""
    return (
        not no_interactive
        and sys.stdin.isatty()
        and sys.stdout.isatty()
        and not os.getenv("CI")
    )


def fuzzy_score(query: str, text: str) -> float | None:
    """Tiered subsequence scorer: exact (4.0) > prefix (3+) > substring (2+) > compact subsequence (1+)."""
    q = query.strip().lower()
    if not q:
        return 0.0
    t = text.lower()
    m, n = len(q), len(t)
    if m > n:
        return None

    best_start = [-1] * m
    min_span = n + 1
    best_pos: tuple[int, int] | None = None
    for ti, ch in enumerate(t):
        for qi in range(m - 1, -1, -1):
            if ch == q[qi]:
                if qi == 0:
                    best_start[0] = ti
                elif best_start[qi - 1] != -1:
                    best_start[qi] = best_start[qi - 1]
                if qi == m - 1 and best_start[qi] != -1:
                    span = ti - best_start[qi] + 1
                    if span < min_span:
                        min_span = span
                        best_pos = (best_start[qi], ti)
    if best_pos is None:
        return None

    if q == t:
        return 4.0
    if t.startswith(q):
        return 3.0 + 1.0 / (1.0 + n - m)
    sub_idx = t.find(q)
    if sub_idx != -1:
        boundary = 0.5 if t[sub_idx - 1] in "_-./ " else 0.0
        return 2.0 + boundary + 0.49 / (1.0 + sub_idx + n)

    start_pos, _ = best_pos
    compactness = m / min_span
    boundary = 0.25 if (start_pos == 0 or t[start_pos - 1] in "_-./ ") else 0.0
    return 1.0 + 0.5 * compactness + boundary + 0.24 / (1.0 + n)


def filter_candidates(query: str, items: Sequence[PickItem]) -> list[PickItem]:
    """Return items matching query ordered by fuzzy score descending."""
    if not query.strip():
        return list(items)
    scored: list[tuple[float, int, PickItem]] = []
    for idx, item in enumerate(items):
        haystack = f"{item.label} {item.value} {item.search_text}"
        sc = fuzzy_score(query, haystack)
        if sc is not None:
            scored.append((sc, -idx, item))
    scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
    return [x[2] for x in scored]


def _normalize_pair_role(tag: str) -> tuple[str, str]:
    low = tag.lower()
    if low == "r1":
        return "r", "1"
    if low == "r2":
        return "r", "2"
    if low == "fwd":
        return "dir", "1"
    if low == "rev":
        return "dir", "2"
    return "num", low


def discover_fastq_pairs(directory: Path | None = None) -> list[FastqCandidate]:
    """Discover local FASTQ files and group R1/R2 pairs into single selectable candidates."""
    root = (directory or Path.cwd()).expanduser()
    if not root.is_dir():
        return []
    files = sorted(p for p in root.iterdir() if p.is_file() and _FASTQ_EXT_RE.search(p.name))

    groups: dict[tuple[str, str, str, str, str], dict[str, Path]] = {}
    singles: list[Path] = []
    for f in files:
        m = _PAIR_RE.match(f.name)
        if m:
            family, mate = _normalize_pair_role(m.group("tag"))
            key = (m.group("prefix"), m.group("sep"), family, m.group("suffix").lower(), m.group("ext").lower())
            groups.setdefault(key, {})[mate] = f
        else:
            singles.append(f)

    out: list[FastqCandidate] = []
    for (prefix, _sep, _fam, _suffix, ext), mates in sorted(groups.items()):
        r1 = mates.get("1")
        r2 = mates.get("2")
        if r1 and r2:
            size = r1.stat().st_size + r2.stat().st_size
            out.append(FastqCandidate(prefix, r1, r2, size, ext.endswith(".gz"), is_orphan=False))
        else:
            only = r1 or r2
            assert only is not None
            out.append(FastqCandidate(prefix, only, None, only.stat().st_size, ext.endswith(".gz"), is_orphan=bool(r1)))

    for s in singles:
        sample = _FASTQ_EXT_RE.sub("", s.name)
        out.append(FastqCandidate(sample, s, None, s.stat().st_size, s.name.lower().endswith(".gz")))
    return out


def peek_fastq_preview(path: Path) -> str:
    """Read first 4 lines of a FASTQ (.fq or .fq.gz) in <5 ms for picker preview."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="ascii", errors="replace") as fh:  # type: ignore[call-overload]
            lines = [fh.readline().rstrip("\r\n") for _ in range(4)]
        if len(lines) < 4 or not lines[0].startswith("@") or not lines[2].startswith("+"):
            return "Invalid or non-standard FASTQ header"
        seq = lines[1]
        qual = lines[3]
        ords = [ord(c) for c in qual[:100]]
        phred = "Phred+64?" if ords and max(ords) > 76 else "Phred+33"
        return f"Read len: {len(seq)} bp | {phred} | ID: {lines[0][:48]}"
    except OSError as exc:
        return f"Unreadable ({exc})"


def _pick_with_fzf(items: Sequence[PickItem], title: str) -> PickItem | None:
    fzf_bin = shutil.which("fzf")
    if not fzf_bin:
        return None
    mapping = {f"{i}\t{it.label}": it for i, it in enumerate(items)}
    lines = "\n".join(mapping.keys())
    # Preview uses python one-liner reading lines via env? Keep simple with inline header/search!
    res = subprocess.run(
        [fzf_bin, "--with-nth=2..", "--delimiter=\t", "--prompt", f"{title}> ", "--height=50%", "--reverse"],
        input=lines,
        text=True,
        encoding="utf-8",
        capture_output=False,
        stdout=subprocess.PIPE,
        check=False,
    )
    if res.returncode != 0:
        return None
    chosen = res.stdout.strip()
    return mapping.get(chosen)


def _pick_with_prompt_toolkit(items: Sequence[PickItem], title: str) -> PickItem | None:
    from prompt_toolkit.application import Application
    from prompt_toolkit.buffer import Buffer
    from prompt_toolkit.key_binding import KeyBindings
    from prompt_toolkit.layout import HSplit, VSplit, Window
    from prompt_toolkit.layout.controls import BufferControl, FormattedTextControl
    from prompt_toolkit.widgets import Frame

    state: dict[str, object] = {"filtered": list(items), "idx": 0, "result": None}
    search_buf = Buffer()

    def on_change(_buf: Buffer) -> None:
        state["filtered"] = filter_candidates(search_buf.text, items)
        state["idx"] = 0

    search_buf.on_text_changed += on_change

    def render_list() -> list[tuple[str, str]]:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        idx: int = state["idx"]  # type: ignore[assignment]
        if not filtered:
            return [("class:muted", "  (no matches - refine filter or press Esc)")]
        start = max(0, idx - 6)
        window = filtered[start : start + 14]
        out: list[tuple[str, str]] = [("class:muted", f"  [{idx + 1}/{len(filtered)} matches]\n")]
        for offset, item in enumerate(window):
            real_idx = start + offset
            prefix = "> " if real_idx == idx else "  "
            style = "reverse bold" if real_idx == idx else ""
            out.append((style, f"{prefix}{item.label}\n"))
        return out

    def render_preview() -> str:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        idx: int = state["idx"]  # type: ignore[assignment]
        if not filtered:
            return "No item selected."
        return filtered[idx].preview

    kb = KeyBindings()

    @kb.add("up")
    @kb.add("c-k")
    @kb.add("c-p")
    def _up(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if filtered:
            state["idx"] = max(0, int(state["idx"]) - 1)  # type: ignore[arg-type]

    @kb.add("down")
    @kb.add("c-j")
    @kb.add("c-n")
    def _down(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if filtered:
            state["idx"] = min(len(filtered) - 1, int(state["idx"]) + 1)  # type: ignore[arg-type]

    @kb.add("pageup")
    def _pageup(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if filtered:
            state["idx"] = max(0, int(state["idx"]) - 10)  # type: ignore[arg-type]

    @kb.add("pagedown")
    def _pagedown(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if filtered:
            state["idx"] = min(len(filtered) - 1, int(state["idx"]) + 10)  # type: ignore[arg-type]

    @kb.add("home")
    def _home(event) -> None:
        if state["filtered"]:
            state["idx"] = 0

    @kb.add("end")
    def _end(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if filtered:
            state["idx"] = len(filtered) - 1

    @kb.add("enter")
    def _accept(event) -> None:
        filtered: list[PickItem] = state["filtered"]  # type: ignore[assignment]
        if not filtered:
            return
        state["result"] = filtered[int(state["idx"])]  # type: ignore[arg-type]
        event.app.exit()

    @kb.add("escape")
    @kb.add("c-c")
    def _cancel(event) -> None:
        state["result"] = None
        event.app.exit()

    cols = shutil.get_terminal_size((100, 24)).columns
    list_win = Frame(Window(FormattedTextControl(render_list), wrap_lines=False), title=title)
    prev_win = Frame(Window(FormattedTextControl(render_preview), wrap_lines=True), title="Preview")
    body = VSplit([list_win, prev_win]) if cols >= 90 else HSplit([list_win, prev_win])
    root = HSplit(
        [
            Frame(Window(BufferControl(buffer=search_buf), height=1), title="Filter (Up/Down/PgUp/PgDn, Enter, Esc)"),
            body,
        ]
    )

    from prompt_toolkit.output.defaults import create_output

    pt_output = None if sys.stdout.isatty() else create_output(stdout=sys.stderr)
    app: Application[None] = Application(layout=root_to_layout(root), key_bindings=kb, full_screen=False, output=pt_output)
    app.run()
    return state["result"]  # type: ignore[return-value]


def root_to_layout(container):
    from prompt_toolkit.layout import Layout

    return Layout(container)


def pick_item(
    items: Sequence[PickItem],
    *,
    title: str = "Select",
    prefer_fzf: bool | None = None,
) -> PickItem | None:
    """Open interactive fuzzy picker (system fzf if requested/present, else prompt_toolkit)."""
    if not items:
        return None
    if not is_interactive_tty():
        raise RuntimeError("Interactive fuzzy picker requires a TTY.")
    use_fzf = (
        prefer_fzf
        if prefer_fzf is not None
        else (os.getenv("GX_PICKER", "").lower() == "fzf" and bool(shutil.which("fzf")))
    )
    if use_fzf:
        return _pick_with_fzf(items, title)
    return _pick_with_prompt_toolkit(items, title)
