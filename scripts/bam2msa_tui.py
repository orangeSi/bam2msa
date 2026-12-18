#!/usr/bin/env python3
"""Interactive terminal viewer for bam2msa pairwise/format-2 alignment output.

This is an independent, dependency-free TUI. It consumes bam2msa output from a
file or stdin and optional annotation TSV output.
"""
from __future__ import annotations

import argparse
import csv
import curses
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[ -/]*[@-~]")


def strip_ansi(text: str) -> str:
    return ANSI_RE.sub("", text)


def clean_field(value: str) -> str:
    return strip_ansi(value).strip()


@dataclass
class AlignmentRow:
    query_id: str
    query_msa: str
    ref_msa: str
    consensus: str
    region: str
    r1_or_r2: str = ""
    strand: str = ""
    flag: str = ""
    pos: str = ""
    mapq: str = ""
    cigar: str = ""
    ref_align_start: str = ""
    ref_align_end: str = ""
    softclip_left: str = ""
    softclip_right: str = ""
    read_align_start: str = ""
    read_align_end: str = ""
    read_length: str = ""
    source_format: str = "format1"

    def is_variant(self) -> bool:
        return any(ch in "XID" for ch in self.consensus)

    def mapq_value(self) -> int:
        try:
            return int(self.mapq)
        except (TypeError, ValueError):
            return -1


@dataclass
class AlignmentData:
    rows: List[AlignmentRow]
    format: str = "format1"


@dataclass
class ReadAnnotation:
    summaries: List[str] = field(default_factory=list)
    variants: List[str] = field(default_factory=list)


def parse_region_start(region: str) -> int:
    match = re.search(r":(\d+)-(\d+)$", region)
    if not match:
        return 1
    return int(match.group(1))


def consensus_from_pair(query: str, reference: str) -> str:
    if len(query) != len(reference):
        raise ValueError("query and reference alignment lengths differ")
    out = []
    for q, r in zip(query, reference):
        if q == r:
            out.append("=")
        elif q == "-":
            out.append("D")
        elif r == "-":
            out.append("I")
        else:
            out.append("X")
    return "".join(out)


def reconstruct_ref_for_format2(reference: str, query: str, consensus: str) -> str:
    """Rebuild the reference alignment for format-2 query rows."""
    ref_chars: List[str] = []
    ref_index = 0
    for index in range(len(query)):
        marker = consensus[index] if index < len(consensus) else ""
        if marker == "I":
            ref_chars.append("-")
            continue
        if ref_index < len(reference):
            ref_chars.append(reference[ref_index])
            ref_index += 1
        else:
            ref_chars.append("-")
    return "".join(ref_chars)


def _parse_format1(lines: Sequence[str]) -> AlignmentData:
    rows: List[AlignmentRow] = []
    for line_number, line in enumerate(lines[1:], start=2):
        if not line.strip() or line.startswith("#"):
            continue
        fields = [clean_field(field) for field in line.rstrip("\r\n").split("\t")]
        if len(fields) < 11:
            raise ValueError(f"malformed format-1 TSV row at line {line_number}")
        fields.extend([""] * (18 - len(fields)))
        rows.append(
            AlignmentRow(
                query_id=fields[4],
                query_msa=fields[0],
                ref_msa=fields[1],
                consensus=fields[2],
                region=fields[3],
                r1_or_r2=fields[5],
                strand=fields[6],
                flag=fields[7],
                pos=fields[8],
                mapq=fields[9],
                cigar=fields[10],
                ref_align_start=fields[11],
                ref_align_end=fields[12],
                softclip_left=fields[13],
                softclip_right=fields[14],
                read_align_start=fields[15],
                read_align_end=fields[16],
                read_length=fields[17],
                source_format="format1",
            )
        )
    return AlignmentData(rows=rows, format="format1")


def _parse_format2(lines: Sequence[str]) -> AlignmentData:
    rows: List[AlignmentRow] = []
    current_region = ""
    current_reference = ""
    for line_number, line in enumerate(lines[1:], start=2):
        if not line.strip() or line.startswith("#"):
            continue
        fields = [clean_field(field) for field in line.rstrip("\r\n").split("\t")]
        if len(fields) < 4:
            raise ValueError(f"malformed format-2 TSV row at line {line_number}")
        fields.extend([""] * (17 - len(fields)))
        seq_type = fields[0]
        if seq_type == "ref":
            current_region = fields[1]
            current_reference = fields[2]
            continue
        if seq_type != "query":
            continue
        query_id = fields[1]
        query_msa = fields[2]
        consensus = fields[3]
        if query_id == "id" and query_msa == "alignment":
            continue
        ref_msa = reconstruct_ref_for_format2(current_reference, query_msa, consensus)
        rows.append(
            AlignmentRow(
                query_id=query_id,
                query_msa=query_msa,
                ref_msa=ref_msa,
                consensus=consensus,
                region=current_region,
                r1_or_r2=fields[4],
                strand=fields[5],
                flag=fields[6],
                pos=fields[7],
                mapq=fields[8],
                cigar=fields[9],
                ref_align_start=fields[10],
                ref_align_end=fields[11],
                softclip_left=fields[12],
                softclip_right=fields[13],
                read_align_start=fields[14],
                read_align_end=fields[15],
                read_length=fields[16],
                source_format="format2",
            )
        )
    return AlignmentData(rows=rows, format="format2")


def _parse_fasta_msa(lines: Sequence[str]) -> AlignmentData:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    seq_parts: List[str] = []
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_parts)))
            header = line[1:].strip()
            seq_parts = []
        elif line.strip() and header is not None:
            seq_parts.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq_parts)))
    if not records:
        raise ValueError("empty FASTA MSA input")

    ref_header, ref_seq = records[0]
    region = ref_header[4:] if ref_header.startswith("ref_") else ref_header
    rows: List[AlignmentRow] = []
    for header, query_seq in records[1:]:
        if len(query_seq) != len(ref_seq):
            raise ValueError(f"MSA sequence {header} length differs from reference")
        rows.append(
            AlignmentRow(
                query_id=header.split()[0],
                query_msa=query_seq,
                ref_msa=ref_seq,
                consensus=consensus_from_pair(query_seq, ref_seq),
                region=region,
                source_format="msa",
            )
        )
    return AlignmentData(rows=rows, format="msa")


def parse_input(text: str) -> AlignmentData:
    lines = [strip_ansi(line) for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("empty alignment input")
    first = lines[0].lstrip()
    if first.startswith(">"):
        return _parse_fasta_msa(lines)
    header = first.lstrip("#").split("\t")
    if header and header[0].strip() == "seq_type":
        return _parse_format2(lines)
    if header and header[0].strip() == "query_msa":
        return _parse_format1(lines)
    raise ValueError("unrecognized input format: expected bam2msa format 1/2 TSV or MSA FASTA")


def parse_annotation(text: str) -> Dict[str, ReadAnnotation]:
    grouped: Dict[str, ReadAnnotation] = {}
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return grouped
    reader = csv.DictReader(lines, delimiter="\t")
    if not reader.fieldnames or "read_id" not in reader.fieldnames:
        raise ValueError("annotation TSV must contain a read_id column")
    for row in reader:
        read_id = row.get("read_id", "")
        if not read_id:
            continue
        item = grouped.setdefault(read_id, ReadAnnotation())
        record_type = row.get("record_type", "")
        if record_type == "read_cds":
            label = (
                row.get("gene_name")
                or row.get("gene_id")
                or row.get("transcript_id")
                or row.get("cds_id")
                or "CDS"
            )
            change = row.get("aa_change", "")
            consequence = row.get("consequence", "")
            item.summaries.append(f"{label}: {change} ({consequence})")
        elif record_type == "variant":
            event = row.get("event", "")
            pos = row.get("pos", "")
            label = row.get("gene_name") or row.get("gene_id") or ""
            change = row.get("aa_change", "")
            consequence = row.get("consequence", "")
            item.variants.append(f"{event} {pos} {label} {change} ({consequence})".strip())
    return grouped


def reference_coordinates(row: AlignmentRow) -> List[Optional[int]]:
    start = parse_region_start(row.region)
    coordinates: List[Optional[int]] = []
    position = start
    for index, ref_char in enumerate(row.ref_msa):
        marker = row.consensus[index] if index < len(row.consensus) else ""
        is_insertion = marker == "I" or (row.source_format == "msa" and ref_char == "-")
        if is_insertion:
            coordinates.append(None)
        else:
            coordinates.append(position)
            position += 1
    return coordinates


def filter_rows(
    rows: Sequence[AlignmentRow],
    *,
    query_text: str = "",
    strand: Optional[str] = None,
    only_variant: bool = False,
    min_mapq: Optional[int] = None,
) -> List[AlignmentRow]:
    query_lower = query_text.lower()
    result = []
    for row in rows:
        if query_lower and query_lower not in row.query_id.lower():
            continue
        if strand is not None and row.strand != strand:
            continue
        if only_variant and not row.is_variant():
            continue
        if min_mapq is not None and row.mapq_value() < min_mapq:
            continue
        result.append(row)
    return result


def build_ruler(row: AlignmentRow, hscroll: int, width: int) -> str:
    if width <= 0:
        return ""
    coordinates = reference_coordinates(row)
    chars = [" "] * width
    start_coord = coordinates[hscroll] if hscroll < len(coordinates) else None
    if start_coord is None:
        start_coord = parse_region_start(row.region)
    end_col = min(len(coordinates), hscroll + width)
    last_end = -2
    for index in range(hscroll, end_col):
        coord = coordinates[index]
        if coord is None or (coord - start_coord) % 10 != 0:
            continue
        label = str(coord)
        rel = index - hscroll
        pos = rel - len(label) + 1
        if pos < 0:
            pos = rel
        if pos <= last_end + 1 or pos + len(label) > width:
            continue
        chars[pos:pos + len(label)] = list(label)
        last_end = pos + len(label) - 1
        if rel < width and chars[rel] == " ":
            chars[rel] = "|"
    return "".join(chars)


class TuiApp:
    def __init__(self, stdscr, data: AlignmentData,
                 annotations: Dict[str, ReadAnnotation], use_color: bool):
        self.stdscr = stdscr
        self.data = data
        self.annotations = annotations
        self.use_color = use_color
        self.rows = list(data.rows)
        self.filtered = list(data.rows)
        self.selected = 0
        self.top = 0
        self.hscroll = 0
        self.query_text = ""
        self.strand_filter: Optional[str] = None
        self.only_variant = False
        self.min_mapq: Optional[int] = None
        self.show_detail = False
        self.show_annotations = True
        self.colors: Dict[str, int] = {}

    def setup_colors(self) -> None:
        self.colors = {}
        if not self.use_color or not curses.has_colors():
            return
        try:
            curses.start_color()
        except curses.error:
            return
        try:
            curses.use_default_colors()
        except curses.error:
            pass
        definitions = {
            "mismatch": (curses.COLOR_WHITE, curses.COLOR_RED),
            "deletion": (curses.COLOR_WHITE, curses.COLOR_BLUE),
            "insertion": (curses.COLOR_BLACK, curses.COLOR_MAGENTA),
            "boundary": (curses.COLOR_YELLOW, -1),
            "softclip": (curses.COLOR_CYAN, -1),
            "reference": (curses.COLOR_GREEN, -1),
            "status": (curses.COLOR_CYAN, -1),
        }
        pair_id = 1
        for name, (fg, bg) in definitions.items():
            try:
                curses.init_pair(pair_id, fg, bg)
                self.colors[name] = curses.color_pair(pair_id)
            except curses.error:
                try:
                    curses.init_pair(pair_id, fg, curses.COLOR_BLACK)
                    self.colors[name] = curses.color_pair(pair_id)
                except curses.error:
                    self.colors[name] = 0
            pair_id += 1

    def apply_filter(self) -> None:
        self.filtered = filter_rows(
            self.rows,
            query_text=self.query_text,
            strand=self.strand_filter,
            only_variant=self.only_variant,
            min_mapq=self.min_mapq,
        )
        self.selected = 0
        self.top = 0

    def current_row(self) -> Optional[AlignmentRow]:
        if not self.filtered:
            return None
        if self.selected >= len(self.filtered):
            self.selected = len(self.filtered) - 1
        if self.selected < 0:
            self.selected = 0
        return self.filtered[self.selected]

    def status_text(self) -> str:
        parts = []
        if self.query_text:
            parts.append(f"id~{self.query_text}")
        if self.strand_filter:
            parts.append(f"strand={self.strand_filter}")
        if self.only_variant:
            parts.append("variants-only")
        if self.min_mapq is not None:
            parts.append(f"mapq>={self.min_mapq}")
        return "filter: " + (", ".join(parts) if parts else "all")

    def safe_add(self, y: int, x: int, text: str, attr: int = 0) -> None:
        height, width = self.stdscr.getmaxyx()
        if y < 0 or y >= height or x < 0 or x >= width or not text:
            return
        clipped = text[: max(0, width - x)]
        try:
            self.stdscr.addstr(y, x, clipped, attr)
        except curses.error:
            pass

    def char_attr(self, row: AlignmentRow, index: int) -> int:
        if not self.colors:
            return 0
        marker = row.consensus[index] if index < len(row.consensus) else "="
        if marker == "X":
            return self.colors.get("mismatch", 0)
        if marker == "D":
            return self.colors.get("deletion", 0)
        if marker == "I":
            return self.colors.get("insertion", 0)
        if marker == "=":
            return 0
        return self.colors.get("boundary", 0)

    def draw_sequence(self, y: int, x: int, sequence: str,
                      row: Optional[AlignmentRow] = None,
                      ref_row: bool = False) -> None:
        height, width = self.stdscr.getmaxyx()
        max_cols = max(0, width - x)
        start = self.hscroll
        end = min(len(sequence), start + max_cols)
        if start >= end:
            return
        if ref_row:
            attr = self.colors.get("reference", 0)
            self.safe_add(y, x, sequence[start:end], attr)
            return
        if row is None or not self.colors:
            self.safe_add(y, x, sequence[start:end])
            return
        for column in range(start, end):
            char = sequence[column]
            attr = self.char_attr(row, column)
            self.safe_add(y, x + column - start, char, attr)

    def annotation_text(self, row: AlignmentRow, limit: int) -> List[str]:
        note = self.annotations.get(row.query_id)
        if note is None or not self.show_annotations:
            return []
        lines = [f"  annotation: {item}" for item in note.summaries]
        if not lines:
            lines = [f"  variant: {item}" for item in note.variants]
        if limit > 0 and len(lines) > limit:
            total = len(note.summaries) + len(note.variants)
            lines = lines[:limit]
            lines.append(f"  ... ({total} annotation rows total)")
        return lines

    def detail_lines(self, row: AlignmentRow, limit: int) -> List[str]:
        lines = [
            f"  read={row.query_id} type={row.r1_or_r2} strand={row.strand} flag={row.flag} "
            f"pos={row.pos} mapq={row.mapq} cigar={row.cigar}",
            f"  ref={row.ref_align_start}-{row.ref_align_end} softclip={row.softclip_left}/{row.softclip_right} "
            f"read_align={row.read_align_start}-{row.read_align_end} len={row.read_length}",
        ]
        lines.extend(self.annotation_text(row, max(0, limit - len(lines))))
        return lines[:limit]

    def prompt(self, label: str) -> str:
        height, width = self.stdscr.getmaxyx()
        self.safe_add(height - 1, 0, " " * max(0, width - 1))
        self.safe_add(height - 1, 0, label)
        self.stdscr.refresh()
        try:
            curses.echo()
            curses.curs_set(1)
            value = self.stdscr.getstr(height - 1, min(width - 1, len(label)), 200)
            return value.decode("utf-8", "replace").strip()
        except (curses.error, KeyboardInterrupt):
            return ""
        finally:
            try:
                curses.noecho()
                curses.curs_set(0)
            except curses.error:
                pass

    def show_help(self) -> None:
        self.stdscr.erase()
        lines = [
            "bam2msa TUI key help",
            "",
            "q / Esc      quit",
            "j / Down     next read",
            "k / Up       previous read",
            "g / G        first / last read",
            "PageUp/Down  page reads",
            "h / l        scroll alignment columns",
            "H / L        scroll large step",
            "v            toggle only reads with SNP/indel",
            "s            cycle strand filter: all / + / -",
            "/            filter by read ID substring",
            "m            filter by minimum MAPQ",
            "r            reset all filters",
            "i            toggle metadata/details panel",
            "a            toggle annotation display",
            "c            toggle colors",
            "?            show this help",
        ]
        for index, line in enumerate(lines):
            if index < self.stdscr.getmaxyx()[0]:
                self.safe_add(index, 0, line)
        self.safe_add(self.stdscr.getmaxyx()[0] - 1, 0, "Press any key to return", curses.A_DIM)
        self.stdscr.refresh()
        self.stdscr.getch()

    def draw(self) -> None:
        height, width = self.stdscr.getmaxyx()
        self.stdscr.erase()
        if height < 8 or width < 25:
            self.safe_add(0, 0, "Terminal too small for bam2msa TUI (need at least 25x8)")
            self.stdscr.refresh()
            return

        row = self.current_row()
        id_width = 12
        if self.rows:
            id_width = min(24, max(8, max(len(r.query_id) for r in self.rows)))
        prefix_width = id_width + 2
        seq_width = max(1, width - prefix_width)

        region = row.region if row else (self.data.rows[0].region if self.data.rows else "-")
        total = len(self.rows)
        shown = len(self.filtered)
        selected_label = f"{self.selected + 1}/{shown}" if shown else "0/0"
        header = (
            f" bam2msa TUI | {region} | reads {selected_label} (total {total}) | "
            f"cols {self.hscroll + 1}-{self.hscroll + seq_width} | {self.status_text()}"
        )
        self.safe_add(0, 0, header, curses.A_BOLD)

        if row is not None:
            ruler = build_ruler(row, self.hscroll, seq_width)
            self.safe_add(1, prefix_width, ruler, curses.A_DIM)
            self.safe_add(2, 0, f"  {'REF':<{id_width}}")
            self.draw_sequence(2, prefix_width, row.ref_msa, ref_row=True)

        detail_height = 7 if self.show_detail else 2
        list_end = max(4, height - detail_height)
        list_rows = max(1, list_end - 3)

        if not self.rows:
            self.safe_add(4, 0, " No aligned reads in input")
        elif not self.filtered:
            self.safe_add(4, 0, " No reads match the current filter (press r to reset)")
        else:
            if self.selected < self.top:
                self.top = self.selected
            if self.selected >= self.top + list_rows:
                self.top = self.selected - list_rows + 1
            self.top = max(0, min(self.top, max(0, len(self.filtered) - list_rows)))
            for screen_index in range(list_rows):
                index = self.top + screen_index
                if index >= len(self.filtered):
                    break
                item = self.filtered[index]
                is_selected = index == self.selected
                marker = ">" if is_selected else " "
                label = f"{marker} {item.query_id[: id_width - 1]:<{id_width}}"
                attr = curses.A_REVERSE if is_selected and not self.colors else curses.A_BOLD if is_selected else 0
                self.safe_add(3 + screen_index, 0, label, attr)
                self.draw_sequence(3 + screen_index, prefix_width, item.query_msa, item)

        if row is not None and self.show_detail:
            lines = self.detail_lines(row, max(1, height - list_end - 1))
            for offset, line in enumerate(lines):
                self.safe_add(list_end + offset, 0, line)
        keys = (
            " q quit | j/k read | h/l scroll | v variants | s strand | / search | "
            "m mapq | r reset | i details | a annotation | ? help"
        )
        self.safe_add(height - 1, 0, keys, self.colors.get("status", curses.A_DIM))
        self.stdscr.refresh()

    def run(self) -> None:
        self.setup_colors()
        try:
            curses.curs_set(0)
        except curses.error:
            pass
        while True:
            self.draw()
            try:
                key = self.stdscr.getch()
            except KeyboardInterrupt:
                break
            if key in (ord("q"), ord("Q"), 27):
                break
            if key in (curses.KEY_UP, ord("k")):
                self.selected = max(0, self.selected - 1)
            elif key in (curses.KEY_DOWN, ord("j")):
                self.selected = min(max(0, len(self.filtered) - 1), self.selected + 1)
            elif key in (curses.KEY_HOME, ord("g")):
                self.selected = 0
                self.top = 0
            elif key in (curses.KEY_END, ord("G")):
                self.selected = max(0, len(self.filtered) - 1)
            elif key == curses.KEY_PPAGE:
                height = self.stdscr.getmaxyx()[0]
                self.selected = max(0, self.selected - max(1, height // 4))
            elif key == curses.KEY_NPAGE:
                height = self.stdscr.getmaxyx()[0]
                self.selected = min(max(0, len(self.filtered) - 1), self.selected + max(1, height // 4))
            elif key in (ord("h"), curses.KEY_LEFT):
                self.hscroll = max(0, self.hscroll - 10)
            elif key in (ord("l"), curses.KEY_RIGHT):
                self.hscroll += 10
            elif key == ord("H"):
                self.hscroll = max(0, self.hscroll - max(10, self.stdscr.getmaxyx()[1] // 2))
            elif key == ord("L"):
                self.hscroll += max(10, self.stdscr.getmaxyx()[1] // 2)
            elif key == ord("v"):
                self.only_variant = not self.only_variant
                self.apply_filter()
            elif key == ord("s"):
                self.strand_filter = {None: "+", "+": "-", "-": None}[self.strand_filter]
                self.apply_filter()
            elif key == ord("r"):
                self.query_text = ""
                self.strand_filter = None
                self.only_variant = False
                self.min_mapq = None
                self.apply_filter()
            elif key == ord("/"):
                self.query_text = self.prompt("Search read ID: ")
                self.apply_filter()
            elif key == ord("m"):
                value = self.prompt("Minimum MAPQ: ")
                if value:
                    try:
                        self.min_mapq = int(value)
                    except ValueError:
                        pass
                else:
                    self.min_mapq = None
                self.apply_filter()
            elif key == ord("i"):
                self.show_detail = not self.show_detail
            elif key == ord("a"):
                self.show_annotations = not self.show_annotations
            elif key == ord("c"):
                self.use_color = not self.use_color
                self.setup_colors()
            elif key == ord("?"):
                self.show_help()
            elif key == curses.KEY_RESIZE:
                self.hscroll = max(0, self.hscroll)


def open_tty_input() -> Optional[object]:
    """Reopen stdin to the controlling terminal after reading piped data."""
    if sys.stdin.isatty():
        return None
    try:
        handle = open("/dev/tty", "r+b", buffering=0)
    except OSError as exc:
        raise ValueError(f"cannot open controlling terminal for TUI input: {exc}")
    os.dup2(handle.fileno(), 0)
    return handle


def run_tui(data: AlignmentData, annotations: Dict[str, ReadAnnotation],
            use_color: bool = True) -> None:
    if not sys.stdout.isatty():
        raise ValueError("TUI requires interactive stdout (do not redirect screen output)")
    tty_handle = None
    if not sys.stdin.isatty():
        tty_handle = open_tty_input()
    try:
        app = TuiApp(None, data, annotations, use_color)
        curses.wrapper(lambda stdscr: _run_wrapper(app, stdscr))
    finally:
        if tty_handle is not None:
            tty_handle.close()


def _run_wrapper(app: TuiApp, stdscr) -> None:
    app.stdscr = stdscr
    app.run()


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Interactive terminal viewer for bam2msa alignment output"
    )
    parser.add_argument(
        "input",
        nargs="?",
        default="-",
        help="format-1/format-2 TSV or MSA FASTA file; default '-' reads stdin",
    )
    parser.add_argument(
        "--annotation",
        default=None,
        help="optional bam2msa annotation TSV to display read details",
    )
    parser.add_argument("--no-color", action="store_true", help="disable colors")
    parser.add_argument("--version", action="version", version="bam2msa-tui 0.10.0")
    args = parser.parse_args(argv)

    try:
        if args.input in ("-", "STDIN"):
            if sys.stdin.isatty():
                parser.error("provide an alignment file or pipe bam2msa output on stdin")
            text = sys.stdin.read()
        else:
            text = Path(args.input).read_text(encoding="utf-8")
        data = parse_input(text)
        annotations: Dict[str, ReadAnnotation] = {}
        if args.annotation:
            annotations = parse_annotation(Path(args.annotation).read_text(encoding="utf-8"))
        run_tui(data, annotations, use_color=not args.no_color)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
