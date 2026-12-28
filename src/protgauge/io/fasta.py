"""
FASTA reader / writer.

Returns a list of (header, sequence) tuples.
Sequences are uppercase and whitespace-stripped.
"""

from __future__ import annotations

from pathlib import Path


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """Parse a FASTA file and return [(header, sequence), ...]."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    seqparts: list[str] = []

    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seqparts).upper()))
            header = line[1:].strip()
            seqparts = []
        else:
            seqparts.append(line)

    if header is not None:
        records.append((header, "".join(seqparts).upper()))

    return records


def write_fasta(records: list[tuple[str, str]], path: str | Path, width: int = 60) -> None:
    """Write [(header, sequence), ...] to a FASTA file, wrapping at *width* chars."""
    lines: list[str] = []
    for header, seq in records:
        lines.append(f">{header}")
        for i in range(0, len(seq), width):
            lines.append(seq[i : i + width])
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
