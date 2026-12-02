"""Extension-based dispatcher for structure files."""
from __future__ import annotations

from pathlib import Path

from protgauge.core.exceptions import InputValidationError
from protgauge.io.mmcif import read_mmcif
from protgauge.io.pdb import read_pdb

_PDB_SUFFIXES = {".pdb", ".ent"}
_CIF_SUFFIXES = {".cif", ".mmcif"}


def read_structure(path: str | Path, structure_id: str | None = None):
    """Read a PDB or mmCIF file and return a parsed structure object.

    The parser is selected from the file extension: ``.pdb``/``.ent`` are read
    with :func:`protgauge.io.read_pdb`, ``.cif``/``.mmcif`` with
    :func:`protgauge.io.read_mmcif`.

    Raises:
        InputValidationError: if the extension is not recognised.
    """
    p = Path(path)
    suffix = p.suffix.lower()

    if suffix in _PDB_SUFFIXES:
        return read_pdb(p, structure_id=structure_id)
    if suffix in _CIF_SUFFIXES:
        return read_mmcif(p, structure_id=structure_id)
    raise InputValidationError(
        f"Unsupported structure file extension {suffix!r} for {p}. "
        "Expected one of: .pdb, .ent, .cif, .mmcif"
    )
