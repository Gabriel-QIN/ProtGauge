"""
PDB structure reader wrapping Bio.PDB.

Returns a Bio.PDB.Structure object.  Raises ``DependencyNotInstalledError``
if Biopython is absent.
"""

from __future__ import annotations

from pathlib import Path

from protgauge.core.exceptions import DependencyNotInstalledError


def read_pdb(path: str | Path, structure_id: str | None = None):
    """
    Parse a PDB file and return a ``Bio.PDB.Structure``.

    Parameters
    ----------
    path         : Path to the ``.pdb`` file.
    structure_id : ID string for the structure; defaults to the file stem.
    """
    try:
        from Bio.PDB import PDBParser
    except ImportError:
        raise DependencyNotInstalledError("biopython", extra="bio") from None

    sid = structure_id or Path(path).stem
    parser = PDBParser(QUIET=True)
    return parser.get_structure(sid, str(path))
