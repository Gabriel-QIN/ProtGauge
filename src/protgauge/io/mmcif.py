"""
mmCIF structure reader wrapping gemmi (preferred) or Bio.PDB.

Returns a gemmi.Structure when gemmi is available, otherwise falls back
to Bio.PDB.MMCIFParser.  Callers that need a specific type should check
``isinstance(struct, gemmi.Structure)``.
"""

from __future__ import annotations

from pathlib import Path


def read_mmcif(path: str | Path, structure_id: str | None = None):
    """
    Parse an mmCIF file.

    Tries gemmi first; falls back to Bio.PDB.MMCIFParser.
    """
    path = Path(path)
    # --- gemmi (preferred) ---
    try:
        import gemmi

        st = gemmi.read_structure(str(path))
        st.name = structure_id or path.stem
        return st
    except ImportError:
        pass

    # --- Biopython fallback ---
    try:
        from Bio.PDB import MMCIFParser
    except ImportError:
        from protgauge.core.exceptions import DependencyNotInstalledError

        raise DependencyNotInstalledError("gemmi or biopython", extra="bio") from None

    sid = structure_id or path.stem
    parser = MMCIFParser(QUIET=True)
    return parser.get_structure(sid, str(path))
