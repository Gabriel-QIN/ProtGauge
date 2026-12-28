"""Extension-based dispatcher for structure files."""

from __future__ import annotations

from pathlib import Path

from protgauge.core.exceptions import InputValidationError
from protgauge.io.mmcif import read_mmcif
from protgauge.io.pdb import read_pdb

_PDB_SUFFIXES = {".pdb", ".ent"}
_CIF_SUFFIXES = {".cif", ".mmcif"}

# Standard 3-to-1 amino acid mapping (avoids deprecated Bio.PDB.Polypeptide.three_to_one)
_AA_3TO1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "MSE": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


def extract_sequences(structure) -> dict[str, str]:
    """Extract per-chain 1-letter amino-acid sequences from a Bio.PDB Structure/Model.

    Only standard protein residues (plus selenomethionine ``MSE`` → ``M``) are
    included. Chains with no protein residues (e.g. water/ligand/nucleic-acid
    only chains) are omitted.
    """
    if structure is None:
        return {}
    if hasattr(structure, "get_models"):
        model = next(structure.get_models(), None)
        if model is None:
            return {}
    elif hasattr(structure, "get_chains"):
        model = structure
    else:
        return {}

    sequences: dict[str, str] = {}
    for chain in model.get_chains():
        letters: list[str] = []
        for res in chain.get_residues():
            resname = res.get_resname().strip().upper()
            aa = _AA_3TO1.get(resname)
            if aa is not None and (res.id[0] == " " or resname == "MSE"):
                letters.append(aa)
        if letters:
            sequences[chain.id] = "".join(letters)
    return sequences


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
