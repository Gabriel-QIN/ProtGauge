"""
Small-molecule ligand reader.

Returns an ``rdkit.Chem.Mol`` object.  Supports SDF, MOL, MOL2, PDB
(ligand-only PDB), and SMILES strings.
"""

from __future__ import annotations

from pathlib import Path


def read_ligand(source: str | Path):
    """
    Load a small molecule into an RDKit Mol.

    Parameters
    ----------
    source : Path to SDF/MOL/MOL2/PDB file, or a SMILES string.
    """
    try:
        from rdkit import Chem
    except ImportError:
        from protgauge.core.exceptions import DependencyNotInstalledError

        raise DependencyNotInstalledError("rdkit", extra="ligand") from None

    source_str = str(source)
    path = Path(source_str)

    if path.exists():
        ext = path.suffix.lower()
        if ext in (".sdf", ".mol"):
            supplier = Chem.SDMolSupplier(str(path), removeHs=False)
            mol = next(iter(supplier), None)
        elif ext == ".mol2":
            mol = Chem.MolFromMol2File(str(path), removeHs=False)
        elif ext == ".pdb":
            mol = Chem.MolFromPDBFile(str(path), removeHs=False)
        else:
            raise ValueError(f"Unsupported ligand file format: {ext}")
    else:
        # treat as SMILES
        mol = Chem.MolFromSmiles(source_str)

    if mol is None:
        raise ValueError(f"RDKit could not parse ligand from: {source_str!r}")
    return mol
