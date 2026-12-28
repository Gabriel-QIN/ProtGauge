"""ESMFold / OpenFold B-factor pLDDT adapter.

Extracts per-residue pLDDT stored in the B-factor column of PDB/mmCIF files
produced by ESMFold, OpenFold, or similar single-file predictors.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord
from protgauge.io.structure import read_structure


def load_esmfold_confidence(structure_path: str | Path) -> ConfidenceRecord:
    """Load per-residue pLDDT from Cα B-factors of a PDB/mmCIF structure.

    Automatically rescales ``[0, 1]`` B-factors to ``[0, 100]``.
    """
    path = Path(structure_path)
    structure = read_structure(path)
    model = next(structure.get_models(), None)
    if model is None:
        return ConfidenceRecord(
            plddt=np.asarray([], dtype=float),
            model_name=path.stem,
            metadata={"source": "ESMFold/B-factor"},
        )

    plddts: list[float] = []
    chain_map: dict[str, list[int]] = {}
    idx = 0
    for chain in model.get_chains():
        indices: list[int] = []
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            atom = res["CA"] if "CA" in res else next(iter(res.get_atoms()), None)
            if atom is None:
                continue
            plddts.append(float(atom.get_bfactor()))
            indices.append(idx)
            idx += 1
        if indices:
            chain_map[chain.id] = indices

    arr = np.asarray(plddts, dtype=float)
    if arr.size > 0 and float(np.nanmax(arr)) <= 1.0:
        arr = arr * 100.0

    return ConfidenceRecord(
        plddt=arr,
        pae=None,
        ptm=None,
        iptm=None,
        model_name=path.stem,
        chain_to_residue_indices=chain_map,
        metadata={"source": "ESMFold/B-factor"},
    )
