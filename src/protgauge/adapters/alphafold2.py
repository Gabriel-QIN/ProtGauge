"""AlphaFold2 / ColabFold adapter.

Parses ColabFold `*_scores.json` and `*_pae.json` files.
License: Adapter code MIT; upstream ColabFold Apache-2.0.
See THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def load_colabfold_confidence(
    scores_path: str | Path,
    pae_path: str | Path | None = None,
) -> ConfidenceRecord:
    """
    Load AlphaFold2/ColabFold confidence from `*_scores.json` and optional `*_pae.json`.

    Parameters
    ----------
    scores_path:
        Path to `*_scores.json` containing pLDDT, pTM, ipTM.
    pae_path:
        Path to `*_pae.json` (optional). If None, PAE will be None.

    Returns
    -------
    ConfidenceRecord with plddt, pae, ptm, iptm.
    """
    scores_path = Path(scores_path)
    with open(scores_path, "r", encoding="utf-8") as f:
        scores = json.load(f)

    plddt = np.array(scores.get("plddt", []), dtype=float)
    ptm = scores.get("ptm")
    iptm = scores.get("iptm")

    pae = None
    if pae_path:
        pae_path = Path(pae_path)
        if pae_path.exists():
            with open(pae_path, "r", encoding="utf-8") as f:
                pae_data = json.load(f)
            # ColabFold PAE format: list[list[float]]
            pae = np.array(pae_data.get("pae", []), dtype=float)

    # Minimal chain mapping: treat as single chain unless we parse structure
    chain_to_residue_indices = {"A": list(range(len(plddt)))}

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=ptm,
        iptm=iptm,
        model_name=scores_path.stem,
        chain_to_residue_indices=chain_to_residue_indices,
        metadata={"source": "AlphaFold2/ColabFold"},
    )
