"""Boltz-1 adapter.

Parses Boltz-1 confidence outputs (similar to AF2 format).
License: Adapter code MIT; Boltz-1 MIT.
See THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def load_boltz_confidence(
    json_path: str | Path,
) -> ConfidenceRecord:
    """
    Load Boltz-1 confidence from JSON output.

    Boltz-1 typically outputs a JSON with pLDDT, PAE, pTM, ipTM in a structure
    similar to AlphaFold2/ColabFold.

    Parameters
    ----------
    json_path:
        Path to Boltz confidence JSON (e.g., `boltz_confidence.json`).

    Returns
    -------
    ConfidenceRecord.
    """
    json_path = Path(json_path)
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    plddt = np.array(data.get("plddt", []), dtype=float)
    ptm = data.get("ptm")
    iptm = data.get("iptm")

    pae = None
    if "pae" in data:
        pae = np.array(data["pae"], dtype=float)

    chain_map = {"A": list(range(len(plddt)))}
    if "chain_indices" in data:
        # hypothetical field
        chain_map = data["chain_indices"]

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=ptm,
        iptm=iptm,
        model_name=json_path.stem,
        chain_to_residue_indices=chain_map,
        metadata={"source": "Boltz-1"},
    )
