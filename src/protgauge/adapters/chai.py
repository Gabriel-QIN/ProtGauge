"""Chai-1 adapter.

Parses Chai-1 confidence outputs.
License: Adapter code MIT; Chai-1 see upstream license.
See THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def load_chai_confidence(json_path: str | Path) -> ConfidenceRecord:
    """
    Load Chai-1 confidence from JSON output.

    Parameters
    ----------
    json_path:
        Path to Chai confidence JSON.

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
    if "chains" in data:
        chain_map = {
            ch["id"]: ch.get("indices", list(range(len(plddt))))
            for ch in data["chains"]
        }

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=ptm,
        iptm=iptm,
        model_name=json_path.stem,
        chain_to_residue_indices=chain_map,
        metadata={"source": "Chai-1"},
    )
