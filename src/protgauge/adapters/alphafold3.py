"""AlphaFold3 adapter.

Parses AlphaFold3 `full_data_*.json` confidence records.
License: Adapter code MIT; upstream AlphaFold3 CC BY-NC-SA 4.0 (non-commercial).
See THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def load_alphafold3_confidence(json_path: str | Path) -> ConfidenceRecord:
    """
    Load AlphaFold3 confidence from `full_data_*.json`.

    Parameters
    ----------
    json_path:
        Path to AlphaFold3 JSON output (e.g., `full_data_<jobname>_model_0.json`).

    Returns
    -------
    ConfidenceRecord with plddt, pae, ptm, iptm.
    """
    json_path = Path(json_path)
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    # AF3 structure: { "atom_plddts": [...], "pae": [[...]], "ptm": float, "iptm": float, ... }
    plddt = np.array(data.get("atom_plddts", []), dtype=float)
    pae = None
    if "pae" in data:
        pae = np.array(data["pae"], dtype=float)

    ptm = data.get("ptm")
    iptm = data.get("iptm")

    # AF3 may provide chain info; for now, default single-chain mapping
    chain_map = {"A": list(range(len(plddt)))}
    if "chains" in data:
        # Hypothetical: { "chains": [{"id": "A", "residue_index": [0, 1, 2, ...]}, ...] }
        chain_map = {
            ch["id"]: ch.get("residue_index", list(range(len(plddt))))
            for ch in data["chains"]
        }

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=ptm,
        iptm=iptm,
        model_name=json_path.stem,
        chain_to_residue_indices=chain_map,
        metadata={"source": "AlphaFold3"},
    )
