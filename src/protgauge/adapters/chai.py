"""Chai-1 adapter.

Supports both JSON and real Chai-1 ``.npz`` confidence files
(e.g. ``scores.model_idx_0.npz`` containing ``aggregate_score``, ``ptm``,
``iptm``, ``per_chain_ptm``, and optional ``plddt`` / ``pae``).

License: Adapter code MIT; Chai-1 see upstream license.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def _scalar_or_none(arr: np.ndarray | None) -> float | None:
    if arr is None:
        return None
    a = np.asarray(arr, dtype=float)
    if a.size == 0:
        return None
    return float(a.reshape(-1)[0])


def load_chai_confidence(json_path: str | Path) -> ConfidenceRecord:
    """Load Chai-1 confidence from a ``.json`` or ``.npz`` file."""
    path = Path(json_path)

    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as npz:
            files = set(npz.files)
            plddt = (
                np.asarray(npz["plddt"], dtype=float)
                if "plddt" in files
                else np.asarray([], dtype=float)
            )
            pae = np.asarray(npz["pae"], dtype=float) if "pae" in files else None
            ptm = _scalar_or_none(npz["ptm"]) if "ptm" in files else None
            iptm = _scalar_or_none(npz["iptm"]) if "iptm" in files else None
            meta: dict = {"source": "Chai-1"}
            if "aggregate_score" in files:
                meta["aggregate_score"] = _scalar_or_none(npz["aggregate_score"])
            if "per_chain_ptm" in files:
                meta["per_chain_ptm"] = np.asarray(npz["per_chain_ptm"], dtype=float).tolist()
        return ConfidenceRecord(
            plddt=plddt,
            pae=pae,
            ptm=ptm,
            iptm=iptm,
            model_name=path.stem,
            chain_to_residue_indices={"A": list(range(len(plddt)))},
            metadata=meta,
        )

    with open(path, encoding="utf-8") as f:
        data = json.load(f)

    plddt = np.asarray(data.get("plddt", []), dtype=float)
    ptm = data.get("ptm")
    iptm = data.get("iptm")
    pae = (
        np.asarray(data["pae"], dtype=float)
        if "pae" in data and data["pae"] is not None
        else None
    )

    chain_map = {"A": list(range(len(plddt)))}
    if "chains" in data and isinstance(data["chains"], list):
        chain_map = {
            str(ch["id"]): list(ch.get("indices", range(len(plddt))))
            for ch in data["chains"]
            if isinstance(ch, dict) and "id" in ch
        }

    meta = {"source": "Chai-1"}
    if "aggregate_score" in data and data["aggregate_score"] is not None:
        meta["aggregate_score"] = data["aggregate_score"]

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=float(ptm) if ptm is not None else None,
        iptm=float(iptm) if iptm is not None else None,
        model_name=path.stem,
        chain_to_residue_indices=chain_map,
        metadata=meta,
    )
