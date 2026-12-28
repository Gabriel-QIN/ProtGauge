"""Boltz-1 / Boltz-2 adapter.

Supports real Boltz confidence JSON files (``confidence_*.json`` with
``confidence_score``, ``complex_plddt``, ``ptm``, ``iptm``, ``chains_ptm``,
``pair_chains_iptm``) as well as companion or direct ``plddt_*.npz`` and
``pae_*.npz`` arrays.

License: Adapter code MIT; Boltz-1/2 MIT.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def _load_npz_array(path: Path, preferred_key: str) -> np.ndarray:
    with np.load(path, allow_pickle=False) as npz:
        if preferred_key in npz.files:
            return np.asarray(npz[preferred_key], dtype=float)
        if npz.files:
            return np.asarray(npz[npz.files[0]], dtype=float)
    return np.asarray([], dtype=float)


def _find_companion_npz(json_path: Path, prefix: str) -> Path | None:
    stem = json_path.stem
    candidates = []
    if stem.startswith("confidence_"):
        suffix = stem[len("confidence_") :]
        candidates.append(json_path.with_name(f"{prefix}_{suffix}.npz"))
    candidates.append(json_path.with_name(f"{prefix}_{stem}.npz"))
    candidates.append(json_path.with_name(f"{stem}_{prefix}.npz"))
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def load_boltz_confidence(
    json_path: str | Path,
    plddt_path: str | Path | None = None,
    pae_path: str | Path | None = None,
) -> ConfidenceRecord:
    """Load Boltz-1/2 confidence from JSON and/or ``.npz`` files."""
    path = Path(json_path)

    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as npz:
            plddt = (
                np.asarray(npz["plddt"], dtype=float)
                if "plddt" in npz.files
                else np.asarray([], dtype=float)
            )
            pae = np.asarray(npz["pae"], dtype=float) if "pae" in npz.files else None
            ptm = float(npz["ptm"]) if "ptm" in npz.files else None
            iptm = float(npz["iptm"]) if "iptm" in npz.files else None
        return ConfidenceRecord(
            plddt=plddt,
            pae=pae,
            ptm=ptm,
            iptm=iptm,
            model_name=path.stem,
            chain_to_residue_indices={"A": list(range(len(plddt)))},
            metadata={"source": "Boltz"},
        )

    with open(path, encoding="utf-8") as f:
        data = json.load(f)

    # Load pLDDT from explicit npz, companion npz, or inline JSON
    plddt_file = Path(plddt_path) if plddt_path is not None else _find_companion_npz(path, "plddt")
    if plddt_file is not None and plddt_file.is_file():
        plddt = _load_npz_array(plddt_file, "plddt")
    elif "plddt" in data:
        plddt = np.asarray(data["plddt"], dtype=float)
    elif "complex_plddt" in data and data["complex_plddt"] is not None:
        plddt = np.asarray([float(data["complex_plddt"])], dtype=float)
    else:
        plddt = np.asarray([], dtype=float)

    # Load PAE from explicit npz, companion npz, or inline JSON
    pae_file = Path(pae_path) if pae_path is not None else _find_companion_npz(path, "pae")
    if pae_file is not None and pae_file.is_file():
        pae = _load_npz_array(pae_file, "pae")
    elif "pae" in data and data["pae"] is not None:
        pae = np.asarray(data["pae"], dtype=float)
    else:
        pae = None

    ptm = data.get("ptm")
    iptm = data.get("iptm")

    chain_map = {"A": list(range(len(plddt)))}
    if "chain_indices" in data:
        chain_map = data["chain_indices"]

    meta: dict = {"source": "Boltz"}
    for key in ("confidence_score", "complex_plddt", "chains_ptm", "pair_chains_iptm"):
        if key in data and data[key] is not None:
            meta[key] = data[key]

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=float(ptm) if ptm is not None else None,
        iptm=float(iptm) if iptm is not None else None,
        model_name=path.stem,
        chain_to_residue_indices=chain_map,
        metadata=meta,
    )
