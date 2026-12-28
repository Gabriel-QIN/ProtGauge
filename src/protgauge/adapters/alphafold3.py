"""AlphaFold3 adapter.

Supports real AlphaFold3 split outputs (``*_confidences.json`` containing
``atom_plddts``, ``atom_chain_ids``, ``atom_res_ids``, ``pae``,
``token_chain_ids`` plus companion ``*_summary_confidences.json`` containing
``ptm``, ``iptm``, ``ranking_score``, ``chain_pair_iptm``,
``fraction_disordered``), as well as legacy single ``full_data_*.json`` files.

License: Adapter code MIT; upstream AlphaFold3 CC BY-NC-SA 4.0 (non-commercial).
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from protgauge.adapters import ConfidenceRecord


def _aggregate_atom_plddts(
    atom_plddts: list[float],
    atom_chain_ids: list[str] | None,
    atom_res_ids: list[int] | None,
) -> tuple[np.ndarray, dict[str, list[int]]]:
    """Aggregate per-atom pLDDT to per-residue means using chain/residue IDs."""
    if not atom_chain_ids or not atom_res_ids:
        arr = np.asarray(atom_plddts, dtype=float)
        return arr, {"A": list(range(len(arr)))}

    n = min(len(atom_plddts), len(atom_chain_ids), len(atom_res_ids))
    grouped: dict[tuple[str, int], list[float]] = defaultdict(list)
    order: list[tuple[str, int]] = []
    for i in range(n):
        key = (str(atom_chain_ids[i]), int(atom_res_ids[i]))
        if key not in grouped:
            order.append(key)
        grouped[key].append(float(atom_plddts[i]))

    res_plddts = np.asarray([np.mean(grouped[k]) for k in order], dtype=float)
    chain_map: dict[str, list[int]] = defaultdict(list)
    for idx, (cid, _res_id) in enumerate(order):
        chain_map[cid].append(idx)
    return res_plddts, dict(chain_map)


def _find_companion(path: Path) -> Path | None:
    name = path.name
    if name.endswith("_confidences.json") and not name.endswith("_summary_confidences.json"):
        cand = path.with_name(name.replace("_confidences.json", "_summary_confidences.json"))
        if cand.is_file():
            return cand
    elif name.endswith("_summary_confidences.json"):
        cand = path.with_name(name.replace("_summary_confidences.json", "_confidences.json"))
        if cand.is_file():
            return cand
    return None


def load_alphafold3_confidence(
    json_path: str | Path,
    summary_path: str | Path | None = None,
) -> ConfidenceRecord:
    """Load AlphaFold3 confidence from ``*_confidences.json``, ``*_summary_confidences.json``, or ``full_data_*.json``."""
    path = Path(json_path)
    with open(path, encoding="utf-8") as f:
        primary = json.load(f)

    data: dict = {}
    summary: dict = {}
    if path.name.endswith("_summary_confidences.json"):
        summary = primary
        comp = _find_companion(path)
        if comp is not None:
            with open(comp, encoding="utf-8") as cf:
                data = json.load(cf)
    else:
        data = primary
        sp = Path(summary_path) if summary_path is not None else _find_companion(path)
        if sp is not None and sp.is_file():
            with open(sp, encoding="utf-8") as sf:
                summary = json.load(sf)

    # Prefer per-atom pLDDT aggregated to residue level when chain/res IDs exist
    atom_plddts = data.get("atom_plddts")
    if atom_plddts is not None:
        plddt, chain_map = _aggregate_atom_plddts(
            atom_plddts,
            data.get("atom_chain_ids"),
            data.get("atom_res_ids"),
        )
    else:
        plddt = np.asarray(data.get("plddt", []), dtype=float)
        chain_map = {"A": list(range(len(plddt)))}

    # Override chain_map from token_chain_ids or legacy chains list if present
    token_chains = data.get("token_chain_ids")
    if token_chains:
        tmap: dict[str, list[int]] = defaultdict(list)
        for idx, cid in enumerate(token_chains):
            tmap[str(cid)].append(idx)
        chain_map = dict(tmap)
    elif "chains" in data and isinstance(data["chains"], list):
        chain_map = {
            str(ch["id"]): list(ch.get("residue_index", range(len(plddt))))
            for ch in data["chains"]
            if isinstance(ch, dict) and "id" in ch
        }

    pae = (
        np.asarray(data["pae"], dtype=float)
        if "pae" in data and data["pae"] is not None
        else None
    )

    ptm = summary.get("ptm", data.get("ptm"))
    iptm = summary.get("iptm", data.get("iptm"))
    meta: dict = {"source": "AlphaFold3"}
    for key in ("ranking_score", "chain_pair_iptm", "fraction_disordered", "has_clash"):
        val = summary.get(key, data.get(key))
        if val is not None:
            meta[key] = val

    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=float(ptm) if ptm is not None else None,
        iptm=float(iptm) if iptm is not None else None,
        model_name=path.stem,
        chain_to_residue_indices=chain_map,
        metadata=meta,
    )
