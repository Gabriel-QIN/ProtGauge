"""Adapters for structure-prediction tool outputs.

Adapters parse model-specific files (confidence JSON/NPZ, structure mmCIF/PDB)
and produce a standardized ``ConfidenceRecord`` for use in metrics.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


@dataclass
class ConfidenceRecord:
    """Unified confidence record from any structure-prediction tool.

    Fields
    ------
    plddt:
        Per-residue pLDDT scores (length = number of residues).
    pae:
        Predicted aligned error matrix (N×N), or None if unavailable.
    ptm:
        Predicted TM-score, or None.
    iptm:
        Interface predicted TM-score, or None.
    model_name:
        Model identifier (e.g., "model_1_multimer_v3_pred_0").
    chain_to_residue_indices:
        Mapping from chain ID to list of residue indices in the pLDDT/PAE arrays.
    metadata:
        Additional tool-specific fields.
    """

    plddt: np.ndarray
    pae: np.ndarray | None = None
    ptm: float | None = None
    iptm: float | None = None
    model_name: str = ""
    chain_to_residue_indices: dict[str, list[int]] = field(default_factory=dict)
    metadata: dict = field(default_factory=dict)


from protgauge.adapters.alphafold2 import load_colabfold_confidence  # noqa: E402
from protgauge.adapters.alphafold3 import load_alphafold3_confidence  # noqa: E402
from protgauge.adapters.boltz import load_boltz_confidence  # noqa: E402
from protgauge.adapters.chai import load_chai_confidence  # noqa: E402
from protgauge.adapters.esmfold import load_esmfold_confidence  # noqa: E402
from protgauge.adapters.protenix import load_protenix_confidence  # noqa: E402


def auto_load_confidence(
    json_path: str | Path,
    pae_path: str | Path | None = None,
) -> ConfidenceRecord:
    """Auto-detect structure-prediction tool format (JSON, NPZ, PDB/mmCIF) and load a ConfidenceRecord."""
    path = Path(json_path)
    name_lower = path.name.lower()
    suffix = path.suffix.lower()

    if suffix in {".pdb", ".ent", ".cif", ".mmcif"}:
        return load_esmfold_confidence(path)

    if suffix == ".npz":
        if (
            "boltz" in name_lower
            or name_lower.startswith("plddt_")
            or name_lower.startswith("pae_")
        ):
            return load_boltz_confidence(path)
        return load_chai_confidence(path)

    with open(path, encoding="utf-8") as f:
        data = json.load(f)

    if isinstance(data, dict):
        if (
            "atom_plddts" in data
            or "token_chain_ids" in data
            or "summary_confidences" in data
            or name_lower.endswith("_summary_confidences.json")
            or name_lower.endswith("_confidences.json")
        ):
            rec = load_alphafold3_confidence(path)
            if pae_path and rec.pae is None:
                p = Path(pae_path)
                if p.exists():
                    if p.suffix.lower() == ".npz":
                        with np.load(p, allow_pickle=False) as npz:
                            key = "pae" if "pae" in npz.files else npz.files[0]
                            rec.pae = np.asarray(npz[key], dtype=float)
                    else:
                        with open(p, encoding="utf-8") as pf:
                            pae_data = json.load(pf)
                        if isinstance(pae_data, dict) and "pae" in pae_data:
                            rec.pae = np.asarray(pae_data["pae"], dtype=float)
            return rec
        if (
            "chain_indices" in data
            or "confidence_score" in data
            or "complex_plddt" in data
            or "pair_chains_iptm" in data
            or "boltz" in name_lower
        ):
            return load_boltz_confidence(path, pae_path=pae_path)
        if "chain_mapping" in data or "protenix" in name_lower:
            return load_protenix_confidence(path)
        if "chai" in name_lower or (
            isinstance(data.get("chains"), list)
            and data["chains"]
            and isinstance(data["chains"][0], dict)
            and "indices" in data["chains"][0]
        ):
            return load_chai_confidence(path)
        if name_lower.endswith("_scores.json") or "plddt" in data or pae_path is not None:
            return load_colabfold_confidence(path, pae_path=pae_path)

    # Generic fallback
    plddt_raw = data.get("plddt", []) if isinstance(data, dict) else []
    plddt = np.asarray(plddt_raw, dtype=float)
    pae_raw = data.get("pae") if isinstance(data, dict) else None
    pae = np.asarray(pae_raw, dtype=float) if pae_raw is not None else None
    if pae is None and pae_path:
        p = Path(pae_path)
        if p.exists():
            with open(p, encoding="utf-8") as pf:
                pae_data = json.load(pf)
            if isinstance(pae_data, dict) and "pae" in pae_data:
                pae = np.asarray(pae_data["pae"], dtype=float)
            elif isinstance(pae_data, list):
                pae = np.asarray(pae_data, dtype=float)
    return ConfidenceRecord(
        plddt=plddt,
        pae=pae,
        ptm=data.get("ptm") if isinstance(data, dict) else None,
        iptm=data.get("iptm") if isinstance(data, dict) else None,
        model_name=path.stem,
        chain_to_residue_indices={"A": list(range(len(plddt)))},
        metadata={"source": "generic"},
    )


def find_confidence_for_structure(
    structure_path: str | Path,
    confidence_dir: str | Path | None = None,
) -> tuple[Path | None, Path | None]:
    """Locate matching confidence JSON/NPZ and optional PAE JSON/NPZ for a structure file.

    Searches ``confidence_dir`` (if provided) and the structure's parent directory.
    Returns ``(confidence_path, pae_path)`` where either may be ``None``.
    """
    sp = Path(structure_path)
    stem = sp.stem
    search_dirs: list[Path] = []
    if confidence_dir is not None:
        search_dirs.append(Path(confidence_dir))
    if sp.parent not in search_dirs:
        search_dirs.append(sp.parent)

    conf_candidates = [
        f"{stem}_scores.json",
        f"full_data_{stem}.json",
        f"{stem}_confidences.json",
        f"{stem}_summary_confidences.json",
        f"{stem}_confidence.json",
        f"confidence_{stem}.json",
        f"{stem}.json",
        f"scores.{stem}.npz",
        f"{stem}.npz",
    ]
    pae_candidates = [
        f"{stem}_pae.json",
        f"pae_{stem}.json",
        f"pae_{stem}.npz",
        f"{stem}_pae.npz",
    ]

    if "_unrelaxed_" in stem:
        alt = stem.replace("_unrelaxed_", "_scores_")
        conf_candidates.append(f"{alt}.json")
        pae_candidates.append(f"{stem.replace('_unrelaxed_', '_predicted_aligned_error_')}.json")
    elif "_relaxed_" in stem:
        alt = stem.replace("_relaxed_", "_scores_")
        conf_candidates.append(f"{alt}.json")
        pae_candidates.append(f"{stem.replace('_relaxed_', '_predicted_aligned_error_')}.json")

    found_conf: Path | None = None
    found_pae: Path | None = None
    for d in search_dirs:
        if not d.is_dir():
            continue
        if found_conf is None:
            for name in conf_candidates:
                cand = d / name
                if cand.is_file():
                    found_conf = cand
                    break
        if found_conf is None:
            # Handle Chai-1 scores.model_idx_*.npz naming
            npz_matches = sorted(d.glob("scores.model_idx_*.npz"))
            if len(npz_matches) == 1:
                found_conf = npz_matches[0]
        if found_pae is None:
            for name in pae_candidates:
                cand = d / name
                if cand.is_file():
                    found_pae = cand
                    break
        if found_conf is not None and found_pae is not None:
            break

    return found_conf, found_pae


__all__ = [
    "ConfidenceRecord",
    "load_colabfold_confidence",
    "load_alphafold3_confidence",
    "load_boltz_confidence",
    "load_chai_confidence",
    "load_esmfold_confidence",
    "load_protenix_confidence",
    "auto_load_confidence",
    "find_confidence_for_structure",
]
