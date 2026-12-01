"""Adapters for structure-prediction tool outputs.

Adapters parse model-specific files (confidence JSON, structure mmCIF/PDB)
and produce a standardized `ConfidenceRecord` for use in metrics.
"""
from __future__ import annotations

from dataclasses import dataclass, field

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
