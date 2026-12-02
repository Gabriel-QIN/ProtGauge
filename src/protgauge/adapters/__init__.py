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


from protgauge.adapters.alphafold2 import load_colabfold_confidence  # noqa: E402
from protgauge.adapters.alphafold3 import load_alphafold3_confidence  # noqa: E402
from protgauge.adapters.boltz import load_boltz_confidence  # noqa: E402
from protgauge.adapters.chai import load_chai_confidence  # noqa: E402
from protgauge.adapters.protenix import load_protenix_confidence  # noqa: E402

__all__ = [
    "ConfidenceRecord",
    "load_colabfold_confidence",
    "load_alphafold3_confidence",
    "load_boltz_confidence",
    "load_chai_confidence",
    "load_protenix_confidence",
]
