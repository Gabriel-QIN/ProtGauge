"""
Ligand pocket RMSD (PXMeter / posebusters-style).

Computes RMSD of ligand heavy atoms after superposing the binding pocket.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose


@register_metric(
    MetricSpec(
        name="ligand.pocket_rmsd",
        category="ligand",
        description="Ligand RMSD after pocket superposition",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("ligand", "reference"),
        scope="ligand",
        source="PXMeter / ProtGauge",
        tags=("ligand",),
    )
)
def pocket_rmsd(ctx: EvaluationContext) -> float:
    """
    Align predicted ligand to reference ligand by matching heavy-atom order.

    ``ctx.ligand`` should be an RDKit Mol with a conformer (predicted pose).
    ``ctx.reference`` can hold the reference structure *or* the user may supply
    ``reference_ligand`` via ``ctx.metadata``.
    """
    try:
        from rdkit.Chem import AllChem
        mol_pred = ctx.ligand
        mol_ref  = ctx.metadata.get("reference_ligand", None)
        if mol_ref is None:
            raise ValueError("reference_ligand not in metadata")
        # Both mols must have a conformer
        conf_pred = mol_pred.GetConformer()
        conf_ref  = mol_ref.GetConformer()
        pred_coords = conf_pred.GetPositions()
        ref_coords  = conf_ref.GetPositions()
        if pred_coords.shape != ref_coords.shape:
            raise ValueError(
                f"Atom count mismatch: pred {len(pred_coords)}, ref {len(ref_coords)}"
            )
        return rmsd_after_superpose(pred_coords, ref_coords)
    except ImportError as exc:
        from protgauge.core.exceptions import DependencyNotInstalledError
        raise DependencyNotInstalledError("rdkit", "ligand") from exc
