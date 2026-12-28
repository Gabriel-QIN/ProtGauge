"""
Solvent-Accessible Surface Area (SASA) metrics.

Uses Biopython's built-in ``Bio.PDB.SASA.ShrakeRupley`` calculator
(``probe_radius=1.4`` Å, ``n_points=200``), avoiding extra optional
dependencies such as Biotite or FreeSASA.
"""

from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _compute_residue_sasa(structure) -> dict[str, float]:
    """Compute per-residue SASA using Biopython ShrakeRupley."""
    try:
        from Bio.PDB.SASA import ShrakeRupley
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", extra="bio") from exc

    if hasattr(structure, "get_models"):
        model = next(structure.get_models(), None)
        if model is None:
            return {}
    elif hasattr(structure, "get_chains"):
        model = structure
    else:
        raise TypeError(
            "SASA calculation requires a Bio.PDB Structure or Model, "
            f"got {type(structure).__name__}"
        )

    sr = ShrakeRupley(probe_radius=1.4, n_points=200)
    sr.compute(model, level="R")

    result: dict[str, float] = {}
    for chain in model.get_chains():
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            res_id = f"{chain.id}-{residue.id[1]}"
            result[res_id] = float(getattr(residue, "sasa", 0.0))
    return result


@register_metric(
    MetricSpec(
        name="structure.sasa_total",
        category="structure",
        description="Total solvent-accessible surface area",
        version="2.0.0",
        unit="Å²",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="Biopython Bio.PDB.SASA.ShrakeRupley",
        tags=("surface", "structure"),
    )
)
def sasa_total(ctx: EvaluationContext) -> float:
    """Calculate total SASA for the structure in Å²."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    cached_total = ctx.get_cached_sasa_total()
    if cached_total is not None:
        return cached_total

    per_res = _compute_residue_sasa(ctx.structure)
    total_sasa = float(sum(per_res.values()))
    ctx.cache_sasa(per_res)
    ctx.cache_sasa_per_residue(total_sasa)
    return total_sasa


@register_metric(
    MetricSpec(
        name="structure.sasa_per_residue",
        category="structure",
        description="Per-residue solvent-accessible surface area",
        version="2.0.0",
        unit="Å²",
        direction="higher_better",
        requires=("structure",),
        scope="residue",
        source="Biopython Bio.PDB.SASA.ShrakeRupley",
        tags=("surface", "structure"),
    )
)
def sasa_per_residue(ctx: EvaluationContext) -> dict[str, float]:
    """Calculate SASA for each standard residue in Å²."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    cached_data = ctx.get_cached_sasa()
    if cached_data is not None:
        residue_only = {k: v for k, v in cached_data.items() if k != "_total"}
        if residue_only:
            return residue_only

    result = _compute_residue_sasa(ctx.structure)
    total_sasa = float(sum(result.values()))
    ctx.cache_sasa(result)
    ctx.cache_sasa_per_residue(total_sasa)
    return result
