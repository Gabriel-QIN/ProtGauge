"""Catalytic / active-site geometry metrics.

Ported from: RFdiffusion2 functional-atom analysis and PXDesignBench.
License: BSD-3-Clause (RFdiffusion2); Apache-2.0 (PXDesignBench).
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _extract_residue_atoms(
    structure,
    residue_ids: Sequence[tuple[str, int]],
    atom_names: Sequence[str] | None = None,
) -> np.ndarray:
    """
    Extract atom coordinates for specified (chain, resseq) pairs.

    Parameters
    ----------
    residue_ids:
        List of (chain_id, residue_sequence_number) pairs.
    atom_names:
        If given, only these atom names are returned (e.g. ["CA", "CB"]).
        If None, all heavy atoms are returned.
    """
    coords: list[np.ndarray] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                cid = chain.id
                rseq = residue.id[1]
                if (cid, rseq) not in residue_ids:
                    continue
                for atom in residue:
                    if atom.element and atom.element.upper() == "H":
                        continue
                    if atom_names and atom.name not in atom_names:
                        continue
                    coords.append(atom.get_vector().get_array())
    return np.array(coords)


@register_metric(
    MetricSpec(
        name="catalysis.active_site_rmsd",
        category="catalysis",
        description=(
            "RMSD of catalytic residue heavy atoms vs reference active site. "
            "Requires ctx.motif to carry residue_ids (list of (chain, resseq) tuples)."
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="RFdiffusion2 / PXDesignBench",
    )
)
def active_site_rmsd(ctx: EvaluationContext) -> float:
    """RMSD of catalytic residue atoms between predicted and reference structure."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")

    residue_ids: list[tuple[str, int]] = getattr(ctx.motif, "residue_ids", None)
    if not residue_ids:
        raise MissingInputError("motif.residue_ids")

    atom_names: list[str] | None = getattr(ctx.motif, "atom_names", None)

    pred_coords = _extract_residue_atoms(ctx.structure, residue_ids, atom_names)
    ref_coords = _extract_residue_atoms(ctx.reference, residue_ids, atom_names)

    if len(pred_coords) == 0 or len(ref_coords) == 0:
        raise MissingInputError("catalytic atoms not found in structure or reference")

    n = min(len(pred_coords), len(ref_coords))
    rmsd = float(np.sqrt(np.mean(np.sum((pred_coords[:n] - ref_coords[:n]) ** 2, axis=1))))
    return rmsd


@register_metric(
    MetricSpec(
        name="catalysis.active_site_tm",
        category="catalysis",
        description="TM-score computed over catalytic residue Cα atoms vs reference",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="RFdiffusion2 / PXDesignBench",
    )
)
def active_site_tm(ctx: EvaluationContext) -> float:
    """TM-score over catalytic Cα atoms."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")

    residue_ids: list[tuple[str, int]] = getattr(ctx.motif, "residue_ids", None)
    if not residue_ids:
        raise MissingInputError("motif.residue_ids")

    pred_coords = _extract_residue_atoms(ctx.structure, residue_ids, ["CA"])
    ref_coords = _extract_residue_atoms(ctx.reference, residue_ids, ["CA"])

    if len(pred_coords) == 0 or len(ref_coords) == 0:
        raise MissingInputError("catalytic Cα atoms not found")

    from protgauge.geometry.alignment import tm_score as _tm

    return _tm(pred_coords, ref_coords)
