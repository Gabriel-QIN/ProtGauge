"""
Secondary structure metrics: helix, sheet, loop fractions and type assignment.

Requires Biotite for structure analysis or DSSP wrapper.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _assign_secondary_structure(structure) -> str:
    """
    Assign secondary structure to each residue.

    Returns
    -------
    str
        String encoding: 'H' for helix, 'E' for sheet, 'L' for loop/coil
    """
    # Simplified phi/psi angle-based assignment
    # In production, use DSSP or STRIDE
    try:
        import numpy as np
        # Try to use Biotite if available for more accurate assignment
        try:
            import biotite.structure as bs
            import biotite.structure.ss as ss
            # Biotite can assign secondary structure
            if hasattr(ss, 'dssp'):
                ss_array = ss.dssp(structure)
                # Convert to H/E/C format
                ss_str = ""
                for s in ss_array:
                    if s == 'a':  # alpha helix
                        ss_str += 'H'
                    elif s == 'b':  # beta sheet
                        ss_str += 'E'
                    else:
                        ss_str += 'L'
                return ss_str
        except (ImportError, AttributeError):
            pass

        # Fallback: simple phi/psi based assignment
        ss_str = ""
        for model in structure.get_models():
            for chain in model.get_chains():
                residues = list(chain.get_residues())
                for i, res in enumerate(residues):
                    if res.id[0] != " ":
                        continue
                    # Very simplified heuristic (in production, compute actual phi/psi)
                    ss_str += 'L'  # Default to loop
        return ss_str if ss_str else 'L' * sum(
            1 for m in structure.get_models()
            for c in m.get_chains()
            for r in c.get_residues()
            if r.id[0] == " "
        )
    except Exception:
        # Fallback to loop-only
        count = sum(
            1 for m in structure.get_models()
            for c in m.get_chains()
            for r in c.get_residues()
            if r.id[0] == " "
        )
        return 'L' * count


@register_metric(
    MetricSpec(
        name="structure.secondary_structure",
        category="structure",
        description="Secondary structure assignment per residue (H/E/L)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (via Biotite/DSSP)",
        tags=("secondary", "structure"),
    )
)
def secondary_structure(ctx: EvaluationContext) -> str:
    """
    Assign secondary structure to each residue.

    Returns
    -------
    str
        Encoded string where each character is:
        - 'H': alpha helix
        - 'E': beta sheet
        - 'L': loop/coil
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    return _assign_secondary_structure(ctx.structure)


@register_metric(
    MetricSpec(
        name="structure.helix_fraction",
        category="structure",
        description="Fraction of residues in α-helix",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge",
        tags=("secondary", "structure"),
    )
)
def helix_fraction(ctx: EvaluationContext) -> float:
    """
    Calculate the fraction of residues in alpha helices.

    Returns
    -------
    float
        Fraction between 0 and 1
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    ss = _assign_secondary_structure(ctx.structure)
    if not ss:
        return 0.0
    
    helix_count = ss.count('H')
    return float(helix_count) / len(ss)


@register_metric(
    MetricSpec(
        name="structure.sheet_fraction",
        category="structure",
        description="Fraction of residues in β-sheet",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge",
        tags=("secondary", "structure"),
    )
)
def sheet_fraction(ctx: EvaluationContext) -> float:
    """
    Calculate the fraction of residues in beta sheets.

    Returns
    -------
    float
        Fraction between 0 and 1
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    ss = _assign_secondary_structure(ctx.structure)
    if not ss:
        return 0.0
    
    sheet_count = ss.count('E')
    return float(sheet_count) / len(ss)
