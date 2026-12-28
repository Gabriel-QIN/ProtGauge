"""
Secondary structure metrics: per-residue assignment plus helix/sheet/loop fractions.

Assignment is computed from backbone phi/psi dihedrals via Biopython
(``Bio.PDB.Polypeptide.PPBuilder``) and classified with Ramachandran regions,
followed by a DSSP-style minimum-run filter.  This is a simplified assignment,
not DSSP: it uses backbone torsions only and ignores hydrogen bonding.

Public helper
-------------
``assign_secondary_structure(structure) -> str`` returns the H/E/L string for
callers that want the raw assignment rather than a metric record.
"""

from __future__ import annotations

import math

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

__all__ = [
    "assign_secondary_structure",
    "secondary_structure",
    "helix_fraction",
    "sheet_fraction",
    "loop_fraction",
]

# Numeric encoding used by the ``structure.secondary_structure`` metric so that
# every MetricResult.value stays a float (the flat-row contract in
# protgauge.core.result).  The letter form is available via
# assign_secondary_structure().
SS_CODES: dict[str, float] = {"L": 0.0, "H": 1.0, "E": 2.0}

# Minimum consecutive run length for a segment to be kept, mirroring the
# DSSP convention that an isolated helical/extended residue is not a segment.
_MIN_RUN = {"H": 4, "E": 2}

_CACHE_KEY = "structure.secondary_structure.assignment"


def _classify(phi: float | None, psi: float | None) -> str:
    """
    Classify one residue from its backbone dihedrals.

    ``phi``/``psi`` are radians, matching ``Polypeptide.get_phi_psi_list()``;
    they are converted to degrees here.  Terminal residues have an undefined
    phi or psi and are reported as loop.
    """
    if phi is None or psi is None:
        return "L"
    phi = math.degrees(phi)
    psi = math.degrees(psi)
    # Right-handed alpha-helix region (ideal phi/psi ≈ -57 / -47).
    if -100.0 <= phi <= -30.0 and -80.0 <= psi <= -5.0:
        return "H"
    # Beta / extended region (ideal phi/psi ≈ -120 / +130), including the
    # wrap-around below -170 deg.
    if -180.0 <= phi <= -45.0 and (90.0 <= psi <= 180.0 or psi <= -170.0):
        return "E"
    return "L"


def _filter_short_runs(codes: list[str]) -> list[str]:
    """Demote H/E runs shorter than the DSSP-style minimum to loop."""
    out = list(codes)
    start = 0
    n = len(out)
    while start < n:
        end = start
        while end + 1 < n and out[end + 1] == out[start]:
            end += 1
        label = out[start]
        if label in _MIN_RUN and (end - start + 1) < _MIN_RUN[label]:
            for i in range(start, end + 1):
                out[i] = "L"
        start = end + 1
    return out


def _residue_label(residue) -> str:
    """Stable ``chain:resseq[icode]`` label for entity_id."""
    chain_id = residue.get_parent().id
    _, resseq, icode = residue.id
    return f"{chain_id}:{resseq}{icode.strip()}"


def _assign_with_labels(structure) -> tuple[list[str], list[str]]:
    """
    Assign secondary structure for the first model of ``structure``.

    Returns
    -------
    (labels, codes)
        ``labels`` are ``chain:resseq`` strings, ``codes`` are 'H'/'E'/'L'.

    Raises
    ------
    DependencyNotInstalledError
        Biopython is not available.
    TypeError
        ``structure`` is not a Bio.PDB structure/model.
    ValueError
        No standard amino-acid residues were found.
    """
    try:
        from Bio.PDB.Polypeptide import PPBuilder
    except ImportError:
        raise DependencyNotInstalledError("biopython", extra="bio") from None

    if hasattr(structure, "get_models"):
        model = next(structure.get_models(), None)
        if model is None:
            raise ValueError("structure contains no models")
    elif hasattr(structure, "get_chains"):
        model = structure
    else:
        raise TypeError(
            "secondary structure assignment requires a Bio.PDB Structure or "
            f"Model, got {type(structure).__name__}"
        )

    labels: list[str] = []
    codes: list[str] = []
    for peptide in PPBuilder().build_peptides(model):
        torsions = peptide.get_phi_psi_list()
        segment = [_classify(phi, psi) for phi, psi in torsions]
        segment = _filter_short_runs(segment)
        for residue, code in zip(peptide, segment):
            labels.append(_residue_label(residue))
            codes.append(code)

    if not codes:
        raise ValueError(
            "no standard amino-acid residues with backbone atoms were found; "
            "secondary structure cannot be assigned"
        )
    return labels, codes


def _cached_assignment(ctx: EvaluationContext) -> tuple[list[str], list[str]]:
    """Assign once per context; helix/sheet/loop fractions reuse the result."""
    cached = ctx.cache_get(_CACHE_KEY)
    if cached is not None:
        return cached
    assignment = _assign_with_labels(ctx.structure)
    ctx.cache_set(_CACHE_KEY, assignment)
    return assignment


def assign_secondary_structure(structure) -> str:
    """
    Return the per-residue secondary structure string ('H', 'E' or 'L').

    This is the public, non-metric entry point; the string is not a
    MetricResult value because MetricResult.value is numeric by contract.
    """
    _, codes = _assign_with_labels(structure)
    return "".join(codes)


@register_metric(
    MetricSpec(
        name="structure.secondary_structure",
        category="structure",
        description=(
            "Per-residue secondary structure code (0=loop, 1=helix, 2=sheet); "
            "use assign_secondary_structure() for the H/E/L string"
        ),
        version="2.0.0",
        unit="code",
        direction="none",
        requires=("structure",),
        scope="residue",
        source="ProtGauge (phi/psi Ramachandran assignment via Biopython)",
        tags=("secondary", "structure"),
    )
)
def secondary_structure(ctx: EvaluationContext) -> dict[str, float]:
    """
    Per-residue secondary structure, keyed by ``chain:resseq``.

    Returns
    -------
    dict[str, float]
        One entry per residue; values follow ``SS_CODES``
        (0.0 loop, 1.0 helix, 2.0 sheet).
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    labels, codes = _cached_assignment(ctx)
    return {label: SS_CODES[code] for label, code in zip(labels, codes)}


def _fraction(ctx: EvaluationContext, code: str) -> float:
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    _, codes = _cached_assignment(ctx)
    return float(codes.count(code)) / len(codes)


@register_metric(
    MetricSpec(
        name="structure.helix_fraction",
        category="structure",
        description="Fraction of residues in α-helix",
        version="2.0.0",
        unit="fraction",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (phi/psi Ramachandran assignment via Biopython)",
        tags=("secondary", "structure"),
    )
)
def helix_fraction(ctx: EvaluationContext) -> float:
    """Fraction of assigned residues in alpha-helix, between 0 and 1."""
    return _fraction(ctx, "H")


@register_metric(
    MetricSpec(
        name="structure.sheet_fraction",
        category="structure",
        description="Fraction of residues in β-sheet",
        version="2.0.0",
        unit="fraction",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (phi/psi Ramachandran assignment via Biopython)",
        tags=("secondary", "structure"),
    )
)
def sheet_fraction(ctx: EvaluationContext) -> float:
    """Fraction of assigned residues in beta-sheet, between 0 and 1."""
    return _fraction(ctx, "E")


@register_metric(
    MetricSpec(
        name="structure.loop_fraction",
        category="structure",
        description="Fraction of residues in loop / coil",
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (phi/psi Ramachandran assignment via Biopython)",
        tags=("secondary", "structure"),
    )
)
def loop_fraction(ctx: EvaluationContext) -> float:
    """Fraction of assigned residues in loop/coil, between 0 and 1."""
    return _fraction(ctx, "L")
