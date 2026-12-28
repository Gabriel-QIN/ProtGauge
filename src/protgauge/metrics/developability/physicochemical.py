"""
Developability-specific physicochemical sequence descriptors (D03).

Design note
-----------
Core descriptors that already exist under ``metrics/sequence/composition.py``
(length, molecular_weight, isoelectric_point, instability_index, gravy,
aromaticity, molar_extinction_coefficient — all backed by Biopython's
``ProteinAnalysis``) are intentionally **not** duplicated here. Use those
canonical metric IDs (``sequence.*``) directly in developability presets.

This module adds only the descriptors the handoff calls for that are not
already covered elsewhere:

- ``developability.net_charge_ph``   : pH-configurable net charge via
  Biopython's Henderson-Hasselbalch-based ``charge_at_pH`` (replaces the
  legacy hardcoded +1/-1/+0.1 heuristic in ``score.py``, which is kept
  unchanged for backward compatibility under its original metric name).
- ``developability.hydrophobic_fraction``
- ``developability.cysteine_fraction``
- ``developability.sequence_entropy``
- ``developability.low_complexity_fraction``

Amino-acid composition profile (per-residue-type fractions) is exposed as
``developability.amino_acid_composition`` with ``scope="residue"`` — the
value returned is the fraction for the residue type requested via
``parameters["residue"]`` (one scalar per call), following the same
"parameterized scalar metric" convention used elsewhere in ProtGauge for
per-category outputs (see ``confidence.per_residue_plddt`` style; here we
keep a single flat function and let the evaluator pass ``residue=`` through
``ctx.properties`` for batch enumeration — see docstring on the function).

Provenance
----------
- Charge model: Biopython ``Bio.SeqUtils.ProtParam.ProteinAnalysis.charge_at_pH``
  (pKa values from Bjellqvist et al., as implemented in Biopython; BSD-style
  Biopython License). https://github.com/biopython/biopython
- Hydrophobic residue set: Kyte & Doolittle (1982) positive-score residues
  (A, C, F, I, L, M, V, W; threshold > 0 on the KD scale, reported explicitly
  below so the exact set used is auditable).
- Shannon sequence entropy: standard information-theoretic definition over
  the 20-letter amino-acid composition, base-2 (bits).
- Low-complexity fraction: windowed Shannon-entropy rule (Wootton & Federhen
  1993 SEG-style local-complexity heuristic), window=12, threshold=2.0 bits
  (params documented and overridable; NOT the exact SEG algorithm, labelled
  as "entropy-window low-complexity heuristic" to avoid over-claiming parity
  with SEG).
"""

from __future__ import annotations

import math

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

# Kyte & Doolittle (1982) hydropathy scale; residues with a strictly positive
# score are classified "hydrophobic" for the purposes of this fraction.
_KD_SCALE = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}
_HYDROPHOBIC_RESIDUES = frozenset(aa for aa, score in _KD_SCALE.items() if score > 0)

_AA20 = "ACDEFGHIKLMNPQRSTVWY"


def _get_sequence(ctx: EvaluationContext) -> str:
    if ctx.sequence:
        return ctx.sequence
    raise MissingInputError("sequence")


def _protein_analysis(seq: str):
    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc
    return ProteinAnalysis(seq)


@register_metric(
    MetricSpec(
        name="developability.net_charge_ph",
        category="developability",
        description=(
            "Net charge at a configurable pH using Biopython's "
            "Henderson-Hasselbalch pKa model (Bjellqvist scale)"
        ),
        version="1.0.0",
        unit="e",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython ProtParam.charge_at_pH (Bjellqvist et al. pKa set)",
    )
)
def net_charge_ph(ctx: EvaluationContext, pH: float = 7.0) -> float:
    """Net charge at ``pH`` (default 7.0). Positional pKa model, not a heuristic."""
    seq = _get_sequence(ctx)
    return float(_protein_analysis(seq).charge_at_pH(pH))


@register_metric(
    MetricSpec(
        name="developability.hydrophobic_fraction",
        category="developability",
        description=(
            "Fraction of residues classified hydrophobic under the Kyte & "
            "Doolittle (1982) scale (score > 0: A,C,F,I,L,M,V,W)"
        ),
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Kyte & Doolittle (1982), J Mol Biol 157:105-132",
    )
)
def hydrophobic_fraction(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        raise MissingInputError("sequence")
    return sum(1 for aa in seq if aa in _HYDROPHOBIC_RESIDUES) / len(seq)


@register_metric(
    MetricSpec(
        name="developability.cysteine_fraction",
        category="developability",
        description="Fraction of residues that are cysteine",
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge",
    )
)
def cysteine_fraction(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        raise MissingInputError("sequence")
    return seq.count("C") / len(seq)


@register_metric(
    MetricSpec(
        name="developability.amino_acid_composition",
        category="developability",
        description=(
            "Fraction of a given amino acid in the sequence. The residue "
            "type is selected via the 'residue' parameter (one of the 20 "
            "standard one-letter codes); call once per residue of interest."
        ),
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge",
    )
)
def amino_acid_composition(ctx: EvaluationContext, residue: str = "A") -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        raise MissingInputError("sequence")
    residue = residue.upper()
    if residue not in _AA20:
        raise ValueError(f"Unknown residue code: {residue!r}; expected one of {_AA20}")
    return seq.count(residue) / len(seq)


@register_metric(
    MetricSpec(
        name="developability.sequence_entropy",
        category="developability",
        description="Shannon entropy (bits) of the 20-residue amino-acid composition",
        version="1.0.0",
        unit="bits",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Shannon (1948); standard composition-entropy definition",
    )
)
def sequence_entropy(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        raise MissingInputError("sequence")
    n = len(seq)
    counts: dict[str, int] = {}
    for aa in seq:
        counts[aa] = counts.get(aa, 0) + 1
    entropy = 0.0
    for c in counts.values():
        p = c / n
        entropy -= p * math.log2(p)
    return entropy


@register_metric(
    MetricSpec(
        name="developability.low_complexity_fraction",
        category="developability",
        description=(
            "Fraction of residues falling inside a local low-complexity "
            "window: a sliding window of size 12 (default) whose Shannon "
            "entropy is below 2.0 bits (default). This is an explicit "
            "entropy-window heuristic inspired by Wootton & Federhen "
            "(1993) SEG, NOT a reimplementation of SEG itself."
        ),
        version="1.0.0",
        unit="fraction",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Wootton & Federhen (1993) Comput Chem 17:149-163 (entropy-window heuristic, not SEG itself)",
    )
)
def low_complexity_fraction(
    ctx: EvaluationContext, window: int = 12, entropy_threshold: float = 2.0
) -> float:
    seq = _get_sequence(ctx).upper()
    n = len(seq)
    if n == 0:
        raise MissingInputError("sequence")
    if n < window:
        # Sequence shorter than one window: evaluate the whole sequence as a
        # single window rather than silently returning 0.
        window = n

    flagged = [False] * n
    for start in range(0, n - window + 1):
        sub = seq[start : start + window]
        counts: dict[str, int] = {}
        for aa in sub:
            counts[aa] = counts.get(aa, 0) + 1
        ent = 0.0
        for c in counts.values():
            p = c / window
            ent -= p * math.log2(p)
        if ent < entropy_threshold:
            for i in range(start, start + window):
                flagged[i] = True

    return sum(flagged) / n
