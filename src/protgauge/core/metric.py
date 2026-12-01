"""
MetricSpec and MetricFn type definitions.
Frozen dataclass carries all metadata; callable stores the implementation.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Literal

# Allowed direction values
Direction = Literal["higher_better", "lower_better", "none"]
# Allowed scope values: sample=per-design, residue=per-residue, pair=residue-pair, atom=per-atom
Scope = Literal["sample", "residue", "pair", "atom", "chain", "interface", "ligand"]


@dataclass(frozen=True)
class MetricSpec:
    """
    Immutable descriptor for a single ProtGauge metric.

    Attributes
    ----------
    name        : Dot-separated identifier, e.g. ``confidence.iptm``.
    category    : Top-level category matching a ``metrics/`` sub-package
                  (e.g. ``confidence``, ``structure``, ``interface``).
    description : Human-readable one-liner.
    version     : Semver string; bump when algorithm or defaults change.
    unit        : Physical unit or empty string when dimensionless.
    direction   : ``higher_better`` | ``lower_better`` | ``none``.
    requires    : Tuple of EvaluationContext field names that must not be None.
    scope       : Granularity of output (see ``Scope``).
    source      : Attribution string (repo name / DOI / library).
    tags        : Optional free-form labels for filtering.
    """

    name: str
    category: str
    description: str
    version: str
    unit: str
    direction: Direction
    requires: tuple[str, ...]
    scope: Scope
    source: str
    tags: tuple[str, ...] = ()

    # ------------------------------------------------------------------
    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("MetricSpec.name must not be empty")
        if "." not in self.name:
            raise ValueError(
                f"MetricSpec.name must be dot-separated (category.metric), got {self.name!r}"
            )
        if self.direction not in ("higher_better", "lower_better", "none"):
            raise ValueError(f"Invalid direction: {self.direction!r}")

    # ------------------------------------------------------------------
    @property
    def qualified_name(self) -> str:
        return f"{self.name}@{self.version}"

    def __str__(self) -> str:  # noqa: D105
        return self.name
