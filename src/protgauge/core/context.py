"""
EvaluationContext – the single input object passed to every metric function.

Design rules
------------
- All fields are optional except ``sample_id``.
- Expensive lazy properties (contact maps, distance matrices, etc.) are
  computed once on first access and cached via ``functools.cached_property``.
- Callers may inject pre-computed objects via ``properties`` dict to skip
  repeated work across metrics.
- ``metadata`` carries provenance strings (model version, run date, etc.)
  that are forwarded to MetricResult but not used by metric logic.
"""
from __future__ import annotations

import functools
from dataclasses import dataclass, field
from typing import Any


@dataclass
class EvaluationContext:
    """
    Unified input container for all ProtGauge metrics.

    Attributes
    ----------
    sample_id       : Unique string identifier for this design candidate.
    sequence        : Single-letter amino-acid string (chain A, or joined).
    sequences       : Per-chain sequences keyed by chain ID.
    structure       : Parsed structure object (Bio.PDB.Structure or gemmi.Structure).
    reference       : Reference / native structure (same type as ``structure``).
    confidence      : Parsed confidence data (ConfidenceRecord from an adapter).
    ligand          : Parsed ligand molecule (rdkit.Chem.Mol or similar).
    motif           : MotifSpec describing functional site constraints.
    target_chains   : Chain IDs belonging to the target / receptor.
    binder_chains   : Chain IDs belonging to the binder / designed chain(s).
    ligand_chains   : Chain IDs (or component IDs) for small-molecule ligands.
    task            : Optional task label (e.g. ``protein_binder``).
    properties      : Shared cache for pre-computed arrays / objects.
    metadata        : Free-form provenance strings forwarded to outputs.
    """

    sample_id: str
    sequence: str | None = None
    sequences: dict[str, str] = field(default_factory=dict)
    structure: Any = None
    reference: Any = None
    confidence: Any = None
    ligand: Any = None
    motif: Any = None
    target_chains: tuple[str, ...] = ()
    binder_chains: tuple[str, ...] = ()
    ligand_chains: tuple[str, ...] = ()
    task: str | None = None
    properties: dict[str, Any] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)

    # ------------------------------------------------------------------
    # Field-presence helpers used by metrics to build missing_input reports
    # ------------------------------------------------------------------
    def has(self, *field_names: str) -> bool:
        """Return True only if ALL named fields are not None / not empty."""
        for name in field_names:
            val = getattr(self, name, None)
            if val is None:
                return False
            # Empty string / empty container counts as missing
            if isinstance(val, (str, dict, list, tuple)) and len(val) == 0:
                return False
        return True

    def missing(self, *field_names: str) -> str | None:
        """Return the name of the first missing field, or None if all present."""
        for name in field_names:
            val = getattr(self, name, None)
            if val is None:
                return name
            if isinstance(val, (str, dict, list, tuple)) and len(val) == 0:
                return name
        return None

    # ------------------------------------------------------------------
    # Shared-cache helpers
    # ------------------------------------------------------------------
    def cache_get(self, key: str) -> Any:
        return self.properties.get(key)

    def cache_set(self, key: str, value: Any) -> Any:
        self.properties[key] = value
        return value

    def cache_get_or_compute(self, key: str, fn) -> Any:
        if key not in self.properties:
            self.properties[key] = fn()
        return self.properties[key]

    # ------------------------------------------------------------------
    # SASA cache management (class-level, shared across all instances)
    # ------------------------------------------------------------------
    
    def _get_structure_hash(self) -> str:
        """Generate a hash key for the current structure."""
        if self.structure is None:
            return "none"
        # Use id() for fast identity-based hashing (same object = same cache)
        return f"struct_{id(self.structure)}"
    
    def get_cached_sasa(self, residue_id: str | None = None) -> float | dict[str, float] | None:
        """
        Retrieve cached SASA values.
        
        Parameters
        ----------
        residue_id : str, optional
            If provided, return SASA for specific residue.
            If None, return entire per-residue dict.
        
        Returns
        -------
        float, dict, or None
            Cached value if available, None otherwise.
        """
        struct_hash = self._get_structure_hash()
        if struct_hash not in EvaluationContext._sasa_cache:
            return None
        
        cache_dict = EvaluationContext._sasa_cache[struct_hash]
        
        if residue_id is None:
            return cache_dict
        return cache_dict.get(residue_id)
    
    def cache_sasa(self, sasa_data: dict[str, float]) -> None:
        """
        Store computed SASA values in cache.
        
        Parameters
        ----------
        sasa_data : dict[str, float]
            Mapping of residue_id to SASA value
        """
        struct_hash = self._get_structure_hash()
        EvaluationContext._sasa_cache[struct_hash] = sasa_data
    
    def cache_sasa_per_residue(self, sasa_total: float) -> None:
        """
        Store total SASA as a special '_total' key.
        
        Parameters
        ----------
        sasa_total : float
            Total SASA value
        """
        struct_hash = self._get_structure_hash()
        if struct_hash not in EvaluationContext._sasa_cache:
            EvaluationContext._sasa_cache[struct_hash] = {}
        EvaluationContext._sasa_cache[struct_hash]["_total"] = sasa_total
    
    def get_cached_sasa_total(self) -> float | None:
        """Retrieve cached total SASA value."""
        struct_hash = self._get_structure_hash()
        if struct_hash not in EvaluationContext._sasa_cache:
            return None
        return EvaluationContext._sasa_cache[struct_hash].get("_total")
    
    def clear_sasa_cache(self) -> None:
        """Clear SASA cache for current structure."""
        struct_hash = self._get_structure_hash()
        if struct_hash in EvaluationContext._sasa_cache:
            del EvaluationContext._sasa_cache[struct_hash]

    # ------------------------------------------------------------------
    def __repr__(self) -> str:
        parts = [f"sample_id={self.sample_id!r}"]
        if self.task:
            parts.append(f"task={self.task!r}")
        if self.structure is not None:
            parts.append("structure=<set>")
        if self.confidence is not None:
            parts.append("confidence=<set>")
        return f"EvaluationContext({', '.join(parts)})"


# Class-level SASA cache (defined after class definition to avoid mutable default issues)
EvaluationContext._sasa_cache: dict[str, dict[str, float]] = {}
