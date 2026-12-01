"""
MetricResult – the canonical output of every metric function.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Literal

StatusCode = Literal[
    "ok",
    "not_applicable",   # metric cannot apply to this task/input combination
    "missing_input",    # a required EvaluationContext field was None/missing
    "compute_error",    # unhandled exception during calculation
    "dependency_error", # optional dependency (e.g. LDDT library) not installed
]


@dataclass
class MetricResult:
    """
    Single metric output record.  *Every* field is intentionally flat so
    the result can be written directly to a Parquet row or TSV line.

    Rules
    -----
    - ``value`` is ``None`` whenever ``status != "ok"``.
    - ``error_message`` is ``None`` whenever ``status == "ok"``.
    - Caller must never substitute 0 for a missing value; use the status
      codes above.
    """

    sample_id: str
    metric_name: str
    metric_version: str
    value: float | None
    unit: str
    scope: str
    entity_id: str | None      # chain ID, ligand name, residue idx, etc.
    status: StatusCode
    error_message: str | None
    source: str
    runtime: float             # seconds
    parameters: dict[str, Any] = field(default_factory=dict)

    # ------------------------------------------------------------------
    @classmethod
    def ok(
        cls,
        *,
        sample_id: str,
        spec,                   # MetricSpec – avoid circular import
        value: float,
        entity_id: str | None = None,
        runtime: float = 0.0,
        parameters: dict[str, Any] | None = None,
    ) -> "MetricResult":
        return cls(
            sample_id=sample_id,
            metric_name=spec.name,
            metric_version=spec.version,
            value=value,
            unit=spec.unit,
            scope=spec.scope,
            entity_id=entity_id,
            status="ok",
            error_message=None,
            source=spec.source,
            runtime=runtime,
            parameters=parameters or {},
        )

    @classmethod
    def not_applicable(cls, *, sample_id: str, spec, reason: str) -> "MetricResult":
        return cls(
            sample_id=sample_id,
            metric_name=spec.name,
            metric_version=spec.version,
            value=None,
            unit=spec.unit,
            scope=spec.scope,
            entity_id=None,
            status="not_applicable",
            error_message=reason,
            source=spec.source,
            runtime=0.0,
        )

    @classmethod
    def missing_input(cls, *, sample_id: str, spec, missing: str) -> "MetricResult":
        return cls(
            sample_id=sample_id,
            metric_name=spec.name,
            metric_version=spec.version,
            value=None,
            unit=spec.unit,
            scope=spec.scope,
            entity_id=None,
            status="missing_input",
            error_message=f"Required field missing: {missing}",
            source=spec.source,
            runtime=0.0,
        )

    @classmethod
    def compute_error(
        cls, *, sample_id: str, spec, exc: Exception
    ) -> "MetricResult":
        return cls(
            sample_id=sample_id,
            metric_name=spec.name,
            metric_version=spec.version,
            value=None,
            unit=spec.unit,
            scope=spec.scope,
            entity_id=None,
            status="compute_error",
            error_message=f"{type(exc).__name__}: {exc}",
            source=spec.source,
            runtime=0.0,
        )

    @classmethod
    def dependency_error(
        cls, *, sample_id: str, spec, dep: str
    ) -> "MetricResult":
        return cls(
            sample_id=sample_id,
            metric_name=spec.name,
            metric_version=spec.version,
            value=None,
            unit=spec.unit,
            scope=spec.scope,
            entity_id=None,
            status="dependency_error",
            error_message=f"Optional dependency not installed: {dep}",
            source=spec.source,
            runtime=0.0,
        )

    # ------------------------------------------------------------------
    def to_dict(self) -> dict[str, Any]:
        import dataclasses
        return dataclasses.asdict(self)
