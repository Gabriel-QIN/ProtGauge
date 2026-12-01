"""
ProtGauge exception hierarchy.
"""
from __future__ import annotations


class ProtGaugeError(Exception):
    """Base class for all ProtGauge errors."""


class RegistryError(ProtGaugeError):
    """Raised when a metric cannot be registered or looked up."""


class DuplicateMetricError(RegistryError):
    """Raised when a metric name is registered twice with the same version."""


class MetricNotFoundError(RegistryError):
    """Raised when a requested metric name is not in the registry."""


class InputValidationError(ProtGaugeError):
    """Raised when an EvaluationContext fails schema validation."""


class DependencyNotInstalledError(ProtGaugeError):
    """Raised when an optional dependency is absent."""

    def __init__(self, package: str, extra: str | None = None) -> None:
        self.package = package
        self.extra = extra
        hint = f"  pip install protgauge[{extra}]" if extra else f"  pip install {package}"
        super().__init__(
            f"Optional dependency '{package}' is not installed.\n{hint}"
        )


class AdapterError(ProtGaugeError):
    """Raised by a model adapter when parsing fails."""


class GeometryError(ProtGaugeError):
    """Raised when a geometry operation cannot complete (e.g. degenerate alignment)."""


class MissingInputError(InputValidationError):
    """Raised when a required input field is absent from EvaluationContext."""
