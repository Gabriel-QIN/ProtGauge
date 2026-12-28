"""protgauge.core – frozen architecture layer (M00)."""

from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.exceptions import (
    AdapterError,
    DependencyNotInstalledError,
    DuplicateMetricError,
    GeometryError,
    InputValidationError,
    MetricNotFoundError,
    ProtGaugeError,
    RegistryError,
)
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import MetricRegistry, get_registry, register_metric
from protgauge.core.result import MetricResult

__all__ = [
    "EvaluationContext",
    "Evaluator",
    "MetricSpec",
    "MetricResult",
    "MetricRegistry",
    "get_registry",
    "register_metric",
    "ProtGaugeError",
    "RegistryError",
    "DuplicateMetricError",
    "MetricNotFoundError",
    "InputValidationError",
    "DependencyNotInstalledError",
    "AdapterError",
    "GeometryError",
]
