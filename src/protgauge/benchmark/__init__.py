"""Batch benchmark evaluation engine for ProtGauge."""

from __future__ import annotations

from protgauge.benchmark.manifest import (
    BenchmarkSample,
    discover_benchmark_samples,
    load_manifest,
)
from protgauge.benchmark.report import generate_html_report
from protgauge.benchmark.runner import (
    BenchmarkResult,
    BenchmarkRunner,
    evaluate_benchmark,
)

__all__ = [
    "BenchmarkSample",
    "BenchmarkResult",
    "BenchmarkRunner",
    "discover_benchmark_samples",
    "load_manifest",
    "evaluate_benchmark",
    "generate_html_report",
]
