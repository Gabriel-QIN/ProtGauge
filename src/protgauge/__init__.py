"""
Top-level API:  ``protgauge.evaluate(...)``.

Importing this module also triggers built-in metric discovery so that
``from protgauge import evaluate`` gives a fully-populated registry with
zero extra steps for the user.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import get_registry
from protgauge.core.result import MetricResult

log = logging.getLogger(__name__)

__version__ = "1.2.0"


def load_metrics(extra_paths: Sequence[str | Path] | None = None) -> None:
    """Discover all built-in (and optional extra) metric modules."""
    get_registry().discover(extra_paths)


def evaluate(
    *,
    sequence: str | None = None,
    structure=None,
    reference=None,
    confidence=None,
    ligand=None,
    motif=None,
    sample_id: str = "sample",
    target_chains: tuple[str, ...] = (),
    binder_chains: tuple[str, ...] = (),
    ligand_chains: tuple[str, ...] = (),
    task: str | None = None,
    metrics: str | Sequence[str] | None = "all",
    parameters: dict[str, dict[str, Any]] | None = None,
    context: EvaluationContext | None = None,
) -> list[MetricResult]:
    """
    Functional entry point.

    Example
    -------
    >>> from protgauge import evaluate
    >>> results = evaluate(sequence="MAKTVL", metrics=["sequence.molecular_weight"])
    >>> results[0].value
    619.75...
    """
    load_metrics()  # idempotent after first call (imports are cached)

    if context is None:
        context = EvaluationContext(
            sample_id=sample_id,
            sequence=sequence,
            structure=structure,
            reference=reference,
            confidence=confidence,
            ligand=ligand,
            motif=motif,
            target_chains=target_chains,
            binder_chains=binder_chains,
            ligand_chains=ligand_chains,
            task=task,
        )
    evaluator = Evaluator()
    return evaluator.evaluate(context, metrics, parameters)


from protgauge.benchmark import (  # noqa: E402,F401
    BenchmarkResult,
    BenchmarkRunner,
    BenchmarkSample,
    evaluate_benchmark,
)
from protgauge.core import *  # noqa: E402,F401,F403  (re-export core API)
