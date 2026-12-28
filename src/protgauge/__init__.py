"""
Top-level API: ``protgauge.evaluate(...)``, ``DesignScorer``, ``evaluate_benchmark``.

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

__version__ = "1.3.0"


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
    """Functional entry point accepting either in-memory objects or file paths.

    Passing ``confidence="auto"`` with a structure file path automatically
    discovers companion JSON/NPZ confidence files (falling back to PDB/mmCIF
    B-factor pLDDT).
    """
    load_metrics()  # idempotent after first call (imports are cached)

    if context is None:
        from protgauge.adapters import (
            auto_load_confidence,
            find_confidence_for_structure,
            load_esmfold_confidence,
        )
        from protgauge.io.structure import read_structure

        struct_path: Path | None = None
        if isinstance(structure, (str, Path)):
            struct_path = Path(structure)
            structure = read_structure(struct_path)
            if sample_id == "sample":
                sample_id = struct_path.stem

        if isinstance(reference, (str, Path)):
            reference = read_structure(reference)

        if isinstance(confidence, str) and confidence.lower() == "auto":
            if struct_path is not None:
                conf_p, pae_p = find_confidence_for_structure(struct_path)
                if conf_p is not None:
                    confidence = auto_load_confidence(conf_p, pae_path=pae_p)
                else:
                    confidence = load_esmfold_confidence(struct_path)
            else:
                confidence = None
        elif isinstance(confidence, (str, Path)):
            confidence = auto_load_confidence(confidence)

        if isinstance(ligand, (str, Path)):
            from protgauge.io.ligand import read_ligand

            ligand = read_ligand(ligand)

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
        if context.structure is not None and not context.sequence:
            context.populate_sequences_from_structure()

    evaluator = Evaluator()
    return evaluator.evaluate(context, metrics, parameters)


from protgauge.benchmark import (  # noqa: E402,F401
    BenchmarkResult,
    BenchmarkRunner,
    BenchmarkSample,
    evaluate_benchmark,
)
from protgauge.core import *  # noqa: E402,F401,F403  (re-export core API)
from protgauge.pipeline import DesignScorer, filter_designs  # noqa: E402,F401
