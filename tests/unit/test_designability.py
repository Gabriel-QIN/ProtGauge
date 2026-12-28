"""Unit tests for designability metrics."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser

from protgauge.adapters import ConfidenceRecord
from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import get_registry


def test_designability_metrics_identical_structure():
    pdb_path = Path(__file__).resolve().parents[2] / "examples" / "test_structures" / "2KL8.pdb"
    struct = PDBParser(QUIET=True).get_structure("2KL8", str(pdb_path))
    conf = ConfidenceRecord(
        plddt=np.full(50, 0.85),  # 0-1 scale should auto-normalize to 85
        pae=np.full((50, 50), 3.5),
    )
    ctx = EvaluationContext(
        sample_id="des_ok",
        structure=struct,
        reference=struct,
        confidence=conf,
    )
    reg = get_registry()
    reg.discover()
    results = {
        r.metric_name: r
        for r in Evaluator(reg).evaluate(
            ctx, ["designability.designable", "designability.sc_plddt", "designability.sc_pae"]
        )
    }
    assert results["designability.designable"].value == 1.0
    assert abs(results["designability.sc_plddt"].value - 85.0) < 1e-6
    assert abs(results["designability.sc_pae"].value - 3.5) < 1e-6


def test_designability_fails_low_plddt_and_missing_pae():
    pdb_path = Path(__file__).resolve().parents[2] / "examples" / "test_structures" / "2KL8.pdb"
    struct = PDBParser(QUIET=True).get_structure("2KL8", str(pdb_path))
    conf = ConfidenceRecord(plddt=np.full(50, 55.0), pae=None)
    ctx = EvaluationContext(
        sample_id="des_low",
        structure=struct,
        reference=struct,
        confidence=conf,
    )
    reg = get_registry()
    reg.discover()
    results = {
        r.metric_name: r
        for r in Evaluator(reg).evaluate(ctx, ["designability.designable", "designability.sc_pae"])
    }
    assert results["designability.designable"].value == 0.0
    assert results["designability.sc_pae"].status == "missing_input"
