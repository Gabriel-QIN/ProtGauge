"""
Regression tests for metric return-type and error-message contracts.

Covers three defects:
- ``structure.secondary_structure`` used to return a ``str``, which
  ``Evaluator._wrap_value`` rejected with a TypeError.
- ``sequence.identity`` raised an error naming ``sequence.recovery``.
- ``_BLOSUM62`` only held five rows, so most pairs scored the unknown-pair
  fallback instead of a real BLOSUM62 value.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import protgauge
from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb
from protgauge.metrics.sequence.recovery import _AA_ORDER, _blosum_score
from protgauge.metrics.structure.secondary_structure import (
    SS_CODES,
    assign_secondary_structure,
)

STRUCTURE_PATH = Path(__file__).parents[2] / "examples" / "test_structures" / "1qys.pdb"

SS_METRICS = (
    "structure.secondary_structure",
    "structure.helix_fraction",
    "structure.sheet_fraction",
    "structure.loop_fraction",
)


@pytest.fixture(scope="module", autouse=True)
def _loaded_metrics():
    protgauge.load_metrics()


@pytest.fixture(scope="module")
def evaluator():
    return Evaluator(registry=get_registry())


@pytest.fixture(scope="module")
def structure():
    if not STRUCTURE_PATH.exists():
        pytest.skip(f"missing test structure: {STRUCTURE_PATH}")
    return read_pdb(str(STRUCTURE_PATH))


class TestSecondaryStructure:
    def test_all_secondary_structure_metrics_succeed(self, evaluator, structure):
        ctx = EvaluationContext(sample_id="s", structure=structure)
        results = evaluator.evaluate(ctx, metrics=list(SS_METRICS))

        produced = {r.metric_name for r in results}
        assert produced == set(SS_METRICS)
        for r in results:
            assert r.status == "ok", f"{r.metric_name}: {r.error_message}"
            assert r.value is not None

    def test_per_residue_values_are_known_codes(self, evaluator, structure):
        ctx = EvaluationContext(sample_id="s", structure=structure)
        results = [
            r
            for r in evaluator.evaluate(ctx, metrics=["structure.secondary_structure"])
            if r.metric_name == "structure.secondary_structure"
        ]

        assert len(results) > 1, "expected one result per residue"
        assert all(r.scope == "residue" for r in results)
        assert all(r.value in set(SS_CODES.values()) for r in results)
        # entity_id is a chain:resseq label.
        assert all(":" in str(r.entity_id) for r in results)

    def test_fractions_sum_to_one(self, evaluator, structure):
        ctx = EvaluationContext(sample_id="s", structure=structure)
        results = evaluator.evaluate(
            ctx,
            metrics=[
                "structure.helix_fraction",
                "structure.sheet_fraction",
                "structure.loop_fraction",
            ],
        )
        values = {r.metric_name: r.value for r in results}
        assert sum(values.values()) == pytest.approx(1.0)
        assert all(0.0 <= v <= 1.0 for v in values.values())

    def test_assignment_is_not_all_loop(self, structure):
        """A mixed alpha/beta fold must yield helix and sheet, not only loop."""
        codes = assign_secondary_structure(structure)
        assert set(codes) <= set("HEL")
        assert "H" in codes
        assert "E" in codes

    def test_missing_structure_is_reported(self, evaluator):
        ctx = EvaluationContext(sample_id="s")
        results = evaluator.evaluate(ctx, metrics=["structure.secondary_structure"])
        assert all(r.status != "ok" for r in results)


class TestSequenceIdentity:
    def test_identity_error_names_itself(self, evaluator):
        ctx = EvaluationContext(sample_id="s", sequence="ACDEFGHIKL")
        results = evaluator.evaluate(ctx, metrics=["sequence.identity"])

        assert len(results) == 1
        result = results[0]
        assert result.status != "ok"
        assert "sequence.identity" in result.error_message
        assert "sequence.recovery" not in result.error_message

    @pytest.mark.parametrize("name", ["sequence.identity", "sequence.recovery"])
    def test_perfect_match_is_100(self, evaluator, name):
        seq = "ACDEFGHIKLMNPQRSTVWY"
        ctx = EvaluationContext(
            sample_id="s",
            sequence=seq,
            metadata={"reference_sequence": seq},
        )
        results = evaluator.evaluate(ctx, metrics=[name])
        assert [r.value for r in results] == [pytest.approx(100.0)]

    @pytest.mark.parametrize("name", ["sequence.identity", "sequence.recovery"])
    def test_length_mismatch_is_reported(self, evaluator, name):
        ctx = EvaluationContext(
            sample_id="s",
            sequence="ACDE",
            metadata={"reference_sequence": "ACDEFG"},
        )
        results = evaluator.evaluate(ctx, metrics=[name])
        assert all(r.status != "ok" for r in results)
        assert all("length" in r.error_message for r in results)


class TestBlosum62:
    @pytest.mark.parametrize(
        ("pair", "expected"),
        [
            (("W", "W"), 11),
            (("C", "C"), 9),
            (("A", "A"), 4),
            (("R", "R"), 5),
            (("G", "G"), 6),
            (("P", "P"), 7),
            (("I", "V"), 3),
            (("W", "C"), -2),
            (("D", "E"), 2),
            (("F", "Y"), 3),
        ],
    )
    def test_known_values(self, pair, expected):
        assert _blosum_score(*pair) == expected

    def test_matrix_is_symmetric_and_complete(self):
        for a in _AA_ORDER:
            for b in _AA_ORDER:
                score = _blosum_score(a, b)
                assert score == _blosum_score(b, a)
                assert score != -4 or a != b

    def test_unknown_residue_falls_back(self):
        assert _blosum_score("X", "A") == -4

    def test_blosum_similarity_metric(self, evaluator):
        seq = "ACDEFGHIKLMNPQRSTVWY"
        ctx = EvaluationContext(
            sample_id="s",
            sequence=seq,
            metadata={"reference_sequence": seq},
        )
        results = evaluator.evaluate(ctx, metrics=["sequence.blosum_similarity"])
        assert len(results) == 1
        assert results[0].status == "ok"
        # Self-alignment averages the diagonal, which is positive throughout.
        assert results[0].value > 0.0
