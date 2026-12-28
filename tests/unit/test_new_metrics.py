"""
Unit tests for new Priority 1.1 Confidence metrics.

Tests cover:
- confidence.chain_plddt
- confidence.binder_plddt
- confidence.target_plddt
- confidence.plddt_variance_per_chain
- confidence.interface_plddt
- confidence.pocket_plddt
- confidence.motif_plddt
- confidence.lis
- confidence.ipsae_asymmetric
- confidence.chain_pair_iptm
- confidence.native_ranking_score
- confidence.interface_pae_matrix
"""

from __future__ import annotations

import numpy as np

from protgauge.adapters import ConfidenceRecord
from protgauge.core.context import EvaluationContext


class TestPerChainMetrics:
    """Tests for per-chain pLDDT metrics."""

    def test_chain_plddt(self):
        """Test confidence.chain_plddt metric."""
        from protgauge.metrics.confidence.per_chain_metrics import chain_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(sample_id="test1", confidence=conf)

        result = chain_plddt(ctx)
        assert isinstance(result, dict)
        assert "A" in result and "B" in result
        assert abs(result["A"] - 82.5) < 1e-6  # (80 + 85) / 2
        assert abs(result["B"] - 92.5) < 1e-6  # (90 + 95) / 2

    def test_chain_plddt_single_chain(self):
        """Test chain_plddt with single chain."""
        from protgauge.metrics.confidence.per_chain_metrics import chain_plddt

        plddt = np.array([70.0, 75.0, 80.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1, 2]}
        ctx = EvaluationContext(sample_id="test2", confidence=conf)

        result = chain_plddt(ctx)
        assert len(result) == 1
        assert abs(result["A"] - 75.0) < 1e-6

    def test_binder_plddt(self):
        """Test confidence.binder_plddt metric."""
        from protgauge.metrics.confidence.per_chain_metrics import binder_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test3",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = binder_plddt(ctx)
        assert isinstance(result, float)
        assert abs(result - 82.5) < 1e-6

    def test_target_plddt(self):
        """Test confidence.target_plddt metric."""
        from protgauge.metrics.confidence.per_chain_metrics import target_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test4",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = target_plddt(ctx)
        assert isinstance(result, float)
        assert abs(result - 92.5) < 1e-6

    def test_plddt_variance_per_chain(self):
        """Test confidence.plddt_variance_per_chain metric."""
        from protgauge.metrics.confidence.per_chain_metrics import (
            plddt_variance_per_chain,
        )

        plddt = np.array([80.0, 100.0, 90.0, 90.0])  # Var(80,100) = 200, Var(90,90) = 0
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(sample_id="test5", confidence=conf)

        result = plddt_variance_per_chain(ctx)
        assert isinstance(result, dict)
        assert "A" in result and "B" in result
        assert result["A"] > 0  # Has variance
        assert abs(result["B"] - 0.0) < 1e-6  # No variance


class TestInterfacePlddt:
    """Tests for interface pLDDT metrics."""

    def test_interface_plddt(self):
        """Test confidence.interface_plddt metric."""
        from protgauge.metrics.confidence.interface_plddt_metrics import interface_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        pae = np.array(
            [
                [0.0, 2.0, 15.0, 20.0],
                [2.0, 0.0, 15.0, 20.0],
                [15.0, 15.0, 0.0, 2.0],
                [20.0, 20.0, 2.0, 0.0],
            ]
        )
        conf = ConfidenceRecord(plddt=plddt, pae=pae, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test6",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = interface_plddt(ctx, pae_threshold=5.0)
        assert isinstance(result, float)
        # Interface residues: 0 and 1 (contact B via PAE < 5) + 2 and 3 (contact A)
        # Mean of [80, 85, 90, 95] = 87.5
        assert 85.0 < result < 95.0

    def test_interface_plddt_no_contacts(self):
        """Test interface_plddt with no contacts below threshold."""
        from protgauge.metrics.confidence.interface_plddt_metrics import interface_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        pae = np.array(
            [
                [0.0, 20.0, 20.0, 20.0],
                [20.0, 0.0, 20.0, 20.0],
                [20.0, 20.0, 0.0, 20.0],
                [20.0, 20.0, 20.0, 0.0],
            ]
        )
        conf = ConfidenceRecord(plddt=plddt, pae=pae, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test7",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = interface_plddt(ctx, pae_threshold=5.0)
        # Falls back to mean over all chains
        assert abs(result - 87.5) < 1e-6

    def test_motif_plddt(self):
        """Test confidence.motif_plddt metric."""
        from protgauge.metrics.confidence.interface_plddt_metrics import motif_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")

        # Create a mock motif object
        class MockMotif:
            residue_indices = [0, 2]

        ctx = EvaluationContext(sample_id="test8", confidence=conf, motif=MockMotif())

        result = motif_plddt(ctx)
        assert isinstance(result, float)
        assert abs(result - 85.0) < 1e-6  # (80 + 90) / 2


class TestDirectionalMetrics:
    """Tests for directional interface metrics."""

    def test_ipsae_asymmetric(self):
        """Test confidence.ipsae_asymmetric metric."""
        from protgauge.metrics.confidence.directional_metrics import ipsae_asymmetric

        pae = np.full((10, 10), 2.0)  # All cross-chain PAE = 2.0
        conf = ConfidenceRecord(
            plddt=np.array([90.0] * 10),
            pae=pae,
            model_name="test",
        )
        conf.chain_to_residue_indices = {
            "A": list(range(5)),
            "B": list(range(5, 10)),
        }
        ctx = EvaluationContext(
            sample_id="test9",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = ipsae_asymmetric(ctx)
        assert isinstance(result, dict)
        assert "binder_to_target" in result
        assert "target_to_binder" in result
        assert 0.0 <= result["binder_to_target"] <= 1.0
        assert 0.0 <= result["target_to_binder"] <= 1.0

    def test_ipsae_asymmetric_bad_pae(self):
        """Test ipsae_asymmetric with high PAE (no qualifying contacts)."""
        from protgauge.metrics.confidence.directional_metrics import ipsae_asymmetric

        pae = np.full((10, 10), 25.0)  # All PAE above cutoff
        conf = ConfidenceRecord(
            plddt=np.array([40.0] * 10),
            pae=pae,
            model_name="test",
        )
        conf.chain_to_residue_indices = {
            "A": list(range(5)),
            "B": list(range(5, 10)),
        }
        ctx = EvaluationContext(
            sample_id="test10",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = ipsae_asymmetric(ctx, pae_cutoff=10.0)
        assert result["binder_to_target"] == 0.0
        assert result["target_to_binder"] == 0.0

    def test_native_ranking_score_fallback(self):
        """Test confidence.native_ranking_score with fallback formula."""
        from protgauge.metrics.confidence.directional_metrics import (
            native_ranking_score,
        )

        conf = ConfidenceRecord(
            plddt=np.array([80.0] * 5),
            ptm=0.5,
            iptm=0.9,
            model_name="test",
        )
        ctx = EvaluationContext(sample_id="test11", confidence=conf)

        result = native_ranking_score(ctx)
        # 0.8 * 0.9 + 0.2 * 0.5 = 0.72 + 0.1 = 0.82
        assert abs(result - 0.82) < 1e-6

    def test_native_ranking_score_direct(self):
        """Test native_ranking_score with direct attribute."""
        from protgauge.metrics.confidence.directional_metrics import (
            native_ranking_score,
        )

        conf = ConfidenceRecord(
            plddt=np.array([80.0] * 5),
            model_name="test",
        )
        conf.native_ranking_score = 0.75
        ctx = EvaluationContext(sample_id="test12", confidence=conf)

        result = native_ranking_score(ctx)
        assert abs(result - 0.75) < 1e-6


class TestInterfacePaeMatrix:
    """Tests for interface PAE matrix metric."""

    def test_interface_pae_matrix(self):
        """Test confidence.interface_pae_matrix metric."""
        from protgauge.metrics.confidence.interface_pae_metrics import (
            interface_pae_matrix,
        )

        pae = np.array(
            [
                [0.0, 2.0, 15.0, 20.0],
                [2.0, 0.0, 15.0, 20.0],
                [15.0, 15.0, 0.0, 2.0],
                [20.0, 20.0, 2.0, 0.0],
            ]
        )
        conf = ConfidenceRecord(
            plddt=np.array([80.0, 85.0, 90.0, 95.0]),
            pae=pae,
            model_name="test",
        )
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test13",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = interface_pae_matrix(ctx)
        assert isinstance(result, list)
        assert len(result) == 2  # 2 binder residues
        assert len(result[0]) == 2  # 2 target residues
        # Check values: cross-chain block is pae[[0,1], :][:, [2,3]]
        assert abs(result[0][0] - 15.0) < 1e-6
        assert abs(result[0][1] - 20.0) < 1e-6


class TestLisMetric:
    """Tests for Local Interaction Score."""

    def test_lis_good_interface(self):
        """Test confidence.lis with good interface."""
        from protgauge.metrics.confidence.interface_plddt_metrics import lis

        plddt = np.array([85.0, 90.0, 88.0, 92.0])
        pae = np.array(
            [
                [0.0, 2.0, 2.0, 3.0],
                [2.0, 0.0, 2.0, 3.0],
                [2.0, 2.0, 0.0, 2.0],
                [3.0, 3.0, 2.0, 0.0],
            ]
        )
        conf = ConfidenceRecord(plddt=plddt, pae=pae, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test14",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = lis(ctx, pae_threshold=5.0)
        assert isinstance(result, float)
        assert 0.0 <= result <= 100.0
        assert result > 50  # Good interface should have high LIS

    def test_lis_poor_interface(self):
        """Test confidence.lis with poor interface."""
        from protgauge.metrics.confidence.interface_plddt_metrics import lis

        plddt = np.array([50.0, 55.0, 52.0, 56.0])
        pae = np.array(
            [
                [0.0, 2.0, 2.0, 3.0],
                [2.0, 0.0, 2.0, 3.0],
                [2.0, 2.0, 0.0, 2.0],
                [3.0, 3.0, 2.0, 0.0],
            ]
        )
        conf = ConfidenceRecord(plddt=plddt, pae=pae, model_name="test")
        conf.chain_to_residue_indices = {"A": [0, 1], "B": [2, 3]}
        ctx = EvaluationContext(
            sample_id="test15",
            confidence=conf,
            binder_chains=("A",),
            target_chains=("B",),
        )

        result = lis(ctx, pae_threshold=5.0)
        assert isinstance(result, float)
        assert 0.0 <= result <= 100.0


class TestPocketAndChainPairMetrics:
    """Tests for pocket and chain-pair metrics."""

    def test_pocket_plddt_with_indices(self):
        """Test confidence.pocket_plddt with ligand_indices."""
        from protgauge.metrics.confidence.interface_plddt_metrics import pocket_plddt

        plddt = np.array([80.0, 85.0, 90.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        conf.ligand_indices = [0, 2]
        ctx = EvaluationContext(sample_id="test16", confidence=conf)

        result = pocket_plddt(ctx)
        assert isinstance(result, float)
        assert abs(result - 85.0) < 1e-6  # (80 + 90) / 2

    def test_chain_pair_iptm_scalar(self):
        """Test confidence.chain_pair_iptm with scalar fallback."""
        from protgauge.metrics.confidence.directional_metrics import chain_pair_iptm

        conf = ConfidenceRecord(
            plddt=np.array([80.0] * 5),
            iptm=0.75,
            model_name="test",
        )
        ctx = EvaluationContext(sample_id="test17", confidence=conf)

        result = chain_pair_iptm(ctx)
        assert isinstance(result, float)
        assert abs(result - 0.75) < 1e-6
