"""Unit tests for Priority 3 Specificity and Novelty metrics.

Tests:
- specificity.off_target_binding_probability
- specificity.target_selectivity_ratio
- novelty.sequence_identity_to_pdb
- novelty.fold_novelty_score
"""
from __future__ import annotations

import numpy as np
import pytest

from protgauge.core.context import EvaluationContext


class TestOffTargetBindingProbability:
    """Tests for specificity.off_target_binding_probability metric."""
    
    def test_off_target_binding_probability_with_targets(self):
        """Test off_target_binding_probability with off-target sequences."""
        from protgauge.metrics.specificity.binding_selectivity import off_target_binding_probability
        
        ctx = EvaluationContext(
            sample_id="test1",
            sequence="MVLSEGEWQLV",
            metadata={
                "target_sequence": "MVLSEGEWQLV",  # Identical (perfect)
                "off_target_sequences": [
                    "MVLSEGEWQQV",  # 1 mismatch
                    "MVLSEGEWKLV",  # 1 mismatch
                ],
            }
        )
        
        result = off_target_binding_probability(ctx)
        
        assert isinstance(result, dict)
        assert len(result) == 2
        assert all(isinstance(v, float) for v in result.values())
        assert all(0.0 <= v <= 1.0 for v in result.values())
    
    def test_off_target_binding_probability_no_targets(self):
        """Test off_target_binding_probability returns reference_only."""
        from protgauge.metrics.specificity.binding_selectivity import off_target_binding_probability
        
        ctx = EvaluationContext(
            sample_id="test2",
            sequence="MVLSEGEWQLV",
            metadata={
                "target_sequence": "MVLSEGEWQLV",
                "off_target_sequences": [],
            }
        )
        
        result = off_target_binding_probability(ctx)
        
        assert isinstance(result, dict)
        assert "reference_only" in result
        assert 0.0 <= result["reference_only"] <= 1.0


class TestTargetSelectivityRatio:
    """Tests for specificity.target_selectivity_ratio metric."""
    
    def test_target_selectivity_ratio_good_specificity(self):
        """Test target_selectivity_ratio with good specificity."""
        from protgauge.metrics.specificity.binding_selectivity import target_selectivity_ratio
        
        ctx = EvaluationContext(
            sample_id="test3",
            metadata={
                "target_binding_score": 10.0,
                "off_target_binding_scores": [1.0, 0.5, 0.8],
            }
        )
        
        result = target_selectivity_ratio(ctx)
        
        assert isinstance(result, float)
        assert result > 0.0
        # 10.0 / 1.0 = 10.0
        assert abs(result - 10.0) < 0.01
    
    def test_target_selectivity_ratio_no_off_targets(self):
        """Test target_selectivity_ratio with no off-targets."""
        from protgauge.metrics.specificity.binding_selectivity import target_selectivity_ratio
        
        ctx = EvaluationContext(
            sample_id="test4",
            metadata={
                "target_binding_score": 10.0,
                "off_target_binding_scores": [],
            }
        )
        
        result = target_selectivity_ratio(ctx)
        
        # Should return high ratio (perfect specificity)
        assert result > 50.0 or result == 100.0
    
    def test_target_selectivity_ratio_high_ratio(self):
        """Test target_selectivity_ratio with high selectivity."""
        from protgauge.metrics.specificity.binding_selectivity import target_selectivity_ratio
        
        ctx = EvaluationContext(
            sample_id="test5",
            metadata={
                "target_binding_score": 100.0,
                "off_target_binding_scores": [1.0, 2.0],
            }
        )
        
        result = target_selectivity_ratio(ctx)
        
        # 100.0 / 2.0 = 50.0
        assert abs(result - 50.0) < 0.01


class TestSequenceIdentityToPDB:
    """Tests for novelty.sequence_identity_to_pdb metric."""
    
    def test_sequence_identity_to_pdb_identical(self):
        """Test sequence_identity_to_pdb with identical sequence."""
        from protgauge.metrics.novelty.sequence_novelty import sequence_identity_to_pdb
        
        ctx = EvaluationContext(
            sample_id="test6",
            sequence="MVLSEGEWQLV",
            metadata={
                "pdb_reference_sequences": [
                    "MVLSEGEWQLV",  # Identical
                    "MVLSEGEWQQV",
                ],
            }
        )
        
        result = sequence_identity_to_pdb(ctx)
        
        assert isinstance(result, float)
        # Should be 1.0 (100% identical)
        assert abs(result - 1.0) < 0.01
    
    def test_sequence_identity_to_pdb_novel(self):
        """Test sequence_identity_to_pdb with divergent sequence."""
        from protgauge.metrics.novelty.sequence_novelty import sequence_identity_to_pdb
        
        ctx = EvaluationContext(
            sample_id="test7",
            sequence="AAAAAAAAAAA",
            metadata={
                "pdb_reference_sequences": [
                    "MVLSEGEWQLV",
                    "MVLSEGEWQQV",
                ],
            }
        )
        
        result = sequence_identity_to_pdb(ctx)
        
        # Should be very low (completely different)
        assert result < 0.1
    
    def test_sequence_identity_to_pdb_partial(self):
        """Test sequence_identity_to_pdb with partial match."""
        from protgauge.metrics.novelty.sequence_novelty import sequence_identity_to_pdb
        
        ctx = EvaluationContext(
            sample_id="test8",
            sequence="MVLSEGEWQLV",
            metadata={
                "pdb_reference_sequences": [
                    "MVLSEGEWQQQ",  # 8/11 match (M,V,L,S,E,G,E,W match)
                    "AAAAAAAAAAA",
                ],
            }
        )
        
        result = sequence_identity_to_pdb(ctx)
        
        assert isinstance(result, float)
        # Should be ~0.727 (8/11)
        assert 0.5 < result < 1.0


class TestFoldNoveltyScore:
    """Tests for novelty.fold_novelty_score metric."""
    
    def test_fold_novelty_score_basic(self):
        """Test fold_novelty_score returns 0-1 value."""
        from protgauge.metrics.novelty.sequence_novelty import fold_novelty_score
        
        ctx = EvaluationContext(
            sample_id="test9",
            sequence="MVLSEGEWQLV",
            metadata={}
        )
        
        result = fold_novelty_score(ctx)
        
        assert isinstance(result, float)
        assert 0.0 <= result <= 1.0
    
    def test_fold_novelty_score_with_fingerprints(self):
        """Test fold_novelty_score with known fold fingerprints."""
        from protgauge.metrics.novelty.sequence_novelty import fold_novelty_score
        
        ctx = EvaluationContext(
            sample_id="test10",
            sequence="MVLSEGEWQLV",
            metadata={
                "known_fold_fingerprints": [
                    "fold_1",
                    "fold_2",
                ]
            }
        )
        
        result = fold_novelty_score(ctx)
        
        assert isinstance(result, float)
        assert 0.0 <= result <= 1.0
    
    def test_fold_novelty_score_fallback_entropy(self):
        """Test fold_novelty_score entropy-based fallback."""
        from protgauge.metrics.novelty.sequence_novelty import fold_novelty_score
        
        # Very repetitive sequence (low entropy)
        ctx_low = EvaluationContext(
            sample_id="test11",
            sequence="AAAAAAAAAA",
            metadata={}
        )
        
        # Diverse sequence (high entropy)
        ctx_high = EvaluationContext(
            sample_id="test12",
            sequence="MVLSEGEWQLV",
            metadata={}
        )
        
        result_low = fold_novelty_score(ctx_low)
        result_high = fold_novelty_score(ctx_high)
        
        # Diverse sequence should have higher novelty score
        assert result_high > result_low
