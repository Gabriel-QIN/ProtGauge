"""Regression tests for confidence metrics.

These tests verify consistency with upstream FoldMetrics reference values.
"""

from __future__ import annotations

import numpy as np

from protgauge.adapters import ConfidenceRecord
from protgauge.core.context import EvaluationContext


def test_mean_plddt_regression():
    from protgauge.metrics.confidence.plddt import mean_plddt

    plddt = np.array([60.0, 70.0, 80.0, 90.0])
    conf = ConfidenceRecord(plddt=plddt, model_name="test")
    ctx = EvaluationContext(sample_id="reg1", confidence=conf)

    result = mean_plddt(ctx)
    assert abs(result - 75.0) < 1e-6


def test_pdockq_regression():
    """Verify pDockQ and pDockQ2 sigmoid formulas stay in [0, 1] and respond properly."""
    from protgauge.metrics.confidence.pdockq import pdockq, pdockq2

    # Low pLDDT, few contacts
    conf_low = ConfidenceRecord(plddt=np.array([50.0] * 50), iptm=0.3, model_name="low")
    conf_low.chain_to_residue_indices = {"A": list(range(25)), "B": list(range(25, 50))}
    ctx_low = EvaluationContext(
        sample_id="reg2_low",
        confidence=conf_low,
        binder_chains=("A",),
        target_chains=("B",),
    )
    ctx_low.properties["_interface_residues"] = ({0, 1}, {25, 26})

    # High pLDDT, many contacts
    conf_high = ConfidenceRecord(plddt=np.array([92.0] * 50), iptm=0.88, model_name="high")
    conf_high.chain_to_residue_indices = {"A": list(range(25)), "B": list(range(25, 50))}
    ctx_high = EvaluationContext(
        sample_id="reg2_high",
        confidence=conf_high,
        binder_chains=("A",),
        target_chains=("B",),
    )
    ctx_high.properties["_interface_residues"] = (set(range(20)), set(range(25, 45)))

    q_low = pdockq(ctx_low)
    q_high = pdockq(ctx_high)
    assert 0.0 <= q_low <= 1.0
    assert 0.0 <= q_high <= 1.0
    assert q_high > q_low

    q2_low = pdockq2(ctx_low)
    q2_high = pdockq2(ctx_high)
    assert 0.0 <= q2_low <= 1.0
    assert 0.0 <= q2_high <= 1.0
    assert q2_high > q2_low


def test_pae_interaction_regression():
    from protgauge.metrics.confidence.pae import pae_interaction

    pae = np.array(
        [
            [0.0, 2.0, 4.0],
            [2.0, 0.0, 6.0],
            [4.0, 6.0, 0.0],
        ]
    )
    conf = ConfidenceRecord(plddt=np.array([80, 80, 80]), pae=pae, model_name="test")
    ctx = EvaluationContext(
        sample_id="reg3",
        confidence=conf,
        binder_chains=("A",),
        target_chains=("B",),
    )
    conf.chain_to_residue_indices = {"A": [0, 1], "B": [2]}

    result = pae_interaction(ctx)
    # PAE between A and B: (4.0 + 6.0) / 2 = 5.0
    assert abs(result - 5.0) < 1e-6


def test_ipsae2_regression():
    """Verify confidence.ipsae2 (ported from DunbrackLab/IPSAE2
    src/ipsae/scores.py) is a unitless 0-1 score that increases as
    cross-chain PAE improves, and that values above the PAE cutoff are
    correctly excluded (score falls to 0 when nothing passes the cutoff)."""
    from protgauge.metrics.confidence.ipsae import ipsae2

    binder_idx = list(range(5))
    target_idx = list(range(5, 10))

    # All cross-chain PAE = 2.0 (well under default cutoff of 10.0): every
    # reference residue sees all 5 partners qualify, d0 = protein_d0(5) =
    # max(2.0, 1.24*(5-15)^(1/3)-1.8) = 2.0 (cube root of negative -> d0
    # floors at protein_min_d0), term = 1/(1+(2/2)^2) = 0.5 for every pair.
    conf_good = ConfidenceRecord(
        plddt=np.array([90.0] * 10),
        pae=np.full((10, 10), 2.0),
        model_name="test",
    )
    conf_good.chain_to_residue_indices = {"A": binder_idx, "B": target_idx}
    ctx_good = EvaluationContext(
        sample_id="reg4a",
        confidence=conf_good,
        binder_chains=("A",),
        target_chains=("B",),
    )

    # All cross-chain PAE = 25.0, above the default 10.0 cutoff: no residue
    # pair qualifies in either direction, so the score must be exactly 0.0.
    conf_bad = ConfidenceRecord(
        plddt=np.array([40.0] * 10),
        pae=np.full((10, 10), 25.0),
        model_name="test",
    )
    conf_bad.chain_to_residue_indices = {"A": binder_idx, "B": target_idx}
    ctx_bad = EvaluationContext(
        sample_id="reg4b",
        confidence=conf_bad,
        binder_chains=("A",),
        target_chains=("B",),
    )

    good = ipsae2(ctx_good)
    bad = ipsae2(ctx_bad)
    assert bad == 0.0
    assert 0.0 < good <= 1.0
    assert abs(good - 0.5) < 1e-6
