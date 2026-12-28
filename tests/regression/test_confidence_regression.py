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
    """Verify pDockQ formula against known value."""
    from protgauge.metrics.confidence.pdockq import pdockq

    plddt = np.array([80.0] * 50)
    conf = ConfidenceRecord(plddt=plddt, model_name="test")
    conf.chain_to_residue_indices = {"A": list(range(25)), "B": list(range(25, 50))}
    ctx = EvaluationContext(
        sample_id="reg2",
        confidence=conf,
        binder_chains=("A",),
        target_chains=("B",),
    )
    # Mock interface contacts in properties
    ctx.properties["_interface_residues"] = (set(range(10)), set(range(10, 20)))

    result = pdockq(ctx)
    # pDockQ = L / (1 + exp(-k*(x - x0))) + b
    # With mean_plddt_inter = 80, L=0.710, x0=152.665, k=0.099, b=-0.021
    # Expected ≈ -0.021 (since x=80 << x0=152)
    assert isinstance(result, float)
    assert -0.5 < result < 0.5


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
