"""Unit tests for sequence liability motif detectors (D06, sequence half)."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError


def _ctx(seq: str) -> EvaluationContext:
    return EvaluationContext(sample_id="test", sequence=seq)


def test_cysteine_count():
    from protgauge.metrics.developability.liabilities import cysteine_count

    assert cysteine_count(_ctx("CACAC")) == 3.0


def test_n_glycosylation_site_count_match():
    from protgauge.metrics.developability.liabilities import n_glycosylation_site_count

    # N-E-S matches N-X-[S/T] with X=E (not Pro)
    assert n_glycosylation_site_count(_ctx("ANESA")) == 1.0


def test_n_glycosylation_site_count_excludes_proline():
    from protgauge.metrics.developability.liabilities import n_glycosylation_site_count

    # N-P-S must NOT match (X == Pro is excluded by the consensus motif)
    assert n_glycosylation_site_count(_ctx("ANPSA")) == 0.0


def test_n_glycosylation_site_count_requires_s_or_t():
    from protgauge.metrics.developability.liabilities import n_glycosylation_site_count

    assert n_glycosylation_site_count(_ctx("ANEAA")) == 0.0


def test_oxidation_prone_residue_count():
    from protgauge.metrics.developability.liabilities import oxidation_prone_residue_count

    assert oxidation_prone_residue_count(_ctx("MWAW")) == 3.0


def test_deamidation_motif_count():
    from protgauge.metrics.developability.liabilities import deamidation_motif_count

    # NG and NS both count; overlapping scan via regex findall (non-overlapping)
    assert deamidation_motif_count(_ctx("ANGANSAA")) == 2.0


def test_missing_sequence_raises():
    from protgauge.metrics.developability.liabilities import cysteine_count

    ctx = EvaluationContext(sample_id="x")
    with pytest.raises(MissingInputError):
        cysteine_count(ctx)
