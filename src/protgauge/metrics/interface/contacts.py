"""
Interface buried surface area (BSA) and contact metrics.

BSA = SASA(A) + SASA(B) - SASA(AB).
Uses Bio.PDB.SASA (ShrakeRupley) which is available in Biopython >= 1.80.
Fallback: freesasa if installed.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _sasa_biopython(structure) -> float:
    try:
        from Bio.PDB.SASA import ShrakeRupley
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc
    sr = ShrakeRupley()
    sr.compute(structure, level="S")
    return float(structure.sasa)


def _bsa(ctx: EvaluationContext) -> float:
    full_sasa = ctx.cache_get_or_compute(
        "sasa_full", lambda: _sasa_biopython(ctx.structure)
    )

    # Build sub-structures for binder and target
    try:
        from Bio.PDB import PDBIO, Select
        from Bio.PDB import PDBParser
        import io
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc

    class _ChainSel(Select):
        def __init__(self, chains):
            self._chains = set(chains)

        def accept_chain(self, chain):
            return chain.id in self._chains

    from Bio.PDB.SASA import ShrakeRupley
    sr = ShrakeRupley()

    def _sasa_chains(chains: tuple[str, ...]) -> float:
        pdbio = PDBIO()
        pdbio.set_structure(ctx.structure)
        buf = io.StringIO()
        pdbio.save(buf, _ChainSel(chains))
        buf.seek(0)
        parser = PDBParser(QUIET=True)
        sub = parser.get_structure("sub", buf)
        sr.compute(sub, level="S")
        return float(sub.sasa)

    sasa_binder = ctx.cache_get_or_compute(
        f"sasa_binder_{''.join(ctx.binder_chains)}",
        lambda: _sasa_chains(ctx.binder_chains),
    )
    sasa_target = ctx.cache_get_or_compute(
        f"sasa_target_{''.join(ctx.target_chains)}",
        lambda: _sasa_chains(ctx.target_chains),
    )
    return sasa_binder + sasa_target - full_sasa


@register_metric(
    MetricSpec(
        name="interface.bsa",
        category="interface",
        description="Buried surface area at the protein-protein interface",
        version="1.0.0",
        unit="Å²",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge (Biopython ShrakeRupley)",
        tags=("interface",),
    )
)
def bsa(ctx: EvaluationContext) -> float:
    return _bsa(ctx)


@register_metric(
    MetricSpec(
        name="interface.n_contacts",
        category="interface",
        description="Number of Cα–Cα contacts across the interface (≤ 8 Å)",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge",
    )
)
def n_contacts(ctx: EvaluationContext, threshold: float = 8.0) -> float:
    from protgauge.geometry.contacts import interface_contacts as _ifc
    binder_ca = _chain_ca(ctx.structure, ctx.binder_chains)
    target_ca = _chain_ca(ctx.structure, ctx.target_chains)
    if len(binder_ca) == 0 or len(target_ca) == 0:
        raise ValueError("No Cα atoms in binder or target chains")
    cmap = _ifc(binder_ca, target_ca, threshold)
    return float(cmap.sum())


def _chain_ca(structure, chains: tuple[str, ...]) -> np.ndarray:
    coords = []
    for c in structure.get_chains():
        if c.id in chains:
            for r in c.get_residues():
                if r.id[0] == " " and "CA" in r:
                    coords.append(r["CA"].coord)
    return np.asarray(coords, dtype=float) if coords else np.empty((0, 3))
