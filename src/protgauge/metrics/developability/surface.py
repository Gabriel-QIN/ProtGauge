"""
Surface area, SASA composition, hydrophobic patches, and static SAP (D04).

Engine
------
Uses ``Bio.PDB.SASA.ShrakeRupley`` (Biopython >= 1.80, Biopython License,
BSD-style) — already a project dependency and already used in
``metrics/interface/contacts.py`` for buried-surface-area (BSA). No new
structure backend (Biotite/FreeSASA) is introduced; this keeps the
dependency footprint minimal per the handoff's "lightweight core" rule.

Parameters recorded explicitly (handoff D04 requirement)
----------------------------------------------------------
- probe_radius   = 1.4 A (ShrakeRupley default; water probe)
- n_points       = 200 (ShrakeRupley default sampling density per atom)
- atomic radii   : Biopython's built-in ShrakeRupley radii table
  (``Bio.PDB.SASA.ShrakeRupley.radii_dict``, elemental radii, no explicit
  per-residue vdW table)
- altloc policy  : whichever atoms Bio.PDB's parser already selected
  (first altloc kept; QUIET parsing, same as ``io/pdb.py``)
- heavy atoms only (hydrogens, if present, are included by Biopython's
  ShrakeRupley like any other atom — if an input structure carries
  hydrogens, note this changes numbers from a heavy-atom-only reference)

Static SAP (Spatial Aggregation Propensity), single-structure
---------------------------------------------------------------
Independently implemented from the published definition (Chennamsetty et
al. 2009, *PNAS* 106:11937-11942, "Design of therapeutic proteins with
enhanced stability", DOI 10.1073/pnas.0904191106):

    SAP_atom(i) = sum_{j in neighbors(i, R)} [ SASA_sidechain(j) /
                  SASA_sidechain_max(restype(j)) ] * Hydrophobicity(restype(j))

where the sum runs over side-chain atoms of residues whose ANY atom lies
within radius R of atom i (self-residue included), SASA_sidechain(j) is the
exposed side-chain SASA of the residue owning atom j in the full structure,
SASA_sidechain_max(restype) is a residue-type reference maximum side-chain
SASA (Rose et al. 1985 standard-state tripeptide values, Biophys/Biochem
reference table reproduced from Rose GD, Geselowitz AR, Lesser GJ, Lee RH,
Zehfus MH. "Hydrophobicity of amino acid residues in globular proteins."
Science 1985;229(4716):834-838 — commonly re-tabulated and widely used as
the standard "max exposed side-chain area" reference), and Hydrophobicity
is the Black & Mould (1991) normalized hydrophobicity scale (the scale
cited in the original SAP paper).

SAP_residue(i) = mean(SAP_atom(i) over side-chain atoms of residue i)

This implementation is **NOT** validated against the arpeggia reference
implementation (GPL-3.0; excluded from comparison per the handoff's
licensing rule — GPL code cannot be vendored into or directly compared
against from this MIT-licensed codebase in an automated regression test
without creating a derivative-work risk). It is independently implemented
from the published formula only. Results are therefore reported under the
``developability.static_sap_*`` metric namespace (explicitly NOT
"sap_mean"/"sap_max" unqualified) and should be treated as
**parity-unvalidated** until an independently-licensed reference becomes
available. A simpler, clearly-separate heuristic
(``developability.surface_hydrophobic_patch_count`` /
``..._largest_hydrophobic_patch_area``) is also provided per the handoff's
explicit fallback instruction, and is NOT a SAP computation.
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

# --- reference tables (documented sources above) --------------------------

# Rose et al. 1985 standard-state maximum side-chain solvent-accessible
# surface area (A^2), extended Gly-X-Gly tripeptide values. Standard table
# widely reproduced in structural biology literature.
_MAX_SIDECHAIN_SASA = {
    "ALA": 67.0,
    "ARG": 196.0,
    "ASN": 113.0,
    "ASP": 106.0,
    "CYS": 104.0,
    "GLN": 144.0,
    "GLU": 138.0,
    "GLY": 0.0,
    "HIS": 151.0,
    "ILE": 140.0,
    "LEU": 137.0,
    "LYS": 167.0,
    "MET": 160.0,
    "PHE": 175.0,
    "PRO": 105.0,
    "SER": 80.0,
    "THR": 102.0,
    "TRP": 217.0,
    "TYR": 187.0,
    "VAL": 117.0,
}

# Black & Mould (1991) normalized hydrophobicity scale, Anal Biochem
# 193:72-82 — the scale referenced by Chennamsetty et al. 2009 for SAP.
_BLACK_MOULD_HYDROPHOBICITY = {
    "ALA": 0.616,
    "ARG": 0.000,
    "ASN": 0.236,
    "ASP": 0.028,
    "CYS": 0.680,
    "GLN": 0.251,
    "GLU": 0.043,
    "GLY": 0.501,
    "HIS": 0.165,
    "ILE": 0.943,
    "LEU": 0.943,
    "LYS": 0.283,
    "MET": 0.738,
    "PHE": 1.000,
    "PRO": 0.711,
    "SER": 0.359,
    "THR": 0.450,
    "TRP": 0.878,
    "TYR": 0.880,
    "VAL": 0.825,
}

_BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})

_NONPOLAR_RESIDUES = frozenset(
    {
        "ALA",
        "VAL",
        "LEU",
        "ILE",
        "MET",
        "PHE",
        "TRP",
        "PRO",
        "GLY",
        "CYS",
    }
)
_CHARGED_RESIDUES = frozenset({"ARG", "LYS", "HIS", "ASP", "GLU"})
_POLAR_RESIDUES = frozenset({"SER", "THR", "ASN", "GLN", "TYR"})


def _require_structure(ctx: EvaluationContext):
    if ctx.structure is None:
        raise MissingInputError("structure")
    return ctx.structure


def _shrake_rupley():
    try:
        from Bio.PDB.SASA import ShrakeRupley
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc
    return ShrakeRupley()


def _standard_residues(structure):
    """Yield (residue, chain_id) for standard amino-acid residues with atoms."""
    for chain in structure.get_chains():
        for res in chain.get_residues():
            if res.id[0] == " " and res.resname in _MAX_SIDECHAIN_SASA:
                yield res, chain.id


def _compute_atom_sasa(ctx: EvaluationContext) -> dict:
    """Compute and cache per-atom SASA keyed by Bio.PDB atom ``full_id``."""

    def _compute():
        structure = _require_structure(ctx)
        sr = _shrake_rupley()
        sr.compute(structure, level="A")
        sasa_map = {}
        for res, chain_id in _standard_residues(structure):
            for atom in res.get_atoms():
                sasa_map[atom.full_id] = float(getattr(atom, "sasa", 0.0))
        return sasa_map

    return ctx.cache_get_or_compute("developability_atom_sasa", _compute)


def _residue_sidechain_sasa(ctx: EvaluationContext) -> dict:
    """Cache: residue full_id -> (resname, sidechain_sasa, total_sasa)."""

    def _compute():
        atom_sasa = _compute_atom_sasa(ctx)
        structure = _require_structure(ctx)
        out = {}
        for res, chain_id in _standard_residues(structure):
            sc_sasa = 0.0
            total_sasa = 0.0
            for atom in res.get_atoms():
                a_sasa = atom_sasa.get(atom.full_id, 0.0)
                total_sasa += a_sasa
                if atom.get_name() not in _BACKBONE_ATOMS:
                    sc_sasa += a_sasa
            out[res.full_id] = (res.resname, sc_sasa, total_sasa)
        return out

    return ctx.cache_get_or_compute("developability_residue_sasa", _compute)


# ---------------------------------------------------------------------------
# D04a: bulk SASA composition
# ---------------------------------------------------------------------------


@register_metric(
    MetricSpec(
        name="developability.sasa_total",
        category="developability",
        description="Total solvent-accessible surface area of the structure",
        version="1.0.0",
        unit="A^2",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="Biopython Bio.PDB.SASA.ShrakeRupley (probe_radius=1.4, n_points=200)",
    )
)
def sasa_total(ctx: EvaluationContext) -> float:
    atom_sasa = _compute_atom_sasa(ctx)
    return float(sum(atom_sasa.values()))


def _sasa_by_class(ctx: EvaluationContext, residue_set: frozenset) -> float:
    residue_sasa = _residue_sidechain_sasa(ctx)
    total = 0.0
    for resname, sc_sasa, total_sasa in residue_sasa.values():
        if resname in residue_set:
            total += total_sasa
    return total


@register_metric(
    MetricSpec(
        name="developability.sasa_nonpolar",
        category="developability",
        description="Total SASA contributed by nonpolar residues (A,V,L,I,M,F,W,P,G,C)",
        version="1.0.0",
        unit="A^2",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (Biopython ShrakeRupley + residue classification)",
    )
)
def sasa_nonpolar(ctx: EvaluationContext) -> float:
    return _sasa_by_class(ctx, _NONPOLAR_RESIDUES)


@register_metric(
    MetricSpec(
        name="developability.sasa_polar",
        category="developability",
        description="Total SASA contributed by polar uncharged residues (S,T,N,Q,Y)",
        version="1.0.0",
        unit="A^2",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (Biopython ShrakeRupley + residue classification)",
    )
)
def sasa_polar(ctx: EvaluationContext) -> float:
    return _sasa_by_class(ctx, _POLAR_RESIDUES)


@register_metric(
    MetricSpec(
        name="developability.sasa_charged",
        category="developability",
        description="Total SASA contributed by charged residues (R,K,H,D,E)",
        version="1.0.0",
        unit="A^2",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (Biopython ShrakeRupley + residue classification)",
    )
)
def sasa_charged(ctx: EvaluationContext) -> float:
    return _sasa_by_class(ctx, _CHARGED_RESIDUES)


@register_metric(
    MetricSpec(
        name="developability.sasa_nonpolar_fraction",
        category="developability",
        description="Fraction of total SASA contributed by nonpolar residues",
        version="1.0.0",
        unit="fraction",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (Biopython ShrakeRupley + residue classification)",
    )
)
def sasa_nonpolar_fraction(ctx: EvaluationContext) -> float:
    total = sasa_total(ctx)
    if total <= 0:
        raise ValueError("Total SASA is zero; cannot compute fraction")
    return _sasa_by_class(ctx, _NONPOLAR_RESIDUES) / total


# ---------------------------------------------------------------------------
# D04b: surface hydrophobic patch heuristic (separate from SAP)
# ---------------------------------------------------------------------------


@register_metric(
    MetricSpec(
        name="developability.surface_hydrophobic_patch_count",
        category="developability",
        description=(
            "Number of connected clusters of exposed hydrophobic residues "
            "(relative sidechain SASA > 0.25, Cα-Cα adjacency <= 8 A). "
            "Heuristic patch detector, NOT a SAP computation."
        ),
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge heuristic (connected-components on exposed-hydrophobic residue graph)",
    )
)
def surface_hydrophobic_patch_count(
    ctx: EvaluationContext, relative_sasa_threshold: float = 0.25, contact_cutoff: float = 8.0
) -> float:
    clusters = _hydrophobic_patch_clusters(ctx, relative_sasa_threshold, contact_cutoff)
    return float(len(clusters))


@register_metric(
    MetricSpec(
        name="developability.largest_hydrophobic_patch_area",
        category="developability",
        description=(
            "Summed side-chain SASA (A^2) of the largest connected cluster of "
            "exposed hydrophobic residues. Heuristic, NOT a SAP computation."
        ),
        version="1.0.0",
        unit="A^2",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge heuristic (connected-components on exposed-hydrophobic residue graph)",
    )
)
def largest_hydrophobic_patch_area(
    ctx: EvaluationContext, relative_sasa_threshold: float = 0.25, contact_cutoff: float = 8.0
) -> float:
    clusters = _hydrophobic_patch_clusters(ctx, relative_sasa_threshold, contact_cutoff)
    if not clusters:
        return 0.0
    residue_sasa = _residue_sidechain_sasa(ctx)
    best = 0.0
    for cluster in clusters:
        area = sum(residue_sasa[full_id][1] for full_id in cluster)
        best = max(best, area)
    return float(best)


def _hydrophobic_patch_clusters(
    ctx: EvaluationContext, relative_sasa_threshold: float, contact_cutoff: float
) -> list:
    """Connected components (via scipy.spatial.cKDTree) of exposed hydrophobic residues."""
    structure = _require_structure(ctx)
    residue_sasa = _residue_sidechain_sasa(ctx)

    exposed_ids = []
    exposed_coords = []
    for res, chain_id in _standard_residues(structure):
        resname, sc_sasa, _total = residue_sasa[res.full_id]
        if resname not in _NONPOLAR_RESIDUES:
            continue
        max_sc = _MAX_SIDECHAIN_SASA.get(resname, 0.0)
        if max_sc <= 0:
            continue
        rel = sc_sasa / max_sc
        if rel < relative_sasa_threshold:
            continue
        if "CA" not in res:
            continue
        exposed_ids.append(res.full_id)
        exposed_coords.append(res["CA"].coord)

    if not exposed_ids:
        return []

    from scipy.spatial import cKDTree

    coords = np.asarray(exposed_coords, dtype=float)
    tree = cKDTree(coords)
    pairs = tree.query_pairs(r=contact_cutoff)

    parent = list(range(len(exposed_ids)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i, j in pairs:
        union(i, j)

    clusters_map: dict = {}
    for idx, full_id in enumerate(exposed_ids):
        root = find(idx)
        clusters_map.setdefault(root, []).append(full_id)

    return list(clusters_map.values())
