"""
Structure validation and fold-geometry metrics.

Includes MolProbity-inspired clashscore (cKDTree-accelerated), Ramachandran
favored/outlier fractions computed from backbone phi/psi dihedrals, chain
break detection, and Plaxco relative contact order.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

# Van der Waals radii (Å)
_VDW_RADII = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "Cl": 1.75,
    "CL": 1.75,
    "Br": 1.85,
    "BR": 1.85,
    "I": 1.98,
}


def _first_model(structure):
    if hasattr(structure, "get_models"):
        model = next(structure.get_models(), None)
        if model is None:
            return None
        return model
    return structure


def _compute_vdw_clashes(structure, vdw_buffer: float = 0.4) -> float:
    """
    Compute normalized van der Waals clash score (MolProbity-inspired).

    Uses ``scipy.spatial.cKDTree`` for fast neighbor search and excludes:
    - Atom pairs in the same residue
    - Atom pairs in peptide-bonded adjacent residues on the same chain
    - Disulfide bond SG-SG pairs (1.8-2.3 Å)

    Returns
    -------
    float
        Clashscore: serious clashes per 1000 atoms.
    """
    model = _first_model(structure)
    if model is None:
        return 0.0

    coords: list[np.ndarray] = []
    radii: list[float] = []
    chain_ids: list[str] = []
    res_indices: list[int] = []
    atom_names: list[str] = []

    for chain in model.get_chains():
        seq_idx = 0
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            for atom in residue.get_atoms():
                raw_elem = (getattr(atom, "element", "") or "").strip()
                if not raw_elem:
                    raw_elem = atom.name.strip()[:1]
                elem_upper = raw_elem.upper()
                radius = _VDW_RADII.get(raw_elem, _VDW_RADII.get(elem_upper, 1.70))
                coords.append(atom.coord)
                radii.append(radius)
                chain_ids.append(chain.id)
                res_indices.append(seq_idx)
                atom_names.append(atom.name.strip().upper())
            seq_idx += 1

    n = len(coords)
    if n < 2:
        return 0.0

    coord_arr = np.asarray(coords, dtype=float)
    radii_arr = np.asarray(radii, dtype=float)
    max_cutoff = float(2.0 * radii_arr.max() - vdw_buffer)
    if max_cutoff <= 0.0:
        return 0.0

    tree = cKDTree(coord_arr)
    pairs = tree.query_pairs(r=max_cutoff, output_type="ndarray")
    if len(pairs) == 0:
        return 0.0

    clashes = 0
    for i, j in pairs:
        if chain_ids[i] == chain_ids[j] and abs(res_indices[i] - res_indices[j]) <= 1:
            continue
        dist = float(np.linalg.norm(coord_arr[i] - coord_arr[j]))
        # Exclude covalent disulfide bonds (SG-SG ~2.05 Å)
        if atom_names[i] == "SG" and atom_names[j] == "SG" and 1.8 <= dist <= 2.3:
            continue
        min_dist = radii_arr[i] + radii_arr[j] - vdw_buffer
        if dist < min_dist:
            clashes += 1

    return (clashes * 1000.0) / n


@register_metric(
    MetricSpec(
        name="structure.clashscore",
        category="structure",
        description="Normalized van der Waals clash score per 1000 atoms (MolProbity-inspired)",
        version="2.0.0",
        unit="clashes/1000 atoms",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="MolProbity",
        tags=("validation", "structure"),
    )
)
def clashscore(ctx: EvaluationContext, vdw_buffer: float = 0.4) -> float:
    """Calculate steric clash score (clashes per 1000 atoms, lower is better)."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    return _compute_vdw_clashes(ctx.structure, vdw_buffer=vdw_buffer)


# ---------------------------------------------------------------------------
# Ramachandran classification (Lovell et al. 2003 / MolProbity regions)
# ---------------------------------------------------------------------------


def _in_box(
    phi: float, psi: float, phi_min: float, phi_max: float, psi_min: float, psi_max: float
) -> bool:
    return phi_min <= phi <= phi_max and psi_min <= psi <= psi_max


def _classify_ramachandran(phi_deg: float, psi_deg: float, res_type: str) -> str:
    """Classify (phi, psi) in degrees into 'favored', 'allowed', or 'outlier'.

    ``res_type`` is one of ``'GLY'``, ``'PRO'``, ``'PREPRO'``, or ``'GENERAL'``.
    Uses rectangular envelopes approximating the Lovell et al. (2003) Top500
    98% favored and 99.95% allowed contours.
    """
    if res_type == "GLY":
        # Glycine is nearly symmetric around (0, 0)
        if (
            _in_box(phi_deg, psi_deg, 45, 115, -35, 65)
            or _in_box(phi_deg, psi_deg, -115, -45, -65, 35)
            or _in_box(phi_deg, psi_deg, 100, 180, -180, -135)
            or _in_box(phi_deg, psi_deg, 100, 180, 135, 180)
            or _in_box(phi_deg, psi_deg, -180, -100, -180, -135)
            or _in_box(phi_deg, psi_deg, -180, -100, 135, 180)
        ):
            return "favored"
        if (
            _in_box(phi_deg, psi_deg, 30, 180, -90, 90)
            or _in_box(phi_deg, psi_deg, -180, -30, -90, 90)
            or _in_box(phi_deg, psi_deg, 60, 180, 90, 180)
            or _in_box(phi_deg, psi_deg, 60, 180, -180, -90)
            or _in_box(phi_deg, psi_deg, -180, -60, 90, 180)
            or _in_box(phi_deg, psi_deg, -180, -60, -180, -90)
        ):
            return "allowed"
        return "outlier"

    if res_type == "PRO":
        if _in_box(phi_deg, psi_deg, -85, -45, 120, 175) or _in_box(
            phi_deg, psi_deg, -85, -45, -50, 10
        ):
            return "favored"
        if _in_box(phi_deg, psi_deg, -100, -30, -70, 30) or _in_box(
            phi_deg, psi_deg, -100, -30, 100, 180
        ):
            return "allowed"
        if _in_box(phi_deg, psi_deg, -100, -30, -180, -160):
            return "allowed"
        return "outlier"

    if res_type == "PREPRO":
        if (
            _in_box(phi_deg, psi_deg, -155, -50, 100, 180)
            or _in_box(phi_deg, psi_deg, -155, -50, -180, -160)
            or _in_box(phi_deg, psi_deg, -105, -40, -60, 5)
            or _in_box(phi_deg, psi_deg, 40, 80, 10, 75)
        ):
            return "favored"
        if (
            _in_box(phi_deg, psi_deg, -180, -35, 65, 180)
            or _in_box(phi_deg, psi_deg, -180, -35, -180, -140)
            or _in_box(phi_deg, psi_deg, -135, -30, -75, 45)
            or _in_box(phi_deg, psi_deg, 30, 105, -20, 95)
        ):
            return "allowed"
        return "outlier"

    # GENERAL residue
    if (
        _in_box(phi_deg, psi_deg, -165, -45, 95, 180)
        or _in_box(phi_deg, psi_deg, -165, -45, -180, -155)
        or _in_box(phi_deg, psi_deg, -110, -40, -65, 5)
        or _in_box(phi_deg, psi_deg, 38, 82, 10, 75)
    ):
        return "favored"
    if (
        _in_box(phi_deg, psi_deg, -180, -35, 50, 180)
        or _in_box(phi_deg, psi_deg, -180, -35, -180, -135)
        or _in_box(phi_deg, psi_deg, -145, -25, -80, 50)
        or _in_box(phi_deg, psi_deg, 25, 110, -25, 100)
        or _in_box(phi_deg, psi_deg, -180, -135, -80, 0)
    ):
        return "allowed"
    return "outlier"


def _compute_rama_stats(structure) -> tuple[int, int, int, int]:
    """Return ``(favored_count, allowed_count, outlier_count, total_evaluated)``."""
    try:
        from Bio.PDB.Polypeptide import PPBuilder
    except ImportError:
        raise DependencyNotInstalledError("biopython", extra="bio") from None

    model = _first_model(structure)
    if model is None:
        return 0, 0, 0, 0

    favored = 0
    allowed = 0
    outlier = 0
    total = 0

    for peptide in PPBuilder().build_peptides(model):
        residues = list(peptide)
        phi_psi_list = peptide.get_phi_psi_list()
        n = len(residues)
        for i, (res, (phi, psi)) in enumerate(zip(residues, phi_psi_list)):
            if phi is None or psi is None:
                continue
            resname = res.get_resname().strip().upper()
            next_resname = residues[i + 1].get_resname().strip().upper() if i + 1 < n else ""
            if resname == "GLY":
                res_type = "GLY"
            elif resname == "PRO":
                res_type = "PRO"
            elif next_resname == "PRO":
                res_type = "PREPRO"
            else:
                res_type = "GENERAL"

            phi_deg = math.degrees(phi)
            psi_deg = math.degrees(psi)
            cls = _classify_ramachandran(phi_deg, psi_deg, res_type)
            total += 1
            if cls == "favored":
                favored += 1
            elif cls == "allowed":
                allowed += 1
            else:
                outlier += 1

    return favored, allowed, outlier, total


def _compute_rama_outliers(structure) -> tuple[int, int]:
    """Return ``(outlier_count, total_evaluated_residues)``."""
    _, _, outlier, total = _compute_rama_stats(structure)
    return outlier, total


@register_metric(
    MetricSpec(
        name="structure.ramachandran_outlier_fraction",
        category="structure",
        description="Fraction of residues outside favored/allowed Ramachandran regions",
        version="2.0.0",
        unit="fraction",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="MolProbity / Lovell et al. 2003",
        tags=("validation", "structure"),
    )
)
def ramachandran_outlier_fraction(ctx: EvaluationContext) -> float:
    """Fraction of evaluated internal residues in Ramachandran outlier regions (0-1)."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    outliers, total = _compute_rama_outliers(ctx.structure)
    return float(outliers) / total if total > 0 else 0.0


@register_metric(
    MetricSpec(
        name="structure.ramachandran_favored_fraction",
        category="structure",
        description="Fraction of residues in favored Ramachandran regions",
        version="1.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="MolProbity / Lovell et al. 2003",
        tags=("validation", "structure"),
    )
)
def ramachandran_favored_fraction(ctx: EvaluationContext) -> float:
    """Fraction of evaluated internal residues in favored Ramachandran regions (0-1)."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    favored, _, _, total = _compute_rama_stats(ctx.structure)
    return float(favored) / total if total > 0 else 0.0


# ---------------------------------------------------------------------------
# Chain breaks & Relative Contact Order
# ---------------------------------------------------------------------------


@register_metric(
    MetricSpec(
        name="structure.chain_break_count",
        category="structure",
        description="Number of consecutive intra-chain CA-CA distances exceeding max_ca_dist (4.2 A)",
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge / Standard geometry validation",
        tags=("validation", "structure"),
    )
)
def chain_break_count(ctx: EvaluationContext, max_ca_dist: float = 4.2) -> float:
    """Count backbone chain breaks where adjacent CA atoms are > ``max_ca_dist`` Å apart."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    model = _first_model(ctx.structure)
    if model is None:
        return 0.0

    breaks = 0
    for chain in model.get_chains():
        prev_ca = None
        for res in chain.get_residues():
            if res.id[0] != " " or "CA" not in res:
                continue
            ca = res["CA"].coord
            if prev_ca is not None:
                if float(np.linalg.norm(ca - prev_ca)) > max_ca_dist:
                    breaks += 1
            prev_ca = ca
    return float(breaks)


@register_metric(
    MetricSpec(
        name="structure.contact_order",
        category="structure",
        description="Relative contact order (Plaxco et al. 1998) for protein backbone fold topology",
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="Plaxco, Simons & Baker 1998 (JMB 277:985-994)",
        tags=("geometry", "structure"),
    )
)
def contact_order(ctx: EvaluationContext, cutoff: float = 6.0) -> float:
    """Compute relative contact order (RCO) using heavy atoms across residues.

    ``RCO = (1 / (L * N)) * sum(|i - j|)`` over contacting residue pairs with
    heavy-atom minimum distance < ``cutoff`` Å and ``|i - j| >= 1``.
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    model = _first_model(ctx.structure)
    if model is None:
        return 0.0

    coords: list[np.ndarray] = []
    res_ids: list[int] = []
    seq_len = 0

    for chain in model.get_chains():
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            has_heavy = False
            for atom in res.get_atoms():
                elem = (getattr(atom, "element", "") or "").strip().upper()
                if elem == "H" or (not elem and atom.name.strip().startswith("H")):
                    continue
                coords.append(atom.coord)
                res_ids.append(seq_len)
                has_heavy = True
            if has_heavy:
                seq_len += 1

    if seq_len < 2 or not coords:
        return 0.0

    tree = cKDTree(np.asarray(coords, dtype=float))
    pairs = tree.query_pairs(r=cutoff, output_type="ndarray")
    if len(pairs) == 0:
        return 0.0

    contact_pairs: set[tuple[int, int]] = set()
    for i, j in pairs:
        ri = res_ids[i]
        rj = res_ids[j]
        if ri != rj:
            a, b = (ri, rj) if ri < rj else (rj, ri)
            contact_pairs.add((a, b))

    if not contact_pairs:
        return 0.0

    total_sep = sum(b - a for a, b in contact_pairs)
    return float(total_sep) / (len(contact_pairs) * seq_len)
