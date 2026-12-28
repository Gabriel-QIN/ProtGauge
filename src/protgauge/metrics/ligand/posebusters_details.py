"""
Extended PoseBusters details metric.

Wraps PoseBusters to provide detailed per-check results.
"""

from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="ligand.posebusters_details",
        category="ligand",
        description="Detailed PoseBusters check results",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("ligand",),
        scope="ligand",
        source="PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters)",
        tags=("ligand", "posebusters", "validation"),
    )
)
def posebusters_details(ctx: EvaluationContext) -> dict[str, bool | int | dict]:
    """
    Run PoseBusters and return detailed per-check results.

    Returns dict with keys:
    - chem_valid (bool): SMILES validity and chemical structure
    - stereo_valid (bool): Stereochemistry valid
    - bond_length_valid (bool): Bond lengths within chemical range
    - bond_angle_valid (bool): Bond angles reasonable
    - planarity_valid (bool): Aromatic ring planarity
    - clash_intra (int): Intramolecular steric clashes
    - clash_inter (int): Intermolecular clashes (ligand-protein)
    - other_checks (dict): Additional check results

    Returns: dict[str, bool | int | dict]
    """
    try:
        from posebusters import PoseBusters
    except ImportError as exc:
        raise DependencyNotInstalledError("posebusters", "ligand.posebusters_details") from exc

    mol = ctx.ligand
    if mol is None:
        raise ValueError("ligand.posebusters_details requires ligand")

    buster = PoseBusters(config="mol")

    # Run full report to get detailed results
    try:
        df = buster.bust([mol], full_report=True)
    except TypeError:
        # Older API: bust takes a file path
        import os
        import tempfile

        from rdkit.Chem import AllChem

        with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as tmp:
            path = tmp.name
        try:
            w = AllChem.SDWriter(path)
            w.write(mol)
            w.close()
            df = buster.bust([path], full_report=True)
        finally:
            os.unlink(path)

    # Extract results from DataFrame
    details = {
        "chem_valid": bool(df.get("chem_valid", [True])[0]),
        "stereo_valid": bool(df.get("stereo_valid", [True])[0]),
        "bond_length_valid": bool(df.get("bond_length_valid", [True])[0]),
        "bond_angle_valid": bool(df.get("bond_angle_valid", [True])[0]),
        "planarity_valid": bool(df.get("planarity_valid", [True])[0]),
        "clash_intra": int(df.get("clash_intra", [0])[0] or 0),
        "clash_inter": int(df.get("clash_inter", [0])[0] or 0),
        "other_checks": {},
    }

    # Add any other checks
    for col in df.columns:
        if col not in details and col not in [
            "chem_valid",
            "stereo_valid",
            "bond_length_valid",
            "bond_angle_valid",
            "planarity_valid",
            "clash_intra",
            "clash_inter",
        ]:
            val = df[col].iloc[0] if len(df) > 0 else None
            if isinstance(val, (bool, int, float)):
                details["other_checks"][col] = val

    return details
