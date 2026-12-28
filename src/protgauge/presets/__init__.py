"""Evaluation presets: named collections of metrics + default parameters.

A preset selects which metrics to run and optionally sets default parameters
in EvaluationContext.properties. It does NOT contain algorithm logic.

Usage::

    from protgauge.presets import load_preset
    preset = load_preset("protein_binder")
    # preset.metrics -> list[str]
    # preset.parameters -> dict
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Preset:
    """Named set of metrics and default parameters."""

    name: str
    description: str
    metrics: tuple[str, ...]
    parameters: dict = field(default_factory=dict)


_PRESETS: dict[str, Preset] = {}


def register_preset(preset: Preset) -> Preset:
    _PRESETS[preset.name] = preset
    return preset


def load_preset(name: str) -> Preset:
    """Return preset by name. Raises KeyError if not found."""
    if name not in _PRESETS:
        available = ", ".join(sorted(_PRESETS))
        raise KeyError(f"Unknown preset {name!r}. Available: {available}")
    return _PRESETS[name]


def list_presets() -> list[str]:
    return sorted(_PRESETS)


# ---------------------------------------------------------------------------
# Built-in presets
# ---------------------------------------------------------------------------

register_preset(
    Preset(
        name="monomer",
        description="Single-chain structure evaluation: confidence + structure quality + validation",
        metrics=(
            "confidence.mean_plddt",
            "confidence.ptm",
            "confidence.min_plddt",
            "confidence.plddt_below_50_fraction",
            "structure.clashscore",
            "structure.ramachandran_outlier_fraction",
            "structure.ramachandran_favored_fraction",
            "structure.chain_break_count",
            "structure.radius_of_gyration",
            "structure.helix_fraction",
            "structure.sheet_fraction",
            "sequence.length",
            "sequence.molecular_weight",
            "sequence.isoelectric_point",
            "sequence.instability_index",
            "sequence.gravy",
        ),
    )
)

register_preset(
    Preset(
        name="protein_binder",
        description=(
            "Protein-protein binder evaluation: confidence, interface quality, "
            "designability, validation, developability"
        ),
        metrics=(
            "confidence.mean_plddt",
            "confidence.ptm",
            "confidence.iptm",
            "confidence.pdockq",
            "confidence.pdockq2",
            "confidence.ipsae",
            "interface.bsa",
            "interface.n_contacts",
            "interface.hbond_count",
            "interface.salt_bridge_count",
            "interface.hydrophobic_contact_count",
            "designability.scrmsd",
            "designability.sc_tm",
            "designability.designable",
            "structure.clashscore",
            "sequence.length",
            "developability.net_charge",
            "developability.gravy",
        ),
    )
)

register_preset(
    Preset(
        name="structure",
        description=(
            "Reference-structure comparison and validation: RMSD, TM-score, GDT-TS, lDDT, DockQ"
        ),
        metrics=(
            "structure.backbone_rmsd",
            "structure.calpha_rmsd",
            "structure.heavyatom_rmsd",
            "structure.tm_score",
            "structure.gdt_ts",
            "structure.lddt",
            "structure.dockq",
            "structure.fnat",
            "structure.clashscore",
            "structure.ramachandran_outlier_fraction",
            "structure.ramachandran_favored_fraction",
            "structure.chain_break_count",
            "structure.contact_order",
            "sequence.identity_to_reference",
        ),
    )
)

register_preset(
    Preset(
        name="benchmark_default",
        description=(
            "Comprehensive default preset for batch benchmark evaluation "
            "(missing inputs are recorded gracefully as missing_input)"
        ),
        metrics=(
            "confidence.mean_plddt",
            "confidence.min_plddt",
            "confidence.plddt_below_50_fraction",
            "confidence.ptm",
            "confidence.iptm",
            "confidence.mean_pae",
            "confidence.pdockq",
            "confidence.pdockq2",
            "confidence.ipsae",
            "designability.scrmsd",
            "designability.sc_tm",
            "designability.designable",
            "structure.tm_score",
            "structure.calpha_rmsd",
            "structure.lddt",
            "structure.gdt_ts",
            "structure.dockq",
            "structure.fnat",
            "structure.clashscore",
            "structure.ramachandran_outlier_fraction",
            "structure.ramachandran_favored_fraction",
            "structure.chain_break_count",
            "structure.radius_of_gyration",
            "structure.contact_order",
            "structure.helix_fraction",
            "structure.sheet_fraction",
            "interface.bsa",
            "interface.n_contacts",
            "interface.hbond_count",
            "interface.salt_bridge_count",
            "interface.hydrophobic_contact_count",
            "sequence.length",
            "sequence.molecular_weight",
            "sequence.isoelectric_point",
            "sequence.instability_index",
            "sequence.gravy",
            "developability.net_charge",
            "developability.hydrophobic_fraction",
        ),
    )
)

register_preset(
    Preset(
        name="ligand_binder",
        description=(
            "Small-molecule binding evaluation: pocket RMSD + PoseBusters validity checks"
        ),
        metrics=(
            "confidence.mean_plddt",
            "confidence.ptm",
            "ligand.pocket_rmsd",
            "ligand.pb_valid",
            "ligand.pb_check_count",
            "interface.n_contacts",
        ),
    )
)

register_preset(
    Preset(
        name="motif_scaffolding",
        description=("Motif scaffolding evaluation: motif RMSD, designability, sequence novelty"),
        metrics=(
            "motif.rmsd",
            "motif.success_rate",
            "motif.heavyatom_rmsd",
            "designability.scrmsd",
            "designability.sc_tm",
            "confidence.mean_plddt",
            "confidence.ptm",
            "diversity.mean_pairwise_identity",
            "diversity.sequence_entropy",
        ),
        parameters={"motif.rmsd_threshold": 1.0},
    )
)

register_preset(
    Preset(
        name="full",
        description="All metrics that can be computed without optional external databases",
        metrics=(
            "confidence.mean_plddt",
            "confidence.per_residue_plddt",
            "confidence.min_plddt",
            "confidence.plddt_below_50_fraction",
            "confidence.ptm",
            "confidence.iptm",
            "confidence.mean_pae",
            "confidence.pae_interaction",
            "confidence.pdockq",
            "confidence.pdockq2",
            "confidence.ipsae",
            "sequence.length",
            "sequence.molecular_weight",
            "sequence.isoelectric_point",
            "sequence.instability_index",
            "sequence.gravy",
            "sequence.aromaticity",
            "interface.bsa",
            "interface.n_contacts",
            "designability.scrmsd",
            "designability.sc_tm",
            "developability.net_charge",
            "developability.fraction_negative",
            "developability.fraction_positive",
            "developability.gravy",
            "diversity.mean_pairwise_identity",
            "diversity.sequence_entropy",
            "diversity.unique_sequences",
        ),
    )
)

# ---------------------------------------------------------------------------
# Developability presets (D03/D04/D06). Only metrics with a real,
# implemented backend are listed — no NetSolP/TMbed/P1-predictor entries
# until those predictors are actually implemented (see
# src/protgauge/resources/model_manifest.yaml for their blocked status).
# No composite "pass/fail" score is computed; each metric is reported
# individually per the handoff's explicit instruction.
# ---------------------------------------------------------------------------

register_preset(
    Preset(
        name="developability_sequence",
        description=(
            "Sequence-only developability descriptors: physicochemical "
            "properties and sequence-liability motif counts. Requires only "
            "a sequence, no structure."
        ),
        metrics=(
            "developability.net_charge_ph",
            "developability.hydrophobic_fraction",
            "developability.cysteine_fraction",
            "developability.sequence_entropy",
            "developability.low_complexity_fraction",
            "developability.cysteine_count",
            "developability.n_glycosylation_site_count",
            "developability.oxidation_prone_residue_count",
            "developability.deamidation_motif_count",
        ),
    )
)

register_preset(
    Preset(
        name="developability_structure",
        description=(
            "Structure-only developability descriptors: "
            "SASA composition, surface hydrophobic patches, and disulfide-bond detection. "
            "Requires a structure."
        ),
        metrics=(
            "developability.sasa_total",
            "developability.sasa_nonpolar",
            "developability.sasa_polar",
            "developability.sasa_charged",
            "developability.sasa_nonpolar_fraction",
            "developability.surface_hydrophobic_patch_count",
            "developability.largest_hydrophobic_patch_area",
            "developability.disulfide_count",
            "developability.unpaired_cysteine_count",
            "developability.cysteine_missing_sg_count",
        ),
    )
)

register_preset(
    Preset(
        name="developability_basic",
        description=(
            "All currently-implemented developability metrics that require "
            "no ML model weights (physicochemical + surface/SASA + "
            "liabilities + disulfide). Combines developability_sequence and "
            "developability_structure."
        ),
        metrics=tuple(
            load_preset("developability_sequence").metrics
            + load_preset("developability_structure").metrics
        ),
    )
)

register_preset(
    Preset(
        name="developability_full",
        description=(
            "Alias for developability_basic until NetSolP/TMbed/P1 predictors "
            "are implemented (see src/protgauge/resources/model_manifest.yaml "
            "for their blocked status). Will be extended with "
            "developability.netsolp_* and developability.tmbed.* once those "
            "predictors land."
        ),
        metrics=load_preset("developability_basic").metrics,
    )
)
