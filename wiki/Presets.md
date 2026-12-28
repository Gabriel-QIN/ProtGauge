# Presets

A preset is a named bundle of metrics for a common evaluation task. Presets can be passed anywhere a metric list is accepted.

```python
from protgauge import evaluate

results = evaluate(
    sample_id="design_001",
    structure="design_001.pdb",
    metrics="protein_binder",
)
```

```bash
protgauge presets
protgauge score predictions/ --preset protein_binder -o results.csv
```

## Available presets

| Preset | Metrics | Purpose |
|---|---|---|
| `benchmark_default` | 38 | Comprehensive default preset for batch benchmark evaluation (missing inputs are recorded gracefully as missing_input) |
| `developability_basic` | 19 | All currently-implemented developability metrics that require no ML model weights (physicochemical + surface/SASA + liabilities + disulfide). Combines developability_sequence and developability_structure. |
| `developability_full` | 19 | Alias for developability_basic until NetSolP/TMbed/P1 predictors are implemented (see src/protgauge/resources/model_manifest.yaml for their blocked status). Will be extended with developability.netsolp_* and developability.tmbed.* once those predictors land. |
| `developability_sequence` | 9 | Sequence-only developability descriptors: physicochemical properties and sequence-liability motif counts. Requires only a sequence, no structure. |
| `developability_structure` | 10 | Structure-only developability descriptors: SASA composition, surface hydrophobic patches, and disulfide-bond detection. Requires a structure. |
| `full` | 28 | All metrics that can be computed without optional external databases |
| `ligand_binder` | 6 | Small-molecule binding evaluation: pocket RMSD + PoseBusters validity checks |
| `monomer` | 16 | Single-chain structure evaluation: confidence + structure quality + validation |
| `motif_scaffolding` | 9 | Motif scaffolding evaluation: motif RMSD, designability, sequence novelty |
| `protein_binder` | 18 | Protein-protein binder evaluation: confidence, interface quality, designability, validation, developability |
| `structure` | 14 | Reference-structure comparison and validation: RMSD, TM-score, GDT-TS, lDDT, DockQ |

---

## `benchmark_default`

Comprehensive default preset for batch benchmark evaluation (missing inputs are recorded gracefully as missing_input)

| Metric | Registered |
|---|---|
| `confidence.mean_plddt` | yes |
| `confidence.min_plddt` | yes |
| `confidence.plddt_below_50_fraction` | yes |
| `confidence.ptm` | yes |
| `confidence.iptm` | yes |
| `confidence.mean_pae` | yes |
| `confidence.pdockq` | yes |
| `confidence.pdockq2` | yes |
| `confidence.ipsae` | yes |
| `designability.scrmsd` | yes |
| `designability.sc_tm` | yes |
| `designability.designable` | yes |
| `structure.tm_score` | yes |
| `structure.calpha_rmsd` | yes |
| `structure.lddt` | yes |
| `structure.gdt_ts` | yes |
| `structure.dockq` | yes |
| `structure.fnat` | yes |
| `structure.clashscore` | yes |
| `structure.ramachandran_outlier_fraction` | yes |
| `structure.ramachandran_favored_fraction` | yes |
| `structure.chain_break_count` | yes |
| `structure.radius_of_gyration` | yes |
| `structure.contact_order` | yes |
| `structure.helix_fraction` | yes |
| `structure.sheet_fraction` | yes |
| `interface.bsa` | yes |
| `interface.n_contacts` | yes |
| `interface.hbond_count` | yes |
| `interface.salt_bridge_count` | yes |
| `interface.hydrophobic_contact_count` | yes |
| `sequence.length` | yes |
| `sequence.molecular_weight` | yes |
| `sequence.isoelectric_point` | yes |
| `sequence.instability_index` | yes |
| `sequence.gravy` | yes |
| `developability.net_charge` | yes |
| `developability.hydrophobic_fraction` | yes |

---

## `developability_basic`

All currently-implemented developability metrics that require no ML model weights (physicochemical + surface/SASA + liabilities + disulfide). Combines developability_sequence and developability_structure.

| Metric | Registered |
|---|---|
| `developability.net_charge_ph` | yes |
| `developability.hydrophobic_fraction` | yes |
| `developability.cysteine_fraction` | yes |
| `developability.sequence_entropy` | yes |
| `developability.low_complexity_fraction` | yes |
| `developability.cysteine_count` | yes |
| `developability.n_glycosylation_site_count` | yes |
| `developability.oxidation_prone_residue_count` | yes |
| `developability.deamidation_motif_count` | yes |
| `developability.sasa_total` | yes |
| `developability.sasa_nonpolar` | yes |
| `developability.sasa_polar` | yes |
| `developability.sasa_charged` | yes |
| `developability.sasa_nonpolar_fraction` | yes |
| `developability.surface_hydrophobic_patch_count` | yes |
| `developability.largest_hydrophobic_patch_area` | yes |
| `developability.disulfide_count` | yes |
| `developability.unpaired_cysteine_count` | yes |
| `developability.cysteine_missing_sg_count` | yes |

---

## `developability_full`

Alias for developability_basic until NetSolP/TMbed/P1 predictors are implemented (see src/protgauge/resources/model_manifest.yaml for their blocked status). Will be extended with developability.netsolp_* and developability.tmbed.* once those predictors land.

| Metric | Registered |
|---|---|
| `developability.net_charge_ph` | yes |
| `developability.hydrophobic_fraction` | yes |
| `developability.cysteine_fraction` | yes |
| `developability.sequence_entropy` | yes |
| `developability.low_complexity_fraction` | yes |
| `developability.cysteine_count` | yes |
| `developability.n_glycosylation_site_count` | yes |
| `developability.oxidation_prone_residue_count` | yes |
| `developability.deamidation_motif_count` | yes |
| `developability.sasa_total` | yes |
| `developability.sasa_nonpolar` | yes |
| `developability.sasa_polar` | yes |
| `developability.sasa_charged` | yes |
| `developability.sasa_nonpolar_fraction` | yes |
| `developability.surface_hydrophobic_patch_count` | yes |
| `developability.largest_hydrophobic_patch_area` | yes |
| `developability.disulfide_count` | yes |
| `developability.unpaired_cysteine_count` | yes |
| `developability.cysteine_missing_sg_count` | yes |

---

## `developability_sequence`

Sequence-only developability descriptors: physicochemical properties and sequence-liability motif counts. Requires only a sequence, no structure.

| Metric | Registered |
|---|---|
| `developability.net_charge_ph` | yes |
| `developability.hydrophobic_fraction` | yes |
| `developability.cysteine_fraction` | yes |
| `developability.sequence_entropy` | yes |
| `developability.low_complexity_fraction` | yes |
| `developability.cysteine_count` | yes |
| `developability.n_glycosylation_site_count` | yes |
| `developability.oxidation_prone_residue_count` | yes |
| `developability.deamidation_motif_count` | yes |

---

## `developability_structure`

Structure-only developability descriptors: SASA composition, surface hydrophobic patches, and disulfide-bond detection. Requires a structure.

| Metric | Registered |
|---|---|
| `developability.sasa_total` | yes |
| `developability.sasa_nonpolar` | yes |
| `developability.sasa_polar` | yes |
| `developability.sasa_charged` | yes |
| `developability.sasa_nonpolar_fraction` | yes |
| `developability.surface_hydrophobic_patch_count` | yes |
| `developability.largest_hydrophobic_patch_area` | yes |
| `developability.disulfide_count` | yes |
| `developability.unpaired_cysteine_count` | yes |
| `developability.cysteine_missing_sg_count` | yes |

---

## `full`

All metrics that can be computed without optional external databases

| Metric | Registered |
|---|---|
| `confidence.mean_plddt` | yes |
| `confidence.per_residue_plddt` | yes |
| `confidence.min_plddt` | yes |
| `confidence.plddt_below_50_fraction` | yes |
| `confidence.ptm` | yes |
| `confidence.iptm` | yes |
| `confidence.mean_pae` | yes |
| `confidence.pae_interaction` | yes |
| `confidence.pdockq` | yes |
| `confidence.pdockq2` | yes |
| `confidence.ipsae` | yes |
| `sequence.length` | yes |
| `sequence.molecular_weight` | yes |
| `sequence.isoelectric_point` | yes |
| `sequence.instability_index` | yes |
| `sequence.gravy` | yes |
| `sequence.aromaticity` | yes |
| `interface.bsa` | yes |
| `interface.n_contacts` | yes |
| `designability.scrmsd` | yes |
| `designability.sc_tm` | yes |
| `developability.net_charge` | yes |
| `developability.fraction_negative` | yes |
| `developability.fraction_positive` | yes |
| `developability.gravy` | yes |
| `diversity.mean_pairwise_identity` | yes |
| `diversity.sequence_entropy` | yes |
| `diversity.unique_sequences` | yes |

---

## `ligand_binder`

Small-molecule binding evaluation: pocket RMSD + PoseBusters validity checks

| Metric | Registered |
|---|---|
| `confidence.mean_plddt` | yes |
| `confidence.ptm` | yes |
| `ligand.pocket_rmsd` | yes |
| `ligand.pb_valid` | yes |
| `ligand.pb_check_count` | yes |
| `interface.n_contacts` | yes |

---

## `monomer`

Single-chain structure evaluation: confidence + structure quality + validation

| Metric | Registered |
|---|---|
| `confidence.mean_plddt` | yes |
| `confidence.ptm` | yes |
| `confidence.min_plddt` | yes |
| `confidence.plddt_below_50_fraction` | yes |
| `structure.clashscore` | yes |
| `structure.ramachandran_outlier_fraction` | yes |
| `structure.ramachandran_favored_fraction` | yes |
| `structure.chain_break_count` | yes |
| `structure.radius_of_gyration` | yes |
| `structure.helix_fraction` | yes |
| `structure.sheet_fraction` | yes |
| `sequence.length` | yes |
| `sequence.molecular_weight` | yes |
| `sequence.isoelectric_point` | yes |
| `sequence.instability_index` | yes |
| `sequence.gravy` | yes |

---

## `motif_scaffolding`

Motif scaffolding evaluation: motif RMSD, designability, sequence novelty

| Metric | Registered |
|---|---|
| `motif.rmsd` | yes |
| `motif.success_rate` | yes |
| `motif.heavyatom_rmsd` | yes |
| `designability.scrmsd` | yes |
| `designability.sc_tm` | yes |
| `confidence.mean_plddt` | yes |
| `confidence.ptm` | yes |
| `diversity.mean_pairwise_identity` | yes |
| `diversity.sequence_entropy` | yes |

---

## `protein_binder`

Protein-protein binder evaluation: confidence, interface quality, designability, validation, developability

| Metric | Registered |
|---|---|
| `confidence.mean_plddt` | yes |
| `confidence.ptm` | yes |
| `confidence.iptm` | yes |
| `confidence.pdockq` | yes |
| `confidence.pdockq2` | yes |
| `confidence.ipsae` | yes |
| `interface.bsa` | yes |
| `interface.n_contacts` | yes |
| `interface.hbond_count` | yes |
| `interface.salt_bridge_count` | yes |
| `interface.hydrophobic_contact_count` | yes |
| `designability.scrmsd` | yes |
| `designability.sc_tm` | yes |
| `designability.designable` | yes |
| `structure.clashscore` | yes |
| `sequence.length` | yes |
| `developability.net_charge` | yes |
| `developability.gravy` | yes |

---

## `structure`

Reference-structure comparison and validation: RMSD, TM-score, GDT-TS, lDDT, DockQ

| Metric | Registered |
|---|---|
| `structure.backbone_rmsd` | yes |
| `structure.calpha_rmsd` | yes |
| `structure.heavyatom_rmsd` | yes |
| `structure.tm_score` | yes |
| `structure.gdt_ts` | yes |
| `structure.lddt` | yes |
| `structure.dockq` | yes |
| `structure.fnat` | yes |
| `structure.clashscore` | yes |
| `structure.ramachandran_outlier_fraction` | yes |
| `structure.ramachandran_favored_fraction` | yes |
| `structure.chain_break_count` | yes |
| `structure.contact_order` | yes |
| `sequence.identity_to_reference` | yes |

---

## Defining your own preset

```python
from protgauge.presets import Preset, register_preset

register_preset(
    Preset(
        name="my_screen",
        description="In-house binder triage",
        metrics=(
            "confidence.iptm",
            "interface.bsa",
            "developability.net_charge",
        ),
    )
)
```

Unregistered metric names inside a preset are skipped with a warning rather than aborting the run, so a preset stays usable when an optional backend is not installed.
