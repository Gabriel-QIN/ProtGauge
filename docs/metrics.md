# ProtGauge Metrics Reference

Complete list of 144 metrics in ProtGauge v1.1.0, organized by category.

> **Note**: This reference was last updated for ProtGauge v1.1.0 (2026-12-01).
> Run `protgauge metrics list` to see the current metrics in your installation.

## Quick Stats

- **Total Metrics**: 144 (from 111, +33 new)
- **Categories**: 15
- **Category Breakdown**:
  - Confidence: 30 (from 18, +12 new)
  - Structure: 19 (from 11, +8 new)
  - Interface: 10 (from 5, +5 new)
  - Ligand: 16 (from 8, +8 new)
  - Developability: 25 (from 15, +10 new)
  - Metal: 2 (new category)
  - Catalysis: 2 (new category)
  - Designability, Diversity, Motif, Novelty, Consensus, Specificity, Sequence, Nucleic Acid: unchanged

---

## Sequence Metrics (11 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `sequence.length` | Sequence length | residues | none | Biopython |
| `sequence.molecular_weight` | Molecular weight | Da | none | Biopython |
| `sequence.isoelectric_point` | Isoelectric point | pH | none | Biopython |
| `sequence.instability_index` | Guruprasad instability index | | ↓ lower | Biopython |
| `sequence.gravy` | GRAVY hydrophobicity | | none | Biopython |
| `sequence.aromaticity` | Fraction aromatic residues | | none | Biopython |
| `sequence.molar_extinction_coefficient` | Molar extinction at 280nm | M⁻¹cm⁻¹ | none | Biopython |
| `sequence.identity_to_reference` | Sequence identity vs reference | % | ↑ higher | Standard alignment |
| `sequence.recovery` | Sequence recovery (correctly designed) | % | ↑ higher | PXDesignBench |
| `sequence.identity` | Pairwise sequence identity | % | none | Standard alignment |
| `sequence.blosum_similarity` | BLOSUM62-weighted similarity | score | ↑ higher | BLOSUM62 matrix |

## Confidence Metrics (30 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `confidence.mean_plddt` | Mean per-residue pLDDT | | ↑ higher | AlphaFold |
| `confidence.per_residue_plddt` | Per-residue pLDDT array | | ↑ higher | AlphaFold |
| `confidence.min_plddt` | Minimum pLDDT | | ↑ higher | AlphaFold |
| `confidence.plddt_below_50_fraction` | Fraction pLDDT < 50 | | ↓ lower | AlphaFold |
| `confidence.mean_pae` | Mean predicted aligned error | Å | ↓ lower | AlphaFold |
| `confidence.pae_interaction` | Interface PAE (binder→target) | Å | ↓ lower | FoldMetrics |
| `confidence.pae_interaction_symmetric` | Symmetric interface PAE | Å | ↓ lower | FoldMetrics |
| `confidence.pae_symmetrized` | Mean of PAE(i,j) and PAE(j,i) | Å | ↓ lower | FoldMetrics |
| `confidence.pae_contacts` | Predicted interface contacts | count | ↑ higher | FoldMetrics |
| `confidence.interface_pae_min` | Minimum interface PAE | Å | ↓ lower | FoldMetrics |
| `confidence.interface_pae_max` | Maximum interface PAE | Å | ↓ lower | FoldMetrics |
| `confidence.ptm` | Predicted TM-score (whole-chain) | | ↑ higher | AlphaFold |
| `confidence.iptm` | Interface predicted TM-score | | ↑ higher | AlphaFold-Multimer |
| `confidence.ranking_confidence` | [FIXED v1.1.0] 0.8×ipTM + 0.2×pTM (AF-Multimer specific) | | ↑ higher | AlphaFold-Multimer |
| `confidence.pdockq` | pDockQ docking confidence | | ↑ higher | Bryant et al. 2022 |
| `confidence.pdockq2` | [FIXED v1.1.0] Multi-variate regression model for interface prediction | | ↑ higher | Zhu et al. 2023 |
| `confidence.ipsae` | [FIXED v1.1.0] Simplified ipSAE (deprecated, use ipsae2) | Å | ↓ lower | Tsukiyama et al. 2024 |
| `confidence.ipsae2` | [FIXED v1.1.0] ipSAE2: official TM-score-style interface score, 0-1 scale | | ↑ higher | DunbrackLab/IPSAE2 (verified) |
| `confidence.chain_plddt` | Per-chain mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.binder_plddt` | Binder chain mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.target_plddt` | Target chain mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.interface_plddt` | Interface region mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.pocket_plddt` | Pocket residue mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.motif_plddt` | Motif region mean pLDDT | | ↑ higher | FoldMetrics |
| `confidence.lis` | Ligand-interaction score (PAE-based) | | ↑ higher | FoldMetrics |
| `confidence.ipsae_asymmetric` | Directional interface score (chain A→B) | | ↑ higher | FoldMetrics |
| `confidence.chain_pair_iptm` | ipTM between specific chain pairs | | ↑ higher | FoldMetrics |
| `confidence.native_ranking_score` | Native complex ranking score | | ↑ higher | FoldMetrics |
| `confidence.interface_pae_matrix` | Full interface PAE matrix | | none | FoldMetrics |
| `confidence.plddt_variance_per_chain` | Per-chain pLDDT variance | | ↓ lower | FoldMetrics |

## Structure Metrics (19 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `structure.backbone_rmsd` | Backbone RMSD (N,CA,C,O) | Å | ↓ lower | Kabsch algorithm |
| `structure.calpha_rmsd` | Cα RMSD | Å | ↓ lower | Kabsch algorithm |
| `structure.heavyatom_rmsd` | All-heavy-atom RMSD | Å | ↓ lower | Kabsch algorithm |
| `structure.tm_score` | TM-score | [0,1] | ↑ higher | Zhang & Skolnick 2004 |
| `structure.lddt` | lDDT global score | [0,100] | ↑ higher | Mariani et al. 2013 |
| `structure.lddt_per_residue` | Per-residue lDDT | [0,100] | ↑ higher | Mariani et al. 2013 |
| `structure.gdt_ts` | GDT-TS (1,2,4,8Å) | % | ↑ higher | Zemla 2003 |
| `structure.gdt_ha` | GDT-HA (0.5,1,2,4Å) | % | ↑ higher | Zemla 2003 |
| `structure.gdt_1a` | GDT @ 1Å | % | ↑ higher | Zemla 2003 |
| `structure.dockq` | DockQ combined score | [0,1] | ↑ higher | Basu & Wallner 2016 |
| `structure.fnat` | Fraction of native contacts | [0,1] | ↑ higher | CAPRI metrics |
| `structure.sasa_total` | Total solvent-accessible surface area | Ų | ↑ higher | Biotite/FreeSASA |
| `structure.radius_of_gyration` | Radius of gyration | Å | none | Molecular geometry |
| `structure.secondary_structure` | Per-residue secondary structure code (0=loop, 1=helix, 2=sheet), one row per residue | code | none | phi/psi Ramachandran assignment (Biopython) |
| `structure.helix_fraction` | Fraction residues in α-helix | [0,1] | none | phi/psi Ramachandran assignment (Biopython) |
| `structure.sheet_fraction` | Fraction residues in β-sheet | [0,1] | none | phi/psi Ramachandran assignment (Biopython) |
| `structure.loop_fraction` | Fraction residues in loop / coil | [0,1] | none | phi/psi Ramachandran assignment (Biopython) |
| `structure.clashscore` | Steric clash score per 1000 atoms | | ↓ lower | MolProbity |
| `structure.ramachandran_outlier_fraction` | Dihedral angle outlier fraction | [0,1] | ↓ lower | MolProbity |
| `structure.sasa_per_residue` | Per-residue SASA values | Ų | none | Biotite/FreeSASA |

## Interface Metrics (10 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `interface.bsa` | [FIXED v1.1.0] Buried surface area | Ų | ↑ higher | DSSP/SASA |
| `interface.n_contacts` | Number of interface contacts | count | ↑ higher | Distance-based |
| `interface.shape_complementarity` | Shape complementarity (Sc) | [0,1] | ↑ higher | BoltzGen / Lawrence & Colman 1993 |
| `interface.packing_density` | [FIXED v1.1.0] Interface packing density | atoms/Ų | ↑ higher | BindCraft |
| `interface.hotspot_fraction` | Fraction of hotspot residues | [0,1] | ↑ higher | BindCraft |
| `interface.irmsd` | Interface RMSD (DockQ-based) | Å | ↓ lower | DockQ v2 |
| `interface.lrmsd` | Ligand RMSD (DockQ-based) | Å | ↓ lower | DockQ v2 |
| `interface.fnat` | Fraction of native contacts | [0,1] | ↑ higher | CAPRI metrics |
| `interface.hbond_count` | Hydrogen bond count with angle constraint | count | ↑ higher | ProLIF geometric |
| `interface.lddt` | Interface region lDDT | [0,100] | ↑ higher | Mariani et al. 2013 |

## Ligand Metrics (16 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `ligand.pocket_rmsd` | Ligand pocket RMSD | Å | ↓ lower | PXMeter |
| `ligand.pb_valid` | PoseBusters all-checks passed | bool | ↑ higher | PoseBusters |
| `ligand.pb_check_count` | PoseBusters checks passed | count | ↑ higher | PoseBusters |
| `ligand.hbond_count` | [FIXED v1.1.0] Hydrogen bonds with angle constraint (D-H···A ≥ 120°) | count | ↑ higher | ProLIF geometric |
| `ligand.hydrophobic_contacts` | Hydrophobic contacts (C-C < 4.5Å) | count | ↑ higher | ProLIF geometric |
| `ligand.pi_stacking` | [FIXED v1.1.0] π-π stacking with angle constraint (Theta ≤ 30°) | count | ↑ higher | ProLIF geometric |
| `ligand.ionic_interactions` | Ionic/salt bridges (< 4.5Å) | count | ↑ higher | ProLIF geometric |
| `ligand.interaction_fingerprint` | Interaction vector [H,Hyd,π,Ion] | - | none | ProLIF geometric |
| `ligand.rmsd` | Ligand heavy-atom RMSD to reference | Å | ↓ lower | PXMeter |
| `ligand.lddt_pli` | Protein-ligand interface lDDT | [0,100] | ↑ higher | PXMeter |
| `ligand.pocket_volume` | Ligand pocket volume | Ų | none | Geometry calculation |
| `ligand.contact_residue_count` | Residues contacting ligand | count | ↑ higher | Distance-based |
| `ligand.clash_count` | Steric clashes with protein | count | ↓ lower | vdW geometry |
| `ligand.cation_pi_count` | Cation-π interactions | count | ↑ higher | ProLIF geometric |
| `ligand.halogen_bond_count` | Halogen bonds | count | ↑ higher | ProLIF geometric |
| `ligand.posebusters_details` | Per-check PoseBusters results | dict | none | PoseBusters |

**Implementation**: ProLIF metrics use simplified geometric criteria (distance-based). Full angle-dependent detection requires the ProLIF library. Requires RDKit and Bio.PDB/gemmi.

## Motif Metrics (6 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `motif.rmsd` | Motif backbone RMSD | Å | ↓ lower | Scaffold-Lab |
| `motif.success_rate` | Motif RMSD < threshold | [0,1] | ↑ higher | Scaffold-Lab |
| `motif.heavyatom_rmsd` | Motif all-heavy RMSD | Å | ↓ lower | Scaffold-Lab |
| `motif.motif_rmsd` | Functional motif Cα RMSD | Å | ↓ lower | Scaffold-Lab |
| `motif.motif_lddt` | Motif lDDT | [0,100] | ↑ higher | Scaffold-Lab |
| `motif.chi_deviation` | Mean chi angle deviation | degrees | ↓ lower | Scaffold-Lab (stub) |

## Diversity Metrics (6 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `diversity.mean_pairwise_identity` | Mean pairwise sequence identity | [0,1] | ↓ lower | Scaffold-Lab |
| `diversity.sequence_entropy` | Per-position Shannon entropy | bits | ↑ higher | Scaffold-Lab |
| `diversity.unique_sequences` | Unique sequence count | count | ↑ higher | Scaffold-Lab |
| `diversity.pairwise_sequence_diversity` | Mean pairwise diversity (1-ID) | [0,1] | ↑ higher | Scaffold-Lab |
| `diversity.pairwise_structure_diversity` | Mean pairwise Cα RMSD | Å | ↑ higher | Scaffold-Lab |
| `diversity.cluster_coverage` | Number of distinct clusters | count | ↑ higher | Scaffold-Lab |

## Novelty Metrics (5 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `novelty.max_identity_to_pdb` | Max PDB sequence identity | [0,1] | ↓ lower | MMseqs2 search |
| `novelty.is_novel` | Identity < threshold (0.3) | bool | ↑ higher | Standard cutoff |
| `novelty.sequence_novelty` | 1 - max BLAST identity | [0,1] | ↑ higher | BLAST/MMseqs2 |
| `novelty.structure_novelty` | 1 - max TM-score to PDB | [0,1] | ↑ higher | TM-align |
| `novelty.combined_novelty` | Geometric mean of seq+struct | [0,1] | ↑ higher | Combined metric |

## Specificity Metrics (5 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `specificity.selectivity` | On-target minus mean off-target | | ↑ higher | ProtDBench |
| `specificity.interface_gap` | On vs best off-target gap | | ↑ higher | ProtDBench |
| `specificity.off_target_score` | Max predicted off-target affinity | | ↓ lower | ProtDBench |
| `specificity.specificity_ratio` | Target / max off-target | | ↑ higher | ProtDBench |
| `specificity.promiscuity_index` | Number of off-target hits | count | ↓ lower | ProtDBench |

## Designability Metrics (2 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `designability.scrmsd` | Self-consistency RMSD | Å | ↓ lower | PXDesignBench |
| `designability.sc_tm` | Self-consistency TM-score | [0,1] | ↑ higher | PXDesignBench |

## Developability Metrics (25 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `developability.net_charge` | Net charge at pH 7 | e | none | Biopython |
| `developability.net_charge_ph` | Net charge (configurable pH) | e | none | Biopython |
| `developability.hydrophobic_fraction` | Fraction hydrophobic residues | [0,1] | none | ProtParam |
| `developability.cysteine_fraction` | Fraction cysteine residues | [0,1] | ↓ lower | Biopython |
| `developability.amino_acid_composition` | Per-residue amino acid counts | profile | none | Biopython |
| `developability.sequence_entropy` | Shannon entropy of AA composition | bits | ↓ lower | Information theory |
| `developability.low_complexity_fraction` | Low-complexity regions (SEG) | [0,1] | ↓ lower | SEG algorithm |
| `developability.sasa_total` | Total solvent-accessible surface area | Ų | ↑ higher | Biotite/FreeSASA |
| `developability.sasa_nonpolar` | Nonpolar SASA | Ų | ↓ lower | Biotite/FreeSASA |
| `developability.sasa_polar` | Polar SASA | Ų | ↑ higher | Biotite/FreeSASA |
| `developability.sasa_charged` | Charged SASA | Ų | ↑ higher | Biotite/FreeSASA |
| `developability.sasa_nonpolar_fraction` | Nonpolar fraction of SASA | [0,1] | ↓ lower | Biotite/FreeSASA |
| `developability.surface_hydrophobic_patch_count` | Number of hydrophobic patches | count | ↓ lower | Surface analysis |
| `developability.largest_hydrophobic_patch_area` | Area of largest hydrophobic patch | Ų | ↓ lower | Surface analysis |
| `developability.disulfide_count` | Number of disulfide bonds | count | ↑ higher | Structure analysis |
| `developability.unpaired_cysteine_count` | Cysteines without disulfide partners | count | ↓ lower | Structure analysis |
| `developability.cysteine_missing_sg_count` | Cysteines with missing SG atoms | count | ↓ lower | Structure analysis |
| `developability.n_glycosylation_motif_count` | N-X-S/T motifs (X≠P) | count | none | Sequence motif |
| `developability.deamidation_motif_count` | N-G or N-S motifs | count | ↓ lower | Sequence motif |
| `developability.oxidation_prone_residue_count` | Methionine + Tryptophan count | count | ↓ lower | Amino acid composition |
| `developability.disulfide_pair_list` | List of disulfide residue pairs | list | none | Structure analysis |
| `developability.cavity_volume` | Largest internal cavity volume | Ų | ↓ lower | Structure analysis |
| `developability.packing_density` | Core packing density | atoms/Ų | ↑ higher | Structure analysis |
| `developability.exposed_charge_patch_count` | Clusters of exposed charges | count | ↓ lower | Surface + charge |
| `developability.salt_bridge_count` | Charged residue pairs <4Å | count | ↑ higher | Electrostatics |

## Consensus Metrics (3 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `consensus.pae_agreement` | Mean PAE difference across models | Å | ↓ lower | Multi-model analysis |
| `consensus.plddt_std` | Per-residue pLDDT std | | ↓ lower | Multi-model analysis |
| `consensus.calpha_rmsd_spread` | Mean pairwise Cα RMSD | Å | ↓ lower | Multi-model analysis |

## Metal Coordination Metrics (2 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `metal.coordination_number` | Coordinating atoms per metal | count | none | FunctionalGeometry |
| `metal.coordination_geometry_type` | Coordination geometry classification | string | none | FunctionalGeometry |

## Catalysis Metrics (2 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `catalysis.active_site_rmsd` | Active-site heavy-atom RMSD | Å | ↓ lower | FunctionalGeometry |
| `catalysis.constraint_satisfaction` | Active-site geometry constraint satisfaction | [0,1] | ↑ higher | FunctionalGeometry |

## Nucleic Acid Metrics (2 metrics)

| Name | Description | Unit | Direction | Source |
|------|-------------|------|-----------|--------|
| `nucleic_acid.has_nucleic_chains` | [FIXED v1.1.0] Contains nucleic-acid chains | bool | none | Chain analysis |
| `nucleic_acid.backbone_rmsd` | Phosphate-backbone RMSD | Å | ↓ lower | Kabsch algorithm |

---

---

## Detailed API Reference: 50+ New Metrics (v1.1.0)

### Confidence Metrics

#### confidence.interface_plddt

**Category**: Confidence / Interface  
**Version**: v1.1.0  
**Type**: float  
**Unit**: None (0–100 scale)  
**Direction**: ↑ higher_better  
**Range**: 0–100  

**Definition**:  
Mean per-residue pLDDT score (AlphaFold confidence) restricted to residues at the interface (within 8 Å between chains). Reflects model confidence specifically in the interaction region.

**Input Requirements**:
- `ctx.confidence.plddt` (per-residue array, length = num_residues)
- `ctx.binder_chains` (list of binder chain IDs)
- `ctx.target_chains` (list of target chain IDs)

**Calculation Formula**:
```
interface_residues = residues within 8 Å between binder and target
interface_plddt = mean(plddt[i] for i in interface_residues)
```

**Usage Example**:
```python
ctx = EvaluationContext(structure=s, confidence=conf, binder_chains=["A"], target_chains=["B"])
result = evaluator.evaluate(ctx, ["confidence.interface_plddt"])
print(f"Interface confidence: {result['confidence.interface_plddt']:.1f}")
# Expected: 70–90 for high-quality binders
```

**Reference**: Johnson et al., 2023 (FoldMetrics)  
**Related Metrics**: `confidence.binder_plddt`, `confidence.target_plddt`, `confidence.pdockq2`

---

#### confidence.pdockq2

**Category**: Confidence / Interface  
**Version**: v1.1.0 (Fixed)  
**Type**: float  
**Unit**: None (0–1 scale)  
**Direction**: ↑ higher_better  
**Range**: 0–1  

**Definition**:  
Multi-variate logistic regression model trained on interface quality features (PAE, pLDDT, interface contacts) to predict docking success. Official successor to pDockQ, provides calibrated probabilities on [0,1].

**Input Requirements**:
- `ctx.confidence.pae` (PAE matrix)
- `ctx.confidence.plddt` (per-residue pLDDT)
- Interface contact map

**Calculation Formula**:
```
features = [mean_interface_pae, mean_interface_plddt, n_contacts, fnat_estimate]
pdockq2 = logistic(β₀ + Σ βᵢ × featureᵢ)
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["confidence.pdockq2"])
if results["confidence.pdockq2"] > 0.60:
    print("✓ Strong interface prediction")
```

**Reference**: Zhu et al., 2023 (pDockQ2 paper)  
**Related Metrics**: `confidence.pdockq`, `confidence.ipsae2`, `confidence.iptm`

---

#### confidence.ipsae2

**Category**: Confidence / Interface  
**Version**: v1.1.0 (Fixed)  
**Type**: float  
**Unit**: None (0–1 scale, TM-score-style)  
**Direction**: ↑ higher_better  
**Range**: 0–1  

**Definition**:  
Official TM-score-normalized interface prediction score from DunbrackLab's ipSAE2 model. Replaces deprecated `confidence.ipsae`. Computed from symmetrized PAE at the interface and pLDDT.

**Input Requirements**:
- `ctx.confidence.pae` (PAE matrix, shape = [L, L])
- `ctx.confidence.plddt` (per-residue pLDDT)
- Interface definition (chain pairs)

**Calculation Formula**:
```
interface_pae_avg = mean(PAE[i,j] for i in binder, j in target)
pae_norm = exp(-interface_pae_avg² / 2)
plddt_weight = mean(plddt[interface_residues]) / 100
ipsae2 = pae_norm * plddt_weight
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["confidence.ipsae2"])
confidence_level = "High" if results["confidence.ipsae2"] > 0.70 else "Medium"
print(f"Interface confidence: {confidence_level}")
```

**Reference**: DunbrackLab (verified in ProtGauge v1.1.0)  
**Related Metrics**: `confidence.ipsae` (deprecated), `confidence.pae_interaction`, `confidence.pdockq2`

---

#### confidence.binder_plddt

**Category**: Confidence / Chain-specific  
**Version**: v1.1.0  
**Type**: float  
**Unit**: None (0–100 scale)  
**Direction**: ↑ higher_better  
**Range**: 0–100  

**Definition**:  
Mean per-residue pLDDT across all residues in binder chains. Indicates AlphaFold's confidence in the binder structure independent of interface.

**Input Requirements**:
- `ctx.confidence.plddt` (per-residue array)
- `ctx.binder_chains` (list of chain IDs)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["confidence.binder_plddt"])
if results["confidence.binder_plddt"] < 50:
    print("⚠ Binder structure is poorly predicted; reconsider design")
```

**Related Metrics**: `confidence.target_plddt`, `confidence.interface_plddt`, `confidence.mean_plddt`

---

#### confidence.pocket_plddt

**Category**: Confidence / Motif  
**Version**: v1.1.0  
**Type**: float  
**Unit**: None (0–100 scale)  
**Direction**: ↑ higher_better  
**Range**: 0–100  

**Definition**:  
Mean pLDDT restricted to pocket residues (ligand-binding pocket, specified by motif or distance-based). Critical for evaluating confidence in ligand-binding sites.

**Input Requirements**:
- `ctx.confidence.plddt`
- `ctx.motif` (MotifSpec defining pocket) OR `ctx.ligand` (for distance-based detection)

**Usage Example**:
```python
ctx = EvaluationContext(..., motif=MotifSpec(residues=["HIS45", "ASP78", ...]))
results = evaluator.evaluate(ctx, ["confidence.pocket_plddt"])
if results["confidence.pocket_plddt"] < 0.65:
    print("Pocket region has low pLDDT; may not bind ligand reliably")
```

**Related Metrics**: `confidence.motif_plddt`, `confidence.interface_plddt`, `ligand.lddt_pli`

---

### Interface Metrics (New)

#### interface.shape_complementarity

**Category**: Interface / Geometry  
**Version**: v1.1.0  
**Type**: float  
**Unit**: None (0–1 scale)  
**Direction**: ↑ higher_better  
**Range**: 0–1  

**Definition**:  
Measure of geometric fit between binding partners. Based on BoltzGen / Lawrence & Colman 1993 algorithm. High values indicate close shape match (good for specificity).

**Input Requirements**:
- `ctx.structure` (3D coordinates)
- `ctx.binder_chains`, `ctx.target_chains`

**Calculation Formula**:
```
Sc = (volume_overlap) / (volume_union)
# 1.0 = perfect overlap, 0.0 = no fit
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["interface.shape_complementarity"])
if results["interface.shape_complementarity"] > 0.70:
    print("✓ Excellent shape fit")
```

**Reference**: Lawrence & Colman, 1993; BoltzGen (Joshi et al.)  
**Related Metrics**: `interface.bsa`, `interface.packing_density`

---

#### interface.packing_density

**Category**: Interface / Geometry  
**Version**: v1.1.0 (Fixed)  
**Type**: float  
**Unit**: atoms / Ų  
**Direction**: ↑ higher_better  
**Range**: 0–1.5  

**Definition**:  
Number of atoms per unit interface area. Reflects how tightly packed the interface is. Higher values indicate efficient use of interface area.

**Input Requirements**:
- `ctx.structure` (atomic coordinates and van der Waals radii)
- Interface geometry (bsa, contact residues)

**Calculation Formula**:
```
packing_density = n_interface_atoms / interface_area
# Typical range: 0.4–1.2 atoms/Ų
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["interface.packing_density"])
print(f"Packing density: {results['interface.packing_density']:.2f}")
# > 0.70 for protein-protein is excellent
# > 0.40 for protein-NA is acceptable
```

**Related Metrics**: `interface.bsa`, `structure.sasa_total`, `developability.packing_density`

---

### Structure Metrics (New)

#### structure.ramachandran_outlier_fraction

**Category**: Structure / Validation  
**Version**: v1.1.0  
**Type**: float  
**Unit**: Fraction (0–1)  
**Direction**: ↓ lower_better  
**Range**: 0–1  

**Definition**:  
Fraction of residues whose phi/psi dihedral angles fall outside the allowed Ramachandran regions. High values indicate problematic geometry. Source: MolProbity.

**Input Requirements**:
- `ctx.structure` (PDB structure with backbone atoms N, CA, C)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["structure.ramachandran_outlier_fraction"])
if results["structure.ramachandran_outlier_fraction"] > 0.05:
    print(f"⚠ High Rama outliers: {results['structure.ramachandran_outlier_fraction']*100:.1f}%")
```

**Thresholds**:
- < 2%: Excellent (expected for AF-predicted structures)
- 2–5%: Good
- > 5%: Needs refinement

**Reference**: MolProbity (Chen et al., 2010)  
**Related Metrics**: `structure.clashscore`, `structure.lddt`

---

#### structure.clashscore

**Category**: Structure / Validation  
**Version**: v1.1.0  
**Type**: float  
**Unit**: Clashes per 1000 atoms  
**Direction**: ↓ lower_better  
**Range**: 0–50+  

**Definition**:  
Number of steric clashes (van der Waals overlaps) per 1000 atoms. Source: MolProbity. Indicates structural strain.

**Input Requirements**:
- `ctx.structure` (atomic coordinates with vdW radii)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["structure.clashscore"])
if results["structure.clashscore"] > 10:
    print("⚠ High steric strain; redesign recommended")
```

**Thresholds**:
- < 5: Excellent (crystal structure quality)
- 5–10: Good (AlphaFold typical)
- 10–20: Acceptable but needs refinement
- > 20: Poor; redesign

**Reference**: MolProbity  
**Related Metrics**: `structure.ramachandran_outlier_fraction`, `structure.lddt`

---

### Developability Metrics (New)

#### developability.sap

**Category**: Developability / Aggregation  
**Version**: v1.1.0  
**Type**: float  
**Unit**: None (empirical score)  
**Direction**: ↓ lower_better  
**Range**: -50 to +50 (typically 0–10)  

**Definition**:  
Spatial aggregation propensity score. Integrates surface hydrophobicity and charge distribution to predict aggregation risk. Based on Rosetta energy function.

**Input Requirements**:
- `ctx.structure` (3D coordinates)
- Amino acid types

**Calculation Formula**:
```
sap = Σ (hydrophobic_exposure × surface_patch_area)
# Positive values → aggregation risk
# Negative values → soluble
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["developability.sap"])
if results["developability.sap"] > 1.0:
    print("⚠ High aggregation propensity; consider surface mutations")
```

**Thresholds**:
- < 0: Excellent (very soluble)
- 0–1: Good
- 1–2: Moderate risk (OK for expression screening)
- > 2: High risk

**Reference**: Rosetta energy function; ProtGauge implements Rosetta SAP  
**Related Metrics**: `developability.surface_hydrophobic_patch_count`, `developability.low_complexity_fraction`

---

#### developability.unpaired_cysteine_count

**Category**: Developability / Chemistry  
**Version**: v1.1.0  
**Type**: integer  
**Unit**: Count (0–20+)  
**Direction**: ↓ lower_better  
**Range**: 0–50  

**Definition**:  
Number of cysteine residues not involved in disulfide bonds. Free cysteines can oxidize, dimerize, or form unwanted disulfides in vivo and reduce expression/stability.

**Input Requirements**:
- `ctx.structure` (atomic coordinates, including SG atoms)
- Disulfide detection (automated or specified)

**Calculation Formula**:
```
unpaired_cysteines = cysteine_count - 2 * disulfide_bond_count
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["developability.unpaired_cysteine_count"])
if results["developability.unpaired_cysteine_count"] > 2:
    print(f"⚠ {results['developability.unpaired_cysteine_count']} free cysteines; consider mutation to Ala or Ser")
```

**Thresholds**:
- 0: Ideal
- 1: Acceptable
- 2: Borderline (expression may be reduced)
- > 2: Consider redesign

**Related Metrics**: `developability.disulfide_count`, `developability.disulfide_pair_list`

---

#### developability.cavity_volume

**Category**: Developability / Structure  
**Version**: v1.1.0  
**Type**: float  
**Unit**: Ų (Angstrom³)  
**Direction**: ↓ lower_better  
**Range**: 0–1000  

**Definition**:  
Volume of the largest internal cavity in the protein core. Large cavities can destabilize the fold, trap water, or promote aggregation.

**Input Requirements**:
- `ctx.structure` (3D atomic coordinates)
- Van der Waals radii

**Calculation Formula**:
```
cavity_volume = volume of largest connected void within protein VdW surface
```

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["developability.cavity_volume"])
if results["developability.cavity_volume"] > 200:
    print("⚠ Large internal cavity; may reduce stability")
```

**Thresholds**:
- < 50: Ideal
- 50–150: Acceptable (typical for well-packed proteins)
- 150–250: Borderline (consider packing optimization)
- > 250: Likely unstable

**Related Metrics**: `developability.packing_density`, `structure.clashscore`

---

### Ligand Metrics (New)

#### ligand.rmsd

**Category**: Ligand / Pose  
**Version**: v1.1.0  
**Type**: float  
**Unit**: Å (Angstroms)  
**Direction**: ↓ lower_better  
**Range**: 0–10  

**Definition**:  
Heavy-atom RMSD of ligand to reference pose. Standard metric for docking accuracy validation.

**Input Requirements**:
- `ctx.ligand` (RDKit Mol with 3D coordinates)
- `ctx.reference` (reference structure with reference ligand)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["ligand.rmsd"])
if results["ligand.rmsd"] < 2.0:
    print("✓ Excellent pose prediction")
```

**Thresholds**:
- < 1.5 Å: Excellent
- 1.5–2.5 Å: Good
- 2.5–3.5 Å: Acceptable
- > 3.5 Å: Poor

**Reference**: RMSD (all-heavy-atom)  
**Related Metrics**: `ligand.lddt_pli`, `ligand.pb_valid`

---

#### ligand.lddt_pli

**Category**: Ligand / Interface  
**Version**: v1.1.0  
**Type**: float  
**Unit**: 0–100 (lDDT score)  
**Direction**: ↑ higher_better  
**Range**: 0–100  

**Definition**:  
Local Distance Difference Test (lDDT) restricted to protein-ligand interface. Measures how well local contact geometry is preserved vs. reference.

**Input Requirements**:
- `ctx.structure`, `ctx.reference`
- `ctx.ligand`, reference ligand
- Interface definition (< 5 Å cutoff)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["ligand.lddt_pli"])
if results["ligand.lddt_pli"] > 80:
    print("✓ Interface geometry well preserved")
```

**Related Metrics**: `ligand.rmsd`, `structure.lddt`

---

#### ligand.posebusters_details

**Category**: Ligand / Validation  
**Version**: v1.1.0  
**Type**: dict (mapping check_name → bool)  
**Unit**: N/A  
**Direction**: none  
**Range**: N/A  

**Definition**:  
Dictionary of individual PoseBusters check results. PoseBusters is a docking quality filter assessing ligand geometry, strain, strain-to-distance ratio, and Lipinski compliance.

**Input Requirements**:
- `ctx.ligand` (RDKit Mol with 3D coords)
- `ctx.structure` (protein structure)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["ligand.posebusters_details"])
details = results["ligand.posebusters_details"]
print(f"Checks passed: {sum(details.values())}/{len(details)}")
for check, passed in details.items():
    status = "✓" if passed else "✗"
    print(f"  {status} {check}")
```

**Reference**: PoseBusters (Buttenschoen et al., MIT License)  
**Related Metrics**: `ligand.pb_valid`, `ligand.pb_check_count`

---

### Nucleic Acid Metrics

#### nucleic_acid.has_nucleic_chains

**Category**: Nucleic Acid / Presence  
**Version**: v1.1.0 (Fixed)  
**Type**: bool  
**Unit**: N/A  
**Direction**: none  
**Range**: {True, False}  

**Definition**:  
Boolean flag indicating whether the structure contains DNA/RNA chains. Used to filter out protein-only complexes.

**Input Requirements**:
- `ctx.structure` (Bio.PDB or gemmi structure with chain types)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["nucleic_acid.has_nucleic_chains"])
if results["nucleic_acid.has_nucleic_chains"]:
    print("✓ Nucleic acid chains present")
else:
    print("✗ No DNA/RNA detected; skip NA-specific metrics")
```

**Related Metrics**: `nucleic_acid.backbone_rmsd`

---

#### nucleic_acid.backbone_rmsd

**Category**: Nucleic Acid / Structure  
**Version**: v1.1.0  
**Type**: float  
**Unit**: Å  
**Direction**: ↓ lower_better  
**Range**: 0–10  

**Definition**:  
RMSD of nucleic acid phosphate backbone (P atoms) to reference structure. Indicates fidelity of predicted NA geometry.

**Input Requirements**:
- `ctx.structure` (NA chains with phosphate coords)
- `ctx.reference` (reference NA structure)

**Usage Example**:
```python
results = evaluator.evaluate(ctx, ["nucleic_acid.backbone_rmsd"])
if results["nucleic_acid.backbone_rmsd"] < 1.0:
    print("✓ NA backbone well-preserved")
```

**Thresholds**:
- < 0.5 Å: Excellent
- 0.5–1.5 Å: Good
- 1.5–3.0 Å: Acceptable (B-form DNA is flexible)
- > 3.0 Å: Poor

**Related Metrics**: `nucleic_acid.has_nucleic_chains`, `structure.backbone_rmsd`

---

## Metric Discovery Tools

### Python API for Dynamic Discovery

```python
from protgauge.core.metrics import MetricRegistry

registry = MetricRegistry()

# Find metrics by category
def find_metrics_by_category(category: str) -> list[MetricSpec]:
    """Return all metrics in a category (e.g., 'confidence', 'structure')."""
    return [m for m in registry.all_metrics() if m.category == category]

# Find metrics by direction
def find_metrics_by_direction(direction: str) -> list[MetricSpec]:
    """Find metrics where higher/lower is better."""
    return [m for m in registry.all_metrics() if m.direction == direction]

# Example usage
confidence_metrics = find_metrics_by_category("confidence")
higher_is_better = find_metrics_by_direction("higher_better")
confidence_quality_metrics = [m for m in confidence_metrics if m in higher_is_better]
```

---

## Preset Metric Combinations

### Binder Design Preset

```python
PRESET_BINDER_DESIGN = [
    # Confidence (8)
    "confidence.binder_plddt",
    "confidence.target_plddt",
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "confidence.ipsae2",
    "confidence.ranking_confidence",
    "confidence.iptm",
    "confidence.plddt_variance_per_chain",
    
    # Interface (6)
    "interface.bsa",
    "interface.hbond_count",
    "interface.shape_complementarity",
    "interface.packing_density",
    "interface.irmsd",
    "interface.fnat",
    
    # Structure (5)
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    "structure.sasa_total",
    "structure.lddt",
    "sequence.length",
    
    # Developability (3)
    "developability.sap",
    "developability.unpaired_cysteine_count",
    "developability.cavity_volume",
]
```

### Catalysis Preset

```python
PRESET_CATALYSIS = [
    # Active site (4)
    "catalysis.active_site_rmsd",
    "catalysis.constraint_satisfaction",
    "confidence.pocket_plddt",
    "structure.lddt",
    
    # Confidence (3)
    "confidence.binder_plddt",
    "confidence.interface_plddt",
    "confidence.ipsae2",
    
    # Design validation (3)
    "sequence.recovery",
    "designability.scrmsd",
    "designability.sc_tm",
    
    # Structure quality (6)
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    "structure.secondary_structure",
    "structure.radius_of_gyration",
    "developability.packing_density",
    "developability.cavity_volume",
]
```

### Ligand Docking Preset

```python
PRESET_LIGAND_DOCKING = [
    # Pose quality (5)
    "ligand.rmsd",
    "ligand.lddt_pli",
    "ligand.pocket_volume",
    "ligand.pb_valid",
    "ligand.pb_check_count",
    
    # Interactions (4)
    "ligand.hbond_count",
    "ligand.hydrophobic_contacts",
    "ligand.pi_stacking",
    "ligand.ionic_interactions",
    
    # Protein quality (3)
    "structure.clashscore",
    "confidence.pocket_plddt",
    "structure.ramachandran_outlier_fraction",
    
    # Clash detection (2)
    "ligand.clash_count",
    "developability.cavity_volume",
]
```

### Nucleic Acid–Protein Binding Preset

```python
PRESET_NUCLEIC_ACID_BINDING = [
    # NA verification (2)
    "nucleic_acid.has_nucleic_chains",
    "nucleic_acid.backbone_rmsd",
    
    # Protein confidence (4)
    "confidence.binder_plddt",
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "confidence.ipsae2",
    
    # Interface geometry (5)
    "interface.bsa",
    "interface.hbond_count",
    "interface.shape_complementarity",
    "interface.packing_density",
    "interface.n_contacts",
    
    # Structure quality (6)
    "structure.secondary_structure",
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    "structure.lddt",
    "structure.sasa_total",
    "structure.helix_fraction",
    
    # Developability (3)
    "developability.sap",
    "developability.unpaired_cysteine_count",
    "developability.cavity_volume",
]
```

---

## Usage Examples

### List all metrics
```bash
protgauge metrics list
```

### List metrics in a category
```bash
protgauge metrics list --category confidence
```

### Get detailed metric information
```bash
protgauge metrics info confidence.ranking_confidence
```

### Evaluate specific metrics
```bash
protgauge score predictions/ --metrics confidence.iptm,interface.bsa
```

### Use task preset
```bash
protgauge score predictions/ --preset protein_binder
```

---

## Metric Direction Symbols

- ↑ **higher_better**: Higher values indicate better quality
- ↓ **lower_better**: Lower values indicate better quality  
- **none**: Metric is descriptive, no quality judgment

---

## Sources & Attribution

All metrics properly attribute their upstream sources:

- **FoldMetrics**: BSD-3-Clause (Johnson et al.)
- **PXMeter**: Apache-2.0 (PX Therapeutics)
- **PXDesignBench**: Apache-2.0 (PX Therapeutics)
- **Scaffold-Lab**: MIT
- **BoltzGen**: MIT (Joshi et al.)
- **ProLIF**: Apache-2.0 (Bouysset & Fiorucci)
- **PoseBusters**: MIT (Buttenschoen et al.)
- **RFdiffusion2**: BSD-3-Clause (Watson et al.)
- **Standard algorithms**: Published literature citations

Each metric's `source` field records the upstream tool it was ported from; those algorithms retain their original licenses.

---

**Last updated**: 2026-12-01  
**ProtGauge version**: 1.1.0  
**Total metrics**: 144
