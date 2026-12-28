# ProtGauge Metrics Reference

ProtGauge registers **177 metrics** across **15 categories**.

> This page is generated from the live registry by `python tools/build_wiki.py`. To see what is registered in your own installation, run `protgauge metrics list`.

## Categories

| Category | Metrics |
|---|---|
| [`catalysis`](#catalysis) | 8 |
| [`confidence`](#confidence) | 30 |
| [`consensus`](#consensus) | 3 |
| [`designability`](#designability) | 5 |
| [`developability`](#developability) | 25 |
| [`diversity`](#diversity) | 10 |
| [`interface`](#interface) | 12 |
| [`ligand`](#ligand) | 16 |
| [`metal`](#metal) | 4 |
| [`motif`](#motif) | 8 |
| [`novelty`](#novelty) | 7 |
| [`nucleic_acid`](#nucleic-acid) | 8 |
| [`sequence`](#sequence) | 11 |
| [`specificity`](#specificity) | 7 |
| [`structure`](#structure) | 23 |
| **Total** | **177** |

## Reading the tables

- **Direction** - whether a larger or smaller value is better. Metrics marked `-` are descriptive and have no preferred direction.
- **Requires** - the `EvaluationContext` fields the metric needs. If a field is absent the metric returns a `missing_input` result instead of raising.
- **Source** - the upstream tool or publication the implementation follows.

---

## catalysis

8 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `catalysis.active_site_plddt` | Mean pLDDT confidence for catalytic site residues. Requires ctx.confidence.plddt and ctx.motif.catalytic_residues. | - | higher is better | `structure`, `confidence`, `motif` | ProtGauge / AlphaFold confidence |
| `catalysis.active_site_rmsd` | RMSD of catalytic residue heavy atoms vs reference active site. Requires ctx.motif to carry residue_ids (list of (chain, resseq) tuples). | Å | lower is better | `structure`, `reference`, `motif` | RFdiffusion2 / PXDesignBench |
| `catalysis.active_site_tm` | TM-score computed over catalytic residue Cα atoms vs reference | - | higher is better | `structure`, `reference`, `motif` | RFdiffusion2 / PXDesignBench |
| `catalysis.angle_deviation` | Mean absolute deviation of catalytic angles from reference. Example: Ser-His-Asp catalytic triad angles. Requires ctx.motif.catalytic_angle_specs. | ° | lower is better | `structure`, `reference`, `motif` | RFdiffusion2 / M-CSA |
| `catalysis.constraint_satisfaction` | Fraction of satisfied geometric constraints (distance/angle/dihedral ranges). Requires ctx.motif.constraints with format: [{'type': 'distance'\|'angle'\|'dihedral', 'atoms': [...], 'min': X, 'max': Y}, ...] | - | higher is better | `structure`, `motif` | RFdiffusion2 constraint system |
| `catalysis.functional_atom_rmsd` | RMSD of catalytic site key atoms (e.g., Ser-OG, His-NE2). Requires ctx.motif.catalytic_residues and ctx.motif.atom_names. | Å | lower is better | `structure`, `reference`, `motif` | RFdiffusion2 / PXDesignBench |
| `catalysis.mechanism_coverage` | Fraction of known catalytic mechanism steps that are implemented. Requires ctx.motif.mechanism_steps (list of step descriptors). Each step is validated based on presence of required atoms/residues. | - | higher is better | `structure`, `motif` | M-CSA / RFdiffusion2 |
| `catalysis.residue_recovery` | Fraction of reference catalytic residues preserved in design. Requires ctx.motif.catalytic_residues (list of (chain, resseq) tuples) and ctx.reference. | - | higher is better | `structure`, `reference`, `motif` | RFdiffusion2 / M-CSA |

---

## confidence

30 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `confidence.binder_plddt` | Mean pLDDT over all binder chains | - | higher is better | `confidence`, `binder_chains` | ProtGauge |
| `confidence.chain_pair_iptm` | Per-chain-pair ipTM scores (if available) | - | higher is better | `confidence` | ProtGauge |
| `confidence.chain_plddt` | Mean pLDDT per chain | - | higher is better | `confidence` | ProtGauge |
| `confidence.interface_pae_matrix` | Cross-chain PAE matrix (binder vs target) | A | lower is better | `confidence`, `binder_chains`, `target_chains` | ProtGauge / AlphaFold2 |
| `confidence.interface_pae_max` | Maximum PAE in interface block (worst predicted contact) | A | lower is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / AlphaFold2 |
| `confidence.interface_pae_min` | Minimum PAE in interface block (best predicted contact) | A | lower is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / AlphaFold2 |
| `confidence.interface_plddt` | Mean pLDDT of interface residues (PAE < 5Å) | - | higher is better | `confidence`, `binder_chains`, `target_chains` | ProtGauge |
| `confidence.ipsae` | [DEPRECATED] Interface pAE averaged over spatially-close cross-chain pairs (Cα ≤12Å). Simplified non-standard approximation; prefer confidence.ipsae2. | Å | lower is better | `confidence`, `structure`, `binder_chains`, `target_chains` | DunbrackLab/IPSAE (simplified local approximation, not official IPSAE2) |
| `confidence.ipsae2` | ipSAE2: directional PAE-based interface confidence, faithfully ported from DunbrackLab/IPSAE2 (the rewritten ipsae2 tool). For each reference residue, qualifying cross-chain residues (PAE <= cutoff, default 10 A) set a dynamic TM-score-style d0, and the mean 1/(1+(PAE/d0)^2) is taken; the max over reference residues in each direction is computed, and the larger of the two directional scores (binder->target, target->binder) is reported. Unitless 0-1 score, higher is better, directly comparable to ipTM. | - | higher is better | `confidence`, `binder_chains`, `target_chains` | DunbrackLab/IPSAE2 (https://github.com/DunbrackLab/IPSAE2), src/ipsae/scores.py::score_direction / protein_d0, verified against upstream source on 2026-12-01 |
| `confidence.ipsae_asymmetric` | Bidirectional ipSAE scores (binder→target, target→binder) | - | higher is better | `confidence`, `binder_chains`, `target_chains` | DunbrackLab/IPSAE2 |
| `confidence.iptm` | Interface-predicted TM-score (inter-chain confidence) | - | higher is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.lis` | Local Interaction Score (interface quality, 0-100) | % | higher is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / DunbrackLab |
| `confidence.mean_pae` | Mean predicted aligned error over all residue pairs | A | lower is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.mean_plddt` | Mean pLDDT over all residues | - | higher is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.min_plddt` | Minimum pLDDT (weakest residue confidence) | - | higher is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.motif_plddt` | Mean pLDDT within functional motif | - | higher is better | `confidence`, `motif` | ProtGauge |
| `confidence.native_ranking_score` | Native ranking confidence (native_ranking_score or 0.8*ipTM + 0.2*pTM) | - | higher is better | `confidence` | ProtGauge / AlphaFold2 |
| `confidence.pae_contacts` | Number of predicted interface contacts (PAE < 5Å) | count | higher is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / AlphaFold2 |
| `confidence.pae_interaction` | Mean PAE over the binder–target interface block | A | lower is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / AlphaFold2 |
| `confidence.pae_interaction_symmetric` | Mean PAE over both interface blocks (binder→target + target→binder) | A | lower is better | `confidence`, `binder_chains`, `target_chains` | FoldMetrics / AlphaFold2 |
| `confidence.pae_symmetrized` | Mean of PAE(i,j) and PAE(j,i) for all pairs | A | lower is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.pdockq` | pDockQ: sigmoid docking confidence from interface pLDDT and contact count | - | higher is better | `confidence`, `binder_chains`, `target_chains` | Bryant, Pozzati & Elofsson 2022 (10.1038/s41467-022-28865-w) |
| `confidence.pdockq2` | pDockQ2: sigmoid docking confidence combining interface pLDDT and PAE/ipTM | - | higher is better | `confidence`, `binder_chains`, `target_chains` | Zhu, Shenoy, Kundrotas & Elofsson 2023 (10.1093/bioinformatics/btad424) |
| `confidence.per_residue_plddt` | Per-residue pLDDT values | - | higher is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.plddt_below_50_fraction` | Fraction of residues with pLDDT < 50 (disordered) | fraction | lower is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.plddt_variance_per_chain` | Variance of pLDDT within each chain | - | - | `confidence` | ProtGauge |
| `confidence.pocket_plddt` | Mean pLDDT in binding pocket region | - | higher is better | `confidence` | ProtGauge |
| `confidence.ptm` | Predicted TM-score (whole-chain) | - | higher is better | `confidence` | FoldMetrics / AlphaFold2 |
| `confidence.ranking_confidence` | AlphaFold-Multimer ranking confidence: 0.8*ipTM + 0.2*pTM (AF-Multimer only) | - | higher is better | `confidence` | FoldMetrics / AlphaFold2-Multimer (Evans et al. 2022) |
| `confidence.target_plddt` | Mean pLDDT over all target chains | - | higher is better | `confidence`, `target_chains` | ProtGauge |

---

## consensus

3 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `consensus.calpha_rmsd_spread` | Mean pairwise Cα RMSD across multiple structure predictions of same sample. Requires ctx.properties['consensus.structures'] as list of Bio.PDB structures. | Å | lower is better | `structure` | FoldMetrics (BSD-3-Clause) |
| `consensus.pae_agreement` | Mean absolute difference in PAE matrices across multiple model predictions. Requires ctx.properties['consensus.confidence_records'] as list of ConfidenceRecord. | Å | lower is better | `confidence` | FoldMetrics (BSD-3-Clause) |
| `consensus.plddt_std` | Mean per-residue standard deviation of pLDDT across multiple model predictions. Requires ctx.properties['consensus.confidence_records'] as list of ConfidenceRecord. | - | lower is better | `confidence` | FoldMetrics (BSD-3-Clause) |

---

## designability

5 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `designability.designable` | Binary designability flag: 1.0 if scRMSD <= threshold (default 2.0 A) and (if confidence provided) mean pLDDT >= 70.0, else 0.0 | bool | higher is better | `structure`, `reference` | RFdiffusion / PXDesignBench |
| `designability.sc_pae` | Mean self-consistency PAE of the refolded structure | A | lower is better | `confidence` | ProtGauge / RFdiffusion |
| `designability.sc_plddt` | Mean self-consistency pLDDT of the refolded structure (0-100 scale) | pLDDT | higher is better | `confidence` | ProtGauge / RFdiffusion |
| `designability.sc_tm` | Self-consistency TM-score (predicted vs design backbone) | - | higher is better | `structure`, `reference` | PXDesignBench / Scaffold-Lab |
| `designability.scrmsd` | Self-consistency RMSD (predicted vs design backbone) | A | lower is better | `structure`, `reference` | PXDesignBench / Scaffold-Lab |

---

## developability

25 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `developability.amino_acid_composition` | Fraction of a given amino acid in the sequence. The residue type is selected via the 'residue' parameter (one of the 20 standard one-letter codes); call once per residue of interest. | fraction | - | `sequence` | ProtGauge |
| `developability.cysteine_count` | Number of cysteine residues in the sequence | count | - | `sequence` | ProtGauge |
| `developability.cysteine_fraction` | Fraction of residues that are cysteine | fraction | - | `sequence` | ProtGauge |
| `developability.cysteine_missing_sg_count` | Number of cysteine residues with no resolved SG atom in the input structure (bonding state unknown, not counted as unpaired) | count | - | `structure` | ProtGauge |
| `developability.deamidation_motif_count` | Count of N-G / N-S deamidation-prone dipeptide motifs | count | lower is better | `sequence` | Robinson & Robinson (2001), PNAS 98:4367-4372 |
| `developability.disulfide_count` | Number of disulfide bonds detected via SG-SG distance (<= 2.5 A) with one-to-one assignment | count | - | `structure` | ProtGauge (distance-based matching, scipy.optimize.linear_sum_assignment) |
| `developability.fraction_negative` | Fraction of acidic residues (D, E) | - | - | `sequence` | PXDesignBench (Apache-2.0) |
| `developability.fraction_positive` | Fraction of basic residues (K, R) | - | - | `sequence` | PXDesignBench (Apache-2.0) |
| `developability.gravy` | GRAVY hydrophobicity score (Kyte & Doolittle) | - | lower is better | `sequence` | Biopython ProtParam / FoldMetrics |
| `developability.hydrophobic_fraction` | Fraction of residues classified hydrophobic under the Kyte & Doolittle (1982) scale (score > 0: A,C,F,I,L,M,V,W) | fraction | - | `sequence` | Kyte & Doolittle (1982), J Mol Biol 157:105-132 |
| `developability.largest_hydrophobic_patch_area` | Summed side-chain SASA (A^2) of the largest connected cluster of exposed hydrophobic residues. Heuristic, NOT a SAP computation. | A^2 | lower is better | `structure` | ProtGauge heuristic (connected-components on exposed-hydrophobic residue graph) |
| `developability.low_complexity_fraction` | Fraction of residues falling inside a local low-complexity window: a sliding window of size 12 (default) whose Shannon entropy is below 2.0 bits (default). This is an explicit entropy-window heuristic inspired by Wootton & Federhen (1993) SEG, NOT a reimplementation of SEG itself. | fraction | lower is better | `sequence` | Wootton & Federhen (1993) Comput Chem 17:149-163 (entropy-window heuristic, not SEG itself) |
| `developability.molar_extinction` | Molar extinction coefficient at 280 nm (reduced cysteines) | M^-1 cm^-1 | - | `sequence` | Biopython ProtParam / PXDesignBench |
| `developability.n_glycosylation_site_count` | Count of N-X-[S/T] (X != P) N-linked glycosylation sequons | count | - | `sequence` | Gavel & von Heijne (1990), Protein Eng 3:433-442 |
| `developability.net_charge` | Estimated net charge at pH 7 (D/E = -1, K/r = +1, H = +0.1) | e | - | `sequence` | PXDesignBench (Apache-2.0) |
| `developability.net_charge_ph` | Net charge at a configurable pH using Biopython's Henderson-Hasselbalch pKa model (Bjellqvist scale) | e | - | `sequence` | Biopython ProtParam.charge_at_pH (Bjellqvist et al. pKa set) |
| `developability.oxidation_prone_residue_count` | Count of methionine (M) and tryptophan (W) residues (oxidation-susceptible) | count | lower is better | `sequence` | Manning et al. (2010), Pharm Res 27:544-575 |
| `developability.sasa_charged` | Total SASA contributed by charged residues (R,K,H,D,E) | A^2 | - | `structure` | ProtGauge (Biopython ShrakeRupley + residue classification) |
| `developability.sasa_nonpolar` | Total SASA contributed by nonpolar residues (A,V,L,I,M,F,W,P,G,C) | A^2 | - | `structure` | ProtGauge (Biopython ShrakeRupley + residue classification) |
| `developability.sasa_nonpolar_fraction` | Fraction of total SASA contributed by nonpolar residues | fraction | lower is better | `structure` | ProtGauge (Biopython ShrakeRupley + residue classification) |
| `developability.sasa_polar` | Total SASA contributed by polar uncharged residues (S,T,N,Q,Y) | A^2 | - | `structure` | ProtGauge (Biopython ShrakeRupley + residue classification) |
| `developability.sasa_total` | Total solvent-accessible surface area of the structure | A^2 | - | `structure` | Biopython Bio.PDB.SASA.ShrakeRupley (probe_radius=1.4, n_points=200) |
| `developability.sequence_entropy` | Shannon entropy (bits) of the 20-residue amino-acid composition | bits | - | `sequence` | Shannon (1948); standard composition-entropy definition |
| `developability.surface_hydrophobic_patch_count` | Number of connected clusters of exposed hydrophobic residues (relative sidechain SASA > 0.25, Cα-Cα adjacency <= 8 A). Heuristic patch detector, NOT a SAP computation. | count | lower is better | `structure` | ProtGauge heuristic (connected-components on exposed-hydrophobic residue graph) |
| `developability.unpaired_cysteine_count` | Number of cysteines with a resolved SG atom that are NOT matched into a disulfide bond. Excludes cysteines with a missing SG atom (unknown bonding state, tracked separately). | count | - | `structure` | ProtGauge (distance-based matching, scipy.optimize.linear_sum_assignment) |

---

## diversity

10 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `diversity.cluster_coverage` | Number of distinct sequence clusters in ensemble | count | higher is better | `sequence` | Scaffold-Lab / Clustering-based diversity |
| `diversity.mean_pairwise_identity` | Mean pairwise sequence identity across all designs in an ensemble. Requires ctx.properties['diversity.sequences'] as list[str]. | - | lower is better | `sequence` | Scaffold-Lab (MIT) |
| `diversity.pae_distribution` | PAE value distribution statistics: mean, std, percentiles, min, max | - | - | `confidence` | ProtGauge / Confidence distribution |
| `diversity.pairwise_sequence_diversity` | Mean pairwise sequence diversity (1 - identity) across ensemble | - | higher is better | `sequence` | Scaffold-Lab / Standard practice |
| `diversity.pairwise_structure_diversity` | Mean pairwise Cα RMSD across ensemble | A | higher is better | `structure` | Scaffold-Lab / Standard practice |
| `diversity.plddt_distribution` | pLDDT value distribution statistics and high-confidence fraction (>70) | - | - | `confidence` | ProtGauge / Confidence distribution |
| `diversity.sequence_entropy` | Mean per-position Shannon entropy across a sequence ensemble. Requires ctx.properties['diversity.sequences'] as list[str]. | bits | higher is better | `sequence` | Scaffold-Lab (MIT) |
| `diversity.sequence_entropy_per_position` | Shannon entropy of amino acid distribution at each position in multiple sequence alignment | bits | - | `sequence` | ProtGauge / MSA analysis |
| `diversity.structural_rmsd_distribution` | Structural diversity: mean, std, max pairwise Cα RMSD across ensemble of models | Å | lower is better | `structure` | ProtGauge / Ensemble diversity |
| `diversity.unique_sequences` | Number of unique sequences in ensemble. Requires ctx.properties['diversity.sequences'] as list[str]. | count | higher is better | `sequence` | Scaffold-Lab (MIT) |

---

## interface

12 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `interface.bsa` | Buried surface area at the protein-protein interface | Å² | higher is better | `structure`, `binder_chains`, `target_chains` | ProtGauge (Biopython ShrakeRupley) |
| `interface.fnat` | Fraction of native interface contacts preserved | fraction | higher is better | `structure`, `reference`, `binder_chains`, `target_chains` | ProtGauge (adapted from structure.dockq) |
| `interface.hbond_count` | Number of hydrogen bonds at the protein-protein interface | count | higher is better | `structure`, `binder_chains`, `target_chains` | ProtGauge (geometric H-bond detection) |
| `interface.hotspot_fraction` | Fraction of interface residues predicted as hotspots | fraction | higher is better | `structure`, `binder_chains`, `target_chains` | BoltzGen / Heuristic (aromatic + charged at interface) |
| `interface.hydrophobic_contact_count` | Number of inter-chain hydrophobic residue-pair C-C contacts (<= 4.5 A) | count | higher is better | `structure`, `binder_chains`, `target_chains` | ProtGauge / Standard structural biology |
| `interface.irmsd` | Interface RMSD: Cα RMSD of interface residues only | Å | lower is better | `structure`, `reference`, `binder_chains`, `target_chains` | ProtGauge (adapted from structure.dockq) |
| `interface.lddt` | Local Distance Difference Test (lDDT) on interface residues | - | higher is better | `structure`, `reference`, `binder_chains`, `target_chains` | ProtGauge (Mariani et al. 2013 Bioinformatics) |
| `interface.lrmsd` | Ligand RMSD: Cα RMSD of binder/ligand chain after superposing receptor/target | Å | lower is better | `structure`, `reference`, `binder_chains`, `target_chains` | ProtGauge (adapted from structure.dockq) |
| `interface.n_contacts` | Number of Cα–Cα contacts across the interface (≤ 8 Å) | count | higher is better | `structure`, `binder_chains`, `target_chains` | ProtGauge |
| `interface.packing_density` | Interface packing density (atoms per volume) | atoms/Å³ | higher is better | `structure`, `binder_chains`, `target_chains` | BoltzGen / Standard structural biology |
| `interface.salt_bridge_count` | Number of inter-chain salt bridges (charged sidechain pairs <= 4.0 A) | count | higher is better | `structure`, `binder_chains`, `target_chains` | ProtGauge / Barlow & Thornton 1983 (JMB 168:867-885) |
| `interface.shape_complementarity` | Shape complementarity (Sc) at protein-protein interface via surface normals | - | higher is better | `structure`, `binder_chains`, `target_chains` | BoltzGen / Lawrence & Colman 1993 (10.1006/jmbi.1993.1648) |

---

## ligand

16 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `ligand.cation_pi_count` | Number of cation-π interactions | count | higher is better | `structure`, `ligand` | ProLIF / geometric criteria |
| `ligand.clash_count` | Number of steric clashes between ligand and protein | count | lower is better | `ligand`, `structure` | ProtGauge |
| `ligand.contact_residue_count` | Number of protein residues contacting ligand | count | higher is better | `ligand`, `structure` | ProtGauge |
| `ligand.halogen_bond_count` | Number of halogen bonds (C-X···Y interactions) | count | higher is better | `structure`, `ligand` | ProLIF / RDKit-based detection |
| `ligand.hbond_count` | Number of hydrogen bonds between ligand and protein | count | higher is better | `structure`, `ligand` | ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6) |
| `ligand.hydrophobic_contacts` | Number of hydrophobic contacts between ligand and protein | count | higher is better | `structure`, `ligand` | ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6) |
| `ligand.interaction_fingerprint` | ProLIF interaction fingerprint (binary vector) | - | - | `structure`, `ligand` | ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6) |
| `ligand.ionic_interactions` | Number of ionic/salt bridge interactions | count | higher is better | `structure`, `ligand` | ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6) |
| `ligand.lddt_pli` | Protein-ligand lDDT (local distance difference test) | - | higher is better | `ligand`, `reference` | ProtGauge / lDDT inspired |
| `ligand.pb_check_count` | Number of PoseBusters checks that pass | count | higher is better | `ligand` | PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters) |
| `ligand.pb_valid` | PoseBusters overall validity (all checks pass) | bool | higher is better | `ligand` | PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters) |
| `ligand.pi_stacking` | Number of π-π stacking interactions | count | higher is better | `structure`, `ligand` | ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6) |
| `ligand.pocket_rmsd` | Ligand RMSD after pocket superposition | A | lower is better | `ligand`, `reference` | PXMeter / ProtGauge |
| `ligand.pocket_volume` | Binding pocket volume (geometric estimate) | Ų | higher is better | `ligand`, `structure` | ProtGauge / geometric calculation |
| `ligand.posebusters_details` | Detailed PoseBusters check results | - | - | `ligand` | PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters) |
| `ligand.rmsd` | Ligand RMSD after protein CA alignment | Å | lower is better | `ligand`, `reference` | ProtGauge / PXMeter |

---

## metal

4 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `metal.coordination_number` | Number of protein atoms within coordination distance of each metal ion | count | - | `structure` | FoldMetrics / RFdiffusion2 functional-atom analysis |
| `metal.coordination_rmsd` | RMSD of metal coordination shell vs reference structure | Å | lower is better | `structure`, `reference` | FoldMetrics / RFdiffusion2 functional-atom analysis |
| `metal.geometry_score` | Match score (0-1) of metal coordination geometry vs ideal | - | higher is better | `structure` | CheckMyMetal / PDB validation |
| `metal.geometry_type` | Classification of metal coordination geometry (tetrahedral, octahedral, etc.) | - | - | `structure` | CheckMyMetal / PDB validation |

---

## motif

8 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `motif.chi_deviation` | Mean Absolute Deviation of chi/omega dihedral angles between scaffolded motif and reference motif | ° | lower is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) / Dihedral analysis |
| `motif.consensus_fingerprint` | Motif interaction fingerprint consensus: coverage of interaction types (hbond, hydrophobic, etc.) by design | - | higher is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) / Fingerprint analysis |
| `motif.contact_geometry` | Motif-ligand contact geometry quality: match between predicted and reference contact distances/angles (0-1) | - | higher is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) / Contact geometry |
| `motif.heavyatom_rmsd` | All-heavy-atom RMSD of motif residues vs reference | Å | lower is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) |
| `motif.motif_lddt` | Local distance difference test for motif region | - | higher is better | `structure`, `reference`, `motif` | Scaffold-Lab / Standard LDDT |
| `motif.motif_rmsd` | Cα RMSD of functional motif after superposition | A | lower is better | `structure`, `reference`, `motif` | Scaffold-Lab / MotifBench |
| `motif.rmsd` | Backbone RMSD of scaffolded motif residues vs reference motif. Requires ctx.motif.residue_ids as list of (chain, resseq) tuples. | Å | lower is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) / MotifBench |
| `motif.success_rate` | Fraction of samples with motif RMSD below threshold (default 1.0 Å) | - | higher is better | `structure`, `reference`, `motif` | Scaffold-Lab (MIT) |

---

## novelty

7 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `novelty.combined_novelty` | Combined sequence and structure novelty (geometric mean) | - | higher is better | `sequence`, `structure` | ProtGauge / Combined novelty assessment |
| `novelty.fold_novelty_score` | Fold novelty: 1 - (structural/fingerprint similarity to known folds) | - | higher is better | `sequence` | ProtGauge / Structural novelty |
| `novelty.is_novel` | 1.0 if max PDB identity < threshold (default 0.3), else 0.0 | bool | higher is better | `sequence` | PXDesignBench (Apache-2.0) |
| `novelty.max_identity_to_pdb` | Maximum sequence identity to any sequence in the PDB (via MMseqs2). Requires ctx.properties['novelty.db_path'] pointing to an MMseqs2 PDB database. | - | lower is better | `sequence` | PXDesignBench (Apache-2.0) / MMseqs2 |
| `novelty.sequence_identity_to_pdb` | Maximum sequence identity to any sequence in reference database (lower = more novel) | - | lower is better | `sequence` | ProtGauge / Sequence novelty |
| `novelty.sequence_novelty` | Sequence novelty: 1 - max BLAST identity to known proteins | - | higher is better | `sequence` | ProtGauge / BLAST-based novelty |
| `novelty.structure_novelty` | Structure novelty: 1 - max TM-score to PDB structures | - | higher is better | `structure` | ProtGauge / TM-align based novelty |

---

## nucleic_acid

8 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `nucleic_acid.backbone_rmsd` | Phosphate-backbone RMSD of nucleic-acid chains vs reference | Å | lower is better | `structure`, `reference` | PXMeter (Apache-2.0) |
| `nucleic_acid.base_pairing_fraction` | Fraction of standard Watson-Crick base pairs (A-T/U, G-C) in double-stranded nucleic acid | fraction | higher is better | `structure` | PXMeter (Apache-2.0) / Base pairing |
| `nucleic_acid.has_nucleic_chains` | Whether the structure contains nucleic-acid chains (>= 80% NA residues) | bool | - | `structure` | PXMeter (Apache-2.0) |
| `nucleic_acid.major_groove_width` | Estimated major groove width (Å) from cross-strand P-P distances | Å | - | `structure` | El Hassan & Calladine 1998 / PXMeter |
| `nucleic_acid.minor_groove_width` | Estimated minor groove width (Å) from cross-strand P-P distances | Å | - | `structure` | El Hassan & Calladine 1998 / PXMeter |
| `nucleic_acid.rise` | Helical rise per base pair step (Å) | Å | - | `structure` | PXMeter (Apache-2.0) / 3D helical geometry |
| `nucleic_acid.slide` | Lateral base step slide displacement perpendicular to helix axis (Å) | Å | lower is better | `structure` | PXMeter (Apache-2.0) / 3D helical geometry |
| `nucleic_acid.twist` | Helical twist angle (degrees per base pair) | ° | - | `structure` | PXMeter (Apache-2.0) / 3D helical geometry |

---

## sequence

11 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `sequence.aromaticity` | Fraction of aromatic residues (F, W, Y) | fraction | - | `sequence` | Biopython |
| `sequence.blosum_similarity` | BLOSUM62-weighted sequence similarity score | score | higher is better | `sequence` | PXDesignBench / BLOSUM62 matrix |
| `sequence.gravy` | Grand average of hydropathicity (GRAVY) | - | - | `sequence` | Biopython (Kyte & Doolittle 1982) |
| `sequence.identity` | Pairwise sequence identity percentage | % | - | `sequence` | PXDesignBench / Standard practice |
| `sequence.identity_to_reference` | Global sequence identity to reference (pairwise, unweighted) | fraction | higher is better | `sequence`, `reference` | Biopython |
| `sequence.instability_index` | Guruprasad instability index (stability predictor) | - | lower is better | `sequence` | Biopython (Guruprasad et al. 1990) |
| `sequence.isoelectric_point` | Isoelectric point (pI) | pH | - | `sequence` | Biopython |
| `sequence.length` | Number of residues in the input sequence | count | - | `sequence` | ProtGauge |
| `sequence.molar_extinction_coefficient` | Molar extinction coefficient (reduced, 280 nm) | M-1 cm-1 | - | `sequence` | Biopython |
| `sequence.molecular_weight` | Protein molecular weight | Da | - | `sequence` | Biopython |
| `sequence.recovery` | Sequence recovery: percentage of correctly designed residues | % | higher is better | `sequence` | PXDesignBench / Standard practice |

---

## specificity

7 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `specificity.interface_gap` | Gap between best on-target and best off-target interface score | - | higher is better | `structure` | PXDesignBench (Apache-2.0) |
| `specificity.off_target_binding_probability` | Predicted off-target binding probability for similar sequences based on sequence similarity and interface features | - | lower is better | `sequence` | ProtGauge / Selectivity prediction |
| `specificity.off_target_score` | Off-target binding risk: max predicted affinity to non-targets | - | lower is better | `sequence` | ProtGauge / Multi-target docking/prediction |
| `specificity.promiscuity_index` | Promiscuity index: number of significant off-target interactions | count | lower is better | `sequence` | ProtGauge / Promiscuity assessment |
| `specificity.selectivity` | Selectivity score: on-target interface score minus the mean off-target interface score. Requires ctx.properties['specificity.off_targets'] as a list of EvaluationContext-like objects with interface scores. | - | higher is better | `structure` | PXDesignBench (Apache-2.0) |
| `specificity.specificity_ratio` | Specificity ratio: target affinity / max off-target affinity | - | higher is better | `sequence` | ProtGauge / Binding selectivity assessment |
| `specificity.target_selectivity_ratio` | Target selectivity ratio: target binding score / max(off-target binding scores) | - | higher is better | `sequence` | ProtGauge / Selectivity scoring |

---

## structure

23 metrics.

| Metric | Description | Unit | Direction | Requires | Source |
|---|---|---|---|---|---|
| `structure.backbone_rmsd` | Backbone RMSD (N,CA,C,O) after superposition | A | lower is better | `structure`, `reference` | PXMeter / ProtGauge |
| `structure.calpha_rmsd` | Cα RMSD after superposition | A | lower is better | `structure`, `reference` | PXMeter / ProtGauge |
| `structure.chain_break_count` | Number of consecutive intra-chain CA-CA distances exceeding max_ca_dist (4.2 A) | count | lower is better | `structure` | ProtGauge / Standard geometry validation |
| `structure.clashscore` | Normalized van der Waals clash score per 1000 atoms (MolProbity-inspired) | clashes/1000 atoms | lower is better | `structure` | MolProbity |
| `structure.contact_order` | Relative contact order (Plaxco et al. 1998) for protein backbone fold topology | fraction | - | `structure` | Plaxco, Simons & Baker 1998 (JMB 277:985-994) |
| `structure.dockq` | DockQ combined docking quality score (Fnat, iRMSD, receptor-aligned LRMSD) | - | higher is better | `structure`, `reference`, `binder_chains`, `target_chains` | PXMeter / Bjerrum & Bhardwaj 2017 (10.1371/journal.pone.0161879) |
| `structure.fnat` | Fraction of native contacts preserved (DockQ component) | fraction | higher is better | `structure`, `reference`, `binder_chains`, `target_chains` | PXMeter / Bjerrum & Bhardwaj 2017 |
| `structure.gdt_1a` | Percentage of Cα atoms within 1Å of reference | % | higher is better | `structure`, `reference` | PXMeter / CASP evaluation |
| `structure.gdt_ha` | GDT-HA: Global Distance Test High Accuracy (avg over 0.5,1,2,4Å) | % | higher is better | `structure`, `reference` | PXMeter / CASP evaluation |
| `structure.gdt_ts` | GDT-TS: Global Distance Test Total Score (avg over 1,2,4,8Å) | % | higher is better | `structure`, `reference` | PXMeter / CASP evaluation (Zemla 2003, 10.1093/nar/gkg571) |
| `structure.heavyatom_rmsd` | All heavy-atom RMSD after superposition | A | lower is better | `structure`, `reference` | PXMeter / ProtGauge |
| `structure.helix_fraction` | Fraction of residues in α-helix | fraction | - | `structure` | ProtGauge (phi/psi Ramachandran assignment via Biopython) |
| `structure.lddt` | Global lDDT (Cα) vs reference | - | higher is better | `structure`, `reference` | PXMeter / OpenStructure (Mariani et al. 2013) |
| `structure.lddt_per_residue` | Per-residue lDDT (Cα) vs reference | - | higher is better | `structure`, `reference` | PXMeter / OpenStructure (Mariani et al. 2013) |
| `structure.loop_fraction` | Fraction of residues in loop / coil | fraction | - | `structure` | ProtGauge (phi/psi Ramachandran assignment via Biopython) |
| `structure.radius_of_gyration` | Radius of gyration: measure of protein compactness | Å | lower is better | `structure` | ProtGauge |
| `structure.ramachandran_favored_fraction` | Fraction of residues in favored Ramachandran regions | fraction | higher is better | `structure` | MolProbity / Lovell et al. 2003 |
| `structure.ramachandran_outlier_fraction` | Fraction of residues outside favored/allowed Ramachandran regions | fraction | lower is better | `structure` | MolProbity / Lovell et al. 2003 |
| `structure.sasa_per_residue` | Per-residue solvent-accessible surface area | Å² | higher is better | `structure` | Biopython Bio.PDB.SASA.ShrakeRupley |
| `structure.sasa_total` | Total solvent-accessible surface area | Å² | higher is better | `structure` | Biopython Bio.PDB.SASA.ShrakeRupley |
| `structure.secondary_structure` | Per-residue secondary structure code (0=loop, 1=helix, 2=sheet); use assign_secondary_structure() for the H/E/L string | code | - | `structure` | ProtGauge (phi/psi Ramachandran assignment via Biopython) |
| `structure.sheet_fraction` | Fraction of residues in β-sheet | fraction | - | `structure` | ProtGauge (phi/psi Ramachandran assignment via Biopython) |
| `structure.tm_score` | TM-score of predicted model vs reference | - | higher is better | `structure`, `reference` | PXMeter / Zhang & Skolnick 2004 |
