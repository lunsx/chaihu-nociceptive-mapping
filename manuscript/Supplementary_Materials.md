# Supplementary Materials

## DECIMAP: a falsifiable, physics-constrained computational framework for screening cross-organ cell-cell communication

This document provides the implementation details, derivations, database versions, and full machine-readable tables that support the main manuscript. Every quantitative value in the tables below is generated directly from the versioned analysis scripts and the curated source files; no value is imputed where a measured affinity is absent.

# Part 1. Supplementary Methods

## S1. Database versions and scope

Pair-specific binding affinities were drawn from resources whose access status and version were recorded at the time of analysis. The IUPHAR/BPS Guide to Pharmacology download page was release 2026.2 (data file version 2026.3.1, published 2026-10-12); its FAQ states that complex receptors are mapped at the minimal 1:1 level to the directly binding subunit. The integrated PPB-Affinity resource was obtained from its public GitHub repository and contains 12,062 entries with a reported KD. Protein-protein thermodynamics resources reviewed for coverage included SKEMPI v2.0, PROXiMATE, Affinity Benchmark, AB-Bind, SAbDab, ATLAS, PPB-Affinity, and the membrane-specific MPAD; most require a PDB structure and are dominated by soluble, antibody, or TCR interactions. The membrane-specific MPAD contains 5,376 membrane PPIs but its full dataset requires a request form and was not obtained. ChEMBL is a small-molecule medicinal-chemistry resource and does not catalogue direct endogenous protein-to-receptor binding, so it was not used for endogenous pair affinities.

## S2. Pair-specific curation rules and exclusions

A pair-specific affinity was used only when it described direct, endogenous protein binding to the cognate receptor with an explicit source and assay. Following the IUPHAR convention, complex receptors were mapped at the minimal 1:1 level to the subunit that directly binds the ligand. Measurements against therapeutic antibodies or viral binding proteins were excluded because they do not represent the endogenous signaling receptor; within PPB-Affinity such entries were flagged in a separate audit table and removed. Receptor-level median affinities were not substituted for an unavailable pair-specific value. When several measurements existed, the median was retained together with the reported minimum and maximum so that method-driven spread is visible rather than hidden.

## S3. Targeted literature curation

For paths not covered by batch-queryable resources, the primary literature was read for each well-studied pair. Only direct equilibrium binding measurements (for example SPR, BLI, ITC, or saturation cell binding) with an explicit source were retained. Functional potency values such as calcium-flux, migration, or proliferation EC50 were not substituted for a binding KD when no equilibrium affinity was available. The assay type, measured range, and dependence on lipidation, oligomerization, or co-factors were recorded per pair. Two paths were deliberately left without a value: ANXA1-FPR3 because no FPR3-specific affinity exists and an FPR2 value cannot be substituted, and CCL28-CCR10 because only functional EC50 and no absolute KD are available.

## S4. Occupancy and enrichment-factor derivation

Under a single-site Langmuir model with free ligand concentration c and dissociation constant Kd, baseline receptor occupancy is

\[\theta_0 = \frac{c}{c+K_d}.\]

The enrichment factor required to reach 20% occupancy is defined by inverting the same equation at \(\theta=0.20\):

\[E_{20} = 0.25\,\frac{K_d}{c}.\]

The thresholds are \(E_{20}\leq 10\) for Tier 1 (circulation accessible) and \(E_{20}\leq 100\) for Tier 2 (local enrichment); paths above 100 remain Tier 3. Because c is taken from total plasma concentration, the computed occupancy is an upper-bound estimate for ligands that circulate in a latent, particle-bound, or co-factor-dependent form.

## S5. Receptor functional classification

Each receptor was annotated by functional class so that high occupancy at a non-signaling receptor is not misread as communication. The classes are signaling receptor, endocytic clearance receptor, decoy receptor, and co-receptor. The LCN2-SLC22A17 pair, despite a very high computed occupancy, is excluded from signaling links because SLC22A17 is an endocytic clearance receptor and its sub-nanomolar value derives from a mouse system with disputed human relevance. Decoy receptors such as IL1R2 bind ligand without initiating signaling.

# Part 2. Supplementary Tables

## Table S1. Targeted-literature pair affinities (22 paths)

| Path | Ligand-Receptor | Kd median (nM) | Kd min (nM) | Kd max (nM) | theta0 | E20 | Tier | Receptor class | Recommendation |
|---|---|---|---|---|---|---|---|---|---|
| P0829 | LCN2-SLC22A17 | 0.092 | 0.092 | 10000 | 0.9830 | 0.00433 | Tier1 | Endocytic clearance receptor (non-signaling) | Excluded from signaling (endocytic receptor); 92 pM from disputed mouse data |
| P0034 | APOE-TREM2 | 300 | 6.7 | 590 | 0.8377 | 0.0484 | Tier1 | Myeloid immune receptor | Physical Tier1, myeloid immune receptor; secondary candidate, needs validation |
| P0038 | BMP10-ALK1 | 0.02 | 0.01 | 0.034 | 0.6960 | 0.109 | Tier1 | BMP signaling receptor complex | Physical Tier1 but supply not robust; not promoted |
| P0272 | GDF2-ALK1 | 0.045 | 0.045 | 0.048 | 0.5093 | 0.241 | Tier1 | BMP signaling receptor complex | Physical Tier1, BMP receptor complex; secondary candidate, needs validation |
| P0567 | TGFB1-TGFBR2 | 0.113 | 0.05 | 1.37 | 0.2048 | 0.971 | Tier1 | TGF signaling receptor (kinase) | Physical Tier1, TGF receptor kinase; secondary candidate, needs validation |
| P0457 | PDGFB-PDGFR | 1 | 0.5 | 830 | 0.1662 | 1.25 | Tier1 | RTK signaling receptor | Physical Tier1, RTK; secondary candidate, needs validation |
| P0593 | TNFSF13B-BCMA | 0.223 | 0.15 | 1550 | 0.0780 | 2.96 | Tier1 | B-cell immune receptor | Physical Tier1, B-cell receptor; secondary candidate, needs validation |
| P0591 | TNFSF13B-TACI | 0.265 | 0.16 | 0.38 | 0.0665 | 3.51 | Tier1 | B-cell immune receptor | Physical Tier1, B-cell receptor; secondary candidate, needs validation |
| P0589 | TNFSF13-TACI | 6.4 | 6.4 | 75 | 0.0539 | 4.39 | Tier1 | B-cell immune receptor | Physical Tier1, B-cell receptor; secondary candidate, needs validation |
| P0263 | GAS6-AXL | 2 | 0.18 | 4 | 0.0489 | 4.87 | Tier1 | TAM signaling receptor (PtdSer co-assembly) | Physical Tier1, TAM receptor (PtdSer); secondary candidate, needs validation |
| P0265 | GAS6-TYRO3 | 4.2 | 4.2 | 10.8 | 0.0239 | 10.2 | Tier2 | TAM signaling receptor (PtdSer co-assembly) | Physical Tier2, TAM receptor (PtdSer) |
| P0590 | TNFSF13-BCMA | 16 | 1.88 | 16 | 0.0223 | 11 | Tier2 | B-cell immune receptor | Physical Tier2, B-cell receptor |
| P0609 | VEGFA-NRP2 | 0.7 | 0.7 | 3 | 0.0181 | 13.6 | Tier2 | Co-receptor (non-standalone) | Physical Tier2, co-receptor (non-standalone) |
| P0811 | CD40LG-CD40 | 2 | 0.5 | 7 | 0.0131 | 18.9 | Tier2 | Immune co-stimulatory receptor | Physical Tier2, immune co-stimulatory receptor |
| P0264 | GAS6-MERTK | 9.7 | 0.3 | 9.7 | 0.0105 | 23.6 | Tier2 | TAM signaling receptor (PtdSer co-assembly) | Physical Tier2, TAM receptor (PtdSer) |
| P0450 | PGF-FLT1 | 0.17 | 0.17 | 0.25 | 0.0059 | 42 | Tier2 | VEGFR1 RTK (often decoy) | Physical Tier2 but supply not robust; not promoted |
| P0594 | TNFSF14-LTBR | 1.3 | 0.017 | 126 | 0.0012 | 209 | Tier3 (local) | Immune co-stimulatory receptor | Negligible plasma occupancy; remains local |
| P0592 | TNFSF13B-BAFFR | 16 | 16 | 16 | 0.0012 | 212 | Tier3 (local) | B-cell immune receptor | Negligible plasma occupancy; remains local |
| P0579 | FASLG-FAS | 14 | 11.6 | 70 | 0.0002 | 1.5e+03 | Tier3 (local) | Death receptor (apoptosis) | Negligible plasma occupancy; remains local |
| P0348 | IL1B-IL1R1 | 1 | 0.03 | 1 | 0.0001 | 4.58e+03 | Tier3 (local) | IL1 signaling receptor | Negligible plasma occupancy; remains local |
| P0581 | TNFSF10-DR4 | 70 | 59 | 70 | 0.0000 | 8.44e+03 | Tier3 (local) | Death receptor (apoptosis) | Negligible plasma occupancy; remains local |
| P0349 | IL1B-IL1R2 | 2 | 2 | 2.2 | 0.0000 | 9.15e+03 | Tier3 (local) | Decoy receptor | Negligible plasma occupancy; remains local |

## Table S2. First-round pair-specific affinities (9 paths)

| Path | Ligand | Receptor | Kd median (nM) | Kd min (nM) | Kd max (nM) | Assay | Source | Binding subunit(s) |
|---|---|---|---|---|---|---|---|---|
| P0344 | IL18 | IL18_receptor | 42 | 15 | 69 | Kd | PPB-Affinity | IL18R1;IL18RAP |
| P0495 | PSAP | O15354 | 7 | 7 | 7 | EC50 | IUPHAR | GPR37 |
| P0496 | PSAP | O60883 | 5 | 5 | 5 | EC50 | IUPHAR | GPR37L1 |
| P0511 | RSPO3 | Q9BXB1 | 1.11 | 0.02 | 2.2 | EC50;Kd | IUPHAR | LGR4 |
| P0512 | RSPO3 | O75473 | 0.01 | 0.01 | 0.01 | EC50 | IUPHAR | LGR5 |
| P0513 | RSPO3 | Q9HBX8 | 1.7 | 1.7 | 1.7 | IC50 | IUPHAR | LGR6 |
| P0574 | TGFB3 | TGFbeta_receptor2 | 397 | 294 | 500 | Kd | IUPHAR;PPB-Affinity | TGFBR2;ACVR1 |
| P0577 | TGFB3 | TGFbeta_receptor1 | 397 | 294 | 500 | Kd | IUPHAR;PPB-Affinity | TGFBR1;TGFBR2 |
| P0606 | VEGFA | FLT1_complex | 5.115 | 0.23 | 10 | Kd | IUPHAR | FLT1;KDR |

## Table S3. Updated evidence-tier distribution across all 856 paths

| Updated evidence tier | Count |
|---|---|
| Tier3, supply not robust | 651 |
| Excluded, receptor undetectable in DRG | 83 |
| Tier3, insufficient data (mainstream resources exhausted) | 63 |
| Tier3, local paracrine, robust supply | 35 |
| Excluded, non-cognate pair | 9 |
| Tier2, local enrichment, robust supply | 4 |
| Tier3, local paracrine (pair Kd available) | 3 |
| Tier3, insufficient data (Kd but no plasma) | 3 |
| Tier1, circulation accessible, robust supply | 2 |
| Tier1, circulation accessible (provisional) | 2 |
| Tier2, local enrichment | 1 |

## Table S4. Threshold sensitivity of external replication

| Detection threshold | Receptor replication | Ligand local source | Complete local unit |
|---|---|---|---|
| 0.01 | 0.912 | 0.894 | 0.832 |
| 0.05 | 0.788 | 0.885 | 0.726 |
| 0.1 | 0.752 | 0.885 | 0.699 |

## Table S5. The 46 paths that remain unassigned after targeted curation

| Path | Ligand | Receptor | Plasma concentration (M) |
|---|---|---|---|
| P0003 | ADM | RAMP3_complex | 1.636e-12 |
| P0012 | AGRN | LRP4_MUSK_complex | 7.362e-11 |
| P0013 | AGRN | Q13332 | 7.362e-11 |
| P0025 | ANXA1 | P25089 | 2.237e-10 |
| P0109 | CCL2 | Q16570 | 3.347e-11 |
| P0110 | CCL2 | O00590 | 3.347e-11 |
| P0113 | CCL21 | Q9NPB9 | 1.925e-11 |
| P0124 | CCL28 | P46092 | 7.003e-10 |
| P0127 | CCL4 | O00590 | 1.694e-11 |
| P0129 | CCL5 | Q16570 | 2.472e-09 |
| P0130 | CCL5 | O00590 | 2.472e-09 |
| P0161 | CXCL14 | P61073 | nan |
| P0164 | CXCL3 | P25025 | nan |
| P0169 | CXCL8 | Q16570 | 6.821e-13 |
| P0211 | AREG | P00533 | nan |
| P0273 | GDF2 | ACVL1_BMPR2 | 4.670e-11 |
| P0313 | IGFBP3 | Q86XT9 | 1.026e-07 |
| P0381 | AGRN | P13591 | 7.362e-11 |
| P0385 | MDK | P23471 | 1.007e-11 |
| P0394 | NTN4 | Q16620 | nan |
| P0395 | NTN4 | Q8IZJ1 | nan |
| P0396 | NTN4 | Q6UXZ4 | nan |
| P0417 | NTF3 | P08138 | nan |
| P0418 | NTF3 | P04629 | nan |
| P0419 | NTF3 | Q16620 | nan |
| P0420 | NTF3 | Q16288 | nan |
| P0517 | RELN | Q14114 | 1.159e-10 |
| P0518 | RELN | P98155 | 1.159e-10 |
| P0529 | SEMA3F | O60462 | 6.223e-11 |
| P0568 | TGFB1 | integrin_aVb6_complex | 2.910e-11 |
| P0569 | TGFB1 | TGFbeta_receptor1 | 2.910e-11 |
| P0570 | TGFB1 | Q03167 | 2.910e-11 |
| P0575 | TGFB3 | integrin_aVb6_complex | 9.466e-13 |
| P0576 | TGFB3 | integrin_aVb8_complex | 9.466e-13 |
| P0578 | TGFB3 | Q03167 | 9.466e-13 |
| P0583 | TNFSF10 | O14798 | 2.073e-12 |
| P0584 | TNFSF10 | Q9UBN6 | 2.073e-12 |
| P0585 | TNFSF10 | O00300 | 2.073e-12 |
| P0586 | TNFRSF11B | O14788 | nan |
| P0611 | VEGFB | FLT1_complex | 8.610e-12 |
| P0810 | ALCAM | P30203 | 6.067e-10 |
| P0813 | CD40LG | integrin_a5b1_complex | 2.651e-11 |
| P0814 | SIGLEC10 | P31358 | nan |
| P0821 | FBN1 | integrin_a5b1_complex | 3.522e-10 |
| P0828 | LAMA2 | Q86SQ4 | 1.338e-10 |
| P0851 | TGM2 | Q9Y653 | 1.254e-11 |

# Part 3. Supplementary Figures

![Figure S1. Baseline plasma occupancy across the 22 curated paths.](../figures/fig_round2_occupancy.png)

**Figure S1.** Baseline plasma occupancy across the 22 curated paths, with the 20% occupancy reference line.

![Figure S2. Enrichment factor E20 across the 22 curated paths.](../figures/fig_round2_affinity.png)

**Figure S2.** Enrichment factor E20 across the 22 curated paths on a log scale, with the Tier 1 and Tier 2 threshold lines.
