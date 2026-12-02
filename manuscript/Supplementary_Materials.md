# Supplementary Materials

## DECIMAP 3.0: a falsifiable, physics-constrained computational framework for screening cross-organ cell-cell communication

This document provides the implementation details, derivations, database versions, and full machine-readable tables that support the main manuscript. Every quantitative value in the tables below is generated directly from the versioned analysis scripts and the curated source files; no value is imputed where a measured affinity is absent.

# Part 1. Supplementary Methods

## S1. Database versions and scope

Pair-specific binding affinities were drawn from resources whose access status and version were recorded at the time of analysis. The IUPHAR/BPS Guide to Pharmacology download page was release 2026.2 (data file version 2026.3.1, published 2026-10-12); its FAQ states that complex receptors are mapped at the minimal 1:1 level to the directly binding subunit. The integrated PPB-Affinity resource was obtained from its public GitHub repository and contains 12,062 entries with a reported KD. Protein-protein thermodynamics resources reviewed for coverage included SKEMPI v2.0, PROXiMATE, Affinity Benchmark, AB-Bind, SAbDab, ATLAS, PPB-Affinity, and the membrane-specific MPAD; most require a PDB structure and are dominated by soluble, antibody, or TCR interactions. The membrane-specific MPAD contains 5,376 membrane PPIs but its full dataset requires a request form and was not obtained. ChEMBL is a small-molecule medicinal-chemistry resource and does not catalogue direct endogenous protein-to-receptor binding, so it was not used for endogenous pair affinities.

## Table S1a. Input resource versions and provenance.

| Resource | Use | Version / snapshot | Platform / assay | Local file / pointer |
|---|---|---|---|---|
| Human Protein Atlas Blood Atlas [uhlen2015hpa, uhlen2019secretome] | Ligand blood/plasma concentration (pg/L) | HPA Blood Atlas online snapshot cached during the 2026-11 analysis period; exact release version not separately recorded in the local cache | Antibody immunoassay (IM) preferred; mass spectrometry (MS) fallback | `ligand_blood_concentration.csv` (blood_IM_pg_per_L, blood_MS_pg_per_L) |
| IUPHAR/BPS Guide to Pharmacology | Pair/receptor affinity, complex subunit mapping | Data file version 2026.3.1, published 2026-10-12 | Curated endogenous ligand–receptor interactions | `interactions.csv`, `GtP_to_UniProt_mapping.csv` |
| PPB-Affinity (public GitHub) | Integrated protein–protein affinities with KD | GitHub `main` @ commit f1a1698ba8 (2024-08-22); 12,062 KD entries; cached during the 2026-11 analysis period | Curated PPI affinity compilation | `PPB-Affinity.xlsx` |
| HGNC–MGI official symbol correspondence | Human-to-mouse receptor mapping | Official gene-symbol convention; unresolved IDs kept missing | Symbol ortholog lookup | Applied in `31_endpoints` replication scripts |

Plasma concentration was converted from pg/L to molar units using the ligand molecular mass (UniProt kDa). Where both IM and MS values existed, IM was used; otherwise MS was used. No imputation was performed for missing concentrations.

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

To correct this upper bound, an active-fraction prior \(f_{\mathrm{act}}\in[0,1]\) was assigned by mechanism: a narrow low band for latent ligands (e.g. TGF-beta1), an intermediate band for lipoprotein-particle-bound ligands (e.g. APOE), a co-assembly band for co-factor-dependent ligands (e.g. GAS6), and a near-unity band for freely circulating ligands. The corrected occupancy is

\[\theta=\frac{f_{\mathrm{act}}\,c}{f_{\mathrm{act}}\,c+K_d}.\]

The corresponding corrected enrichment factor is

\[E_{20}=\frac{0.25\,K_d}{f_{\mathrm{act}}\,c},\]

which reduces to \(0.25\,K_d/c\) when \(f_{\mathrm{act}}=1\).

In a Monte Carlo step, \(f_{\mathrm{act}}\) and the measured \(K_d\) range were sampled jointly, and median \(\theta\) and E20 with 95% intervals were reported. The \(f_{\mathrm{act}}\) bands are mechanistic priors rather than measured free concentrations, and were not anchored to an independent measured binding dataset. Receptors annotated as endocytic, decoy, or co-receptor were excluded from signaling occupancy.

The occupancy model is a single-site, independent-binding, equilibrium Langmuir approximation. It does not model receptor dimerization or cooperative binding, receptor internalization and recycling, ligand degradation and turnover within tissue, or concentration gradients across the endothelium and perineurial sheath; plasma total concentration is treated as the concentration at the receptor, which is a conservative upper bound for latent, particle-bound, or co-factor-dependent ligands.

## S5. Receptor functional classification

Each receptor was annotated by functional class so that high occupancy at a non-signaling receptor is not misread as communication. The classes are signaling receptor, endocytic clearance receptor, decoy receptor, and co-receptor. The LCN2-SLC22A17 pair, despite a very high computed occupancy, is excluded from signaling links because SLC22A17 is an endocytic clearance receptor and its sub-nanomolar value derives from a mouse system with disputed human relevance. Decoy receptors such as IL1R2 bind ligand without initiating signaling.

# Part 2. Supplementary Tables

## Table S1. Targeted-literature pair affinities (22 paths)

| Path | Ligand-Receptor | Kd median (nM) | Kd min (nM) | Kd max (nM) | theta0 | E20 | Baseline physical tier (total plasma) | Receptor class | Recommendation |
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

The "Baseline physical tier" column in Table S1 is the **baseline physical tier** computed from total plasma concentration without active-fraction (f_act) correction; active-fraction-corrected occupancy and E20 are reported in Table S10, and the corrected band-sensitivity tier in Table S11. The two tier calibers are not directly comparable. A Table S1 baseline tier must not be used to promote a path to a principal candidate; promotion relies on the corrected estimates in Tables S10/S11 together with supply robustness.

## Table S2. First-round pair-specific curated values (9 paths: 4 equilibrium binding Kd, 5 functional potency)

| Path | Ligand | Receptor | Kd/ potency median (nM) | min (nM) | max (nM) | Assay | Affinity type | Source | Binding subunit(s) |
|---|---|---|---|---|---|---|---|---|---|
| P0344 | IL18 | IL18_receptor | 42 | 15 | 69 | Kd | binding_Kd | PPB-Affinity | IL18R1;IL18RAP |
| P0495 | PSAP | O15354 | 7 | 7 | 7 | EC50 | functional_potency | IUPHAR | GPR37 |
| P0496 | PSAP | O60883 | 5 | 5 | 5 | EC50 | functional_potency | IUPHAR | GPR37L1 |
| P0511 | RSPO3 | Q9BXB1 | 1.11 | 0.02 | 2.2 | EC50 (potency; no equilibrium Kd) | functional_potency | IUPHAR | LGR4 |
| P0512 | RSPO3 | O75473 | 0.01 | 0.01 | 0.01 | EC50 | functional_potency | IUPHAR | LGR5 |
| P0513 | RSPO3 | Q9HBX8 | 1.7 | 1.7 | 1.7 | IC50 | functional_potency | IUPHAR | LGR6 |
| P0574 | TGFB3 | TGFbeta_receptor2 | 397 | 294 | 500 | Kd | binding_Kd | IUPHAR;PPB-Affinity | TGFBR2;ACVR1 |
| P0577 | TGFB3 | TGFbeta_receptor1 | 397 | 294 | 500 | Kd | binding_Kd | IUPHAR;PPB-Affinity | TGFBR1;TGFBR2 |
| P0606 | VEGFA | FLT1_complex | 5.115 | 0.23 | 10 | Kd | binding_Kd | IUPHAR | FLT1;KDR |

Functional-potency values (EC50/IC50) are downstream functional effects, not equilibrium binding affinities; they do not enter the Langmuir occupancy/E20/tier calculation. The five functional_potency paths are retained only as provisional functional-binding leads or data-insufficient cases, pending a measured equilibrium Kd.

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
| Provisional functional-binding lead (no equilibrium binding Kd) | 2 |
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

## Table S6. Four-state evidence classification across all 856 paths

| Evidence state | Evidence nature | Count |
|---|---|---|
| Not_supported | evidence of absence | 743 |
| Inconclusive | absence of evidence | 66 |
| Surviving | supported | 45 |
| Falsified_longrange | evidence of absence (long-range delivery) | 2 |

## Table S7. Donor-level mixed-effects model for 54 candidate ligands

Pseudobulk counts per donor and cell type; disease fixed effect, donor random effect. PSC and PBC log-fold-changes, raw p-values, and Benjamini–Hochberg q-values (corrected within the 54-ligand candidate subset) are shown, together with the LODO and mixed-model PSC sign and their agreement. The design is non-paired and donors are nested within condition; donor-level variance fraction was not estimable under this fit (donor_var_frac = NA). Twenty-three PSC and 22 PBC effects reach q<0.05; ligands with raw p<0.05 but q≥0.05 are exploratory direction only.

| Ligand | PSC logFC | PSC p | PSC q | PBC logFC | PBC p | PBC q | LODO PSC sign | dream PSC sign | Direction agree |
|---|---|---|---|---|---|---|---|---|---|
| CCL5 | 3.593 | 0.002 | 0.008 | 5.327 | 0.002 | 0.010 | 1 | 1 | True |
| CCL4 | 3.400 | 0.007 | 0.019 | 5.147 | 0.006 | 0.018 | 1 | 1 | True |
| ANXA1 | 3.345 | <0.001 | <0.001 | 3.719 | <0.001 | 0.004 | 1 | 1 | True |
| AREG | 3.055 | 0.004 | 0.014 | 5.860 | <0.001 | 0.004 | 1 | 1 | True |
| TGFB1 | 2.957 | <0.001 | <0.001 | 3.927 | <0.001 | 0.001 | 1 | 1 | True |
| APOE | -2.925 | 0.045 | 0.089 | -1.769 | 0.389 | 0.536 | -1 | -1 | True |
| CXCL2 | -2.745 | 0.033 | 0.068 | -1.598 | 0.372 | 0.529 | -1 | -1 | True |
| LGALS3 | 2.686 | <0.001 | <0.001 | 2.789 | <0.001 | 0.004 | 1 | 1 | True |
| EFNA1 | -2.537 | 0.002 | 0.008 | -1.952 | 0.070 | 0.130 | -1 | -1 | True |
| LGALS9 | 2.375 | <0.001 | <0.001 | 2.819 | <0.001 | <0.001 | 1 | 1 | True |
| VEGFB | 2.291 | 0.005 | 0.016 | 3.846 | 0.003 | 0.011 | 1 | 1 | True |
| IL1B | 2.225 | 0.053 | 0.101 | 2.000 | 0.225 | 0.369 | 1 | 1 | True |
| TGM2 | -1.963 | 0.012 | 0.032 | -1.184 | 0.264 | 0.420 | -1 | -1 | True |
| IL18 | 1.942 | 0.001 | 0.008 | 3.319 | <0.001 | 0.004 | 1 | 1 | True |
| FLT3LG | 1.886 | <0.001 | 0.006 | 2.209 | 0.005 | 0.016 | 1 | 1 | True |
| SIGLEC10 | 1.854 | 0.005 | 0.016 | 2.922 | 0.004 | 0.015 | 1 | 1 | True |
| CD40LG | 1.829 | <0.001 | 0.002 | 2.192 | 0.001 | 0.007 | 1 | 1 | True |
| PDGFA | 1.728 | <0.001 | 0.001 | 2.366 | <0.001 | 0.003 | 1 | 1 | True |
| CXCL8 | 1.630 | 0.079 | 0.138 | 3.012 | 0.036 | 0.077 | 1 | 1 | True |
| TNFSF13 | 1.610 | <0.001 | 0.003 | 2.367 | <0.001 | 0.004 | 1 | 1 | True |
| FASLG | 1.549 | 0.002 | 0.008 | 2.079 | 0.004 | 0.015 | 1 | 1 | True |
| VEGFA | -1.433 | 0.084 | 0.143 | 0.140 | 0.905 | 0.922 | -1 | -1 | True |
| MDK | 1.348 | 0.019 | 0.045 | 2.605 | 0.004 | 0.015 | 1 | 1 | True |
| CCL28 | 1.255 | 0.003 | 0.012 | 1.661 | 0.007 | 0.019 | 1 | 1 | True |
| TNFSF13B | 1.197 | 0.005 | 0.015 | 1.693 | 0.006 | 0.018 | 1 | 1 | True |
| CXCL3 | 1.139 | 0.234 | 0.351 | 0.914 | 0.516 | 0.631 | 1 | 1 | True |
| ADM | 1.034 | 0.176 | 0.272 | 2.708 | 0.026 | 0.060 | 1 | 1 | True |
| CCL21 | 1.019 | 0.025 | 0.056 | 2.565 | <0.001 | 0.005 | 1 | 1 | True |
| NTN4 | -0.974 | 0.089 | 0.145 | -0.521 | 0.519 | 0.631 | -1 | -1 | True |
| EDN1 | 0.864 | 0.071 | 0.131 | 1.740 | 0.020 | 0.049 | 1 | 1 | True |
| SEMA3F | 0.858 | 0.018 | 0.044 | 1.465 | 0.008 | 0.021 | 1 | 1 | True |
| GAS6 | 0.824 | 0.121 | 0.192 | 1.614 | 0.048 | 0.096 | 1 | 1 | True |
| PDGFB | 0.806 | 0.073 | 0.131 | 1.589 | 0.022 | 0.053 | 1 | 1 | True |
| CCL2 | 0.784 | 0.408 | 0.537 | 0.579 | 0.680 | 0.749 | 1 | 1 | True |
| LCN2 | -0.764 | 0.319 | 0.442 | -0.966 | 0.397 | 0.536 | -1 | -1 | True |
| PSAP | 0.734 | 0.029 | 0.062 | 0.927 | 0.059 | 0.113 | 1 | 1 | True |
| ALCAM | -0.648 | 0.306 | 0.435 | 0.686 | 0.463 | 0.610 | -1 | -1 | True |
| CXCL6 | 0.634 | 0.007 | 0.019 | 1.598 | <0.001 | 0.002 | 1 | 1 | True |
| PPIA | 0.634 | 0.002 | 0.008 | 0.418 | 0.104 | 0.187 | 1 | 1 | True |
| TNFSF14 | -0.507 | 0.577 | 0.693 | -0.601 | 0.659 | 0.741 | -1 | -1 | True |
| IGFBP3 | -0.432 | 0.595 | 0.699 | 0.362 | 0.764 | 0.809 | -1 | -1 | True |
| LAMA2 | 0.355 | 0.252 | 0.367 | 0.962 | 0.046 | 0.095 | 1 | 1 | True |
| TGFB3 | 0.327 | 0.457 | 0.587 | 0.705 | 0.282 | 0.428 | 1 | 1 | True |
| CXCL14 | -0.323 | 0.500 | 0.628 | -0.016 | 0.982 | 0.982 | -1 | -1 | True |
| HGF | 0.253 | 0.694 | 0.797 | 1.047 | 0.286 | 0.428 | -1 | 1 | False |
| NTF3 | -0.252 | 0.347 | 0.468 | -0.177 | 0.648 | 0.741 | -1 | -1 | True |
| TNFSF10 | 0.222 | 0.526 | 0.646 | 0.122 | 0.811 | 0.842 | 1 | 1 | True |
| CXCL12 | 0.218 | 0.787 | 0.833 | 1.231 | 0.316 | 0.462 | 1 | 1 | True |
| AGRN | -0.163 | 0.751 | 0.812 | 0.485 | 0.526 | 0.631 | -1 | -1 | True |
| TNFRSF11B | 0.124 | 0.752 | 0.812 | 0.920 | 0.130 | 0.226 | -1 | 1 | False |
| RELN | -0.116 | 0.843 | 0.875 | 0.329 | 0.706 | 0.763 | -1 | -1 | True |
| RSPO3 | -0.092 | 0.736 | 0.812 | 0.237 | 0.551 | 0.647 | -1 | -1 | True |
| FBN1 | 0.057 | 0.875 | 0.891 | 0.821 | 0.139 | 0.235 | -1 | 1 | False |
| GDF2 | 0.019 | 0.938 | 0.938 | 0.245 | 0.509 | 0.631 | -1 | 1 | False |

## Table S8. Three independent validation endpoints (113 gated paths)

| Endpoint | Assessable | Positive | Positive % | Denominator for Positive % | Note |
|---|---|---|---|---|---|
| expression_replication | 113 | 91 | 80.5 | 113 gated paths | Detectability replication across human DRG / mouse sciatic nerve / hPSC sensory neuron; Positive% = 91/113. |
| perturbation_injury_treatment_response | 113 | 77 | 68.1 | 113 gated paths | Receptor-side response to TGF-beta stimulation, nerve injury, or disease/treatment; partial coverage only; Positive% = 77/113. |
| spatial_proximity | 0 | NA | NA | NA | Not assessable: no spatial dataset; cross-organ pair cannot be co-localized in one section. |
| expression_method_consistency | 91 | 36 | 31.9 | 113 gated paths | Paths replicated in ALL three expression datasets (intersection). Assessable 91 = paths detected in ≥1 dataset; Positive% = 36/113, not 36/91. Single-method replication not treated as consensus. |

## Table S9. Threshold-sensitive paths by same-decision probability (SDP)

| Path | Ligand | Receptor | E20 | Base tier | SDP | Threshold flips |
|---|---|---|---|---|---|---|
| P0265 | GAS6 | Q06418 | 10.22 | Tier2 | 0.667 | 3 |
| P0590 | TNFSF13 | Q02223 | 10.97 | Tier2 | 0.667 | 3 |
| P0606 | VEGFA | FLT1_complex | 99.20 | Tier2 | 0.667 | 3 |
| P0609 | VEGFA | O60462 | 13.58 | Tier2 | 0.667 | 3 |
| P0811 | CD40LG | P25942 | 18.86 | Tier2 | 0.667 | 3 |

SDP is computed over every path with a baseline E20 estimate, including non-signaling endocytic/decoy/co-receptor paths. The P0609 VEGFA–NRP2 entry is such a co-receptor, excluded from signaling occupancy in Table S10; its SDP describes only the threshold robustness of the baseline E20 tier and does not qualify NRP2 as a standalone communication link.

## Table S10. Active-fraction-corrected occupancy and E20 with 95% Monte Carlo intervals

| Ligand–receptor | Mechanism band | theta median | theta 95% low | theta 95% high | E20 median | E20 95% low | E20 95% high | Original E20 | Note |
|---|---|---|---|---|---|---|---|---|---|
| LCN2-SLC22A17 | non_signaling | NA | NA | NA | NA | NA | NA | 0.00433 | Non-signaling receptor (endocytic/decoy/co-receptor); not counted as a communication link. |
| APOE-TREM2 | particle | 0.869 | 0.37 | 0.986 | 0.038 | 0.003 | 0.425 | 0.0484 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| BMP10-ALK1 | free | 0.677 | 0.524 | 0.799 | 0.119 | 0.063 | 0.227 | 0.109 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| GDF2-ALK1 | free | 0.461 | 0.414 | 0.502 | 0.293 | 0.248 | 0.354 | 0.241 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TGFB1-TGFBR2 | latent | 0.0171 | 0.0023 | 0.107 | 14.3 | 2.08 | 109 | 0.971 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| PDGFB-PDGFR | free | 0.0082 | 0.0002 | 0.22 | 30.4 | 0.886 | 1.02e+03 | 1.25 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF13B-BCMA | free | 0.0011 | 0 | 0.0782 | 233 | 2.95 | 1.94e+04 | 2.96 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF13B-TACI | free | 0.0611 | 0.0382 | 0.0949 | 3.84 | 2.39 | 6.29 | 3.51 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF13-TACI | free | 0.0136 | 0.0042 | 0.0445 | 18.1 | 5.37 | 59.8 | 4.39 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| GAS6-AXL | cofactor | 0.045 | 0.0085 | 0.199 | 5.31 | 1.01 | 29.3 | 4.87 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| GAS6-TYRO3 | cofactor | 0.0059 | 0.0026 | 0.0122 | 42.4 | 20.3 | 97.7 | 10.2 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF13-BCMA | free | 0.0522 | 0.0194 | 0.14 | 4.54 | 1.54 | 12.7 | 11 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| VEGFA-NRP2 | non_signaling | NA | NA | NA | NA | NA | NA | 13.6 | Non-signaling receptor (endocytic/decoy/co-receptor); not counted as a communication link. |
| CD40LG-CD40 | free | 0.0119 | 0.0033 | 0.0414 | 20.8 | 5.79 | 75.4 | 18.9 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| GAS6-MERTK | cofactor | 0.0231 | 0.0036 | 0.126 | 10.6 | 1.73 | 68.4 | 23.6 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| PGF-FLT1 | non_signaling | NA | NA | NA | NA | NA | NA | 42 | Non-signaling receptor (endocytic/decoy/co-receptor); not counted as a communication link. |
| TNFSF14-LTBR | free | 0.0009 | 0 | 0.0572 | 287 | 4.12 | 1.91e+04 | 209 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF13B-BAFFR | free | 0.001 | 0.0008 | 0.0012 | 249 | 214 | 299 | 212 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| FASLG-FAS | free | 0.0001 | 0 | 0.0002 | 3.61e+03 | 1.47e+03 | 8.87e+03 | 1.5e+03 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| IL1B-IL1R1 | free | 0.0003 | 0 | 0.0015 | 901 | 172 | 5.02e+03 | 4.58e+03 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| TNFSF10-DR4 | free | 0 | 0 | 0 | 9.11e+03 | 7.48e+03 | 1.14e+04 | 8.44e+03 | Active-fraction band is a mechanistic prior, not a measured free fraction. |
| IL1B-IL1R2 | non_signaling | NA | NA | NA | NA | NA | NA | 9.15e+03 | Non-signaling receptor (endocytic/decoy/co-receptor); not counted as a communication link. |

Occupancy, E20, and any tier in Table S10 are computed after active-fraction correction (f_act sampled jointly with the Kd range); they are not the baseline total-concentration tier in Table S1. The table lists 22 paths: 18 signaling paths plus 4 non-signaling endocytic/decoy/co-receptor paths (LCN2-SLC22A17, VEGFA-NRP2, PGF-FLT1, IL1B-IL1R2) excluded from signaling occupancy, whose theta and E20 are reported as NA.

## Table S11. Active-fraction band sensitivity (18 signaling paths)

Each mechanistic prior band was widened and narrowed; the physical tier was re-assigned from median E20 after 10,000 Monte Carlo draws per scenario. The base tier here is the active-fraction-corrected tier, not the baseline total-concentration tier in Table S1. No signaling path flipped tier under either perturbation. The Kd-range column spans the base-10 log ratio of Kd max to min; paths above two orders of magnitude are listed in Section 3.3.

| Path | Mechanism band | Kd range (orders) | Base tier | Widened band tier | Narrowed band tier | Tier flip |
|---|---|---|---|---|---|---|
| APOE-TREM2 | particle | 1.94 | Tier1 | Tier1 | Tier1 | False |
| BMP10-ALK1 | free | 0.53 | Tier1 | Tier1 | Tier1 | False |
| GDF2-ALK1 | free | 0.03 | Tier1 | Tier1 | Tier1 | False |
| TGFB1-TGFBR2 | latent | 1.44 | Tier2 | Tier2 | Tier2 | False |
| PDGFB-PDGFR | free | 3.22 | Tier2 | Tier2 | Tier2 | False |
| TNFSF13B-BCMA | free | 4.01 | Tier3 | Tier3 | Tier3 | False |
| TNFSF13B-TACI | free | 0.38 | Tier1 | Tier1 | Tier1 | False |
| TNFSF13-TACI | free | 1.07 | Tier2 | Tier2 | Tier2 | False |
| GAS6-AXL | cofactor | 1.35 | Tier1 | Tier1 | Tier1 | False |
| GAS6-TYRO3 | cofactor | 0.41 | Tier2 | Tier2 | Tier2 | False |
| TNFSF13-BCMA | free | 0.93 | Tier1 | Tier1 | Tier1 | False |
| CD40LG-CD40 | free | 1.15 | Tier2 | Tier2 | Tier2 | False |
| GAS6-MERTK | cofactor | 1.51 | Tier2 | Tier2 | Tier2 | False |
| TNFSF14-LTBR | free | 3.87 | Tier3 | Tier3 | Tier3 | False |
| TNFSF13B-BAFFR | free | 0.00 | Tier3 | Tier3 | Tier3 | False |
| FASLG-FAS | free | 0.78 | Tier3 | Tier3 | Tier3 | False |
| IL1B-IL1R1 | free | 1.52 | Tier3 | Tier3 | Tier3 | False |
| TNFSF10-DR4 | free | 0.07 | Tier3 | Tier3 | Tier3 | False |

## Table S12. External validation datasets and endpoint assignment

| Accession | Species | Tissue / cell type | Conditions | Assigned endpoint | In main analysis |
|---|---|---|---|---|---|
| GSE291435 | Mouse | Sciatic nerve (mononuclear + CD45+ immune) | WT vs TH, 2–3 month | Expression replication; injury response | Yes |
| GSE296776 | Human | DRG neuron culture | PBS / IL4+13 / dupilumab | Expression replication; response | Yes |
| GSE239592 | Human | Peripheral blood mononuclear cells | Control / PAH / PDE5i / PDE5i+macitentan | Disease elevation and treatment-reversal response | Yes |
| GSE139103 | Mouse | Complete L4 DRG | Control vs nerve-crush injury | Expression replication; injury response | Yes |
| GSE307973 | Human | hPSC-derived sensory neuron | Vehicle / TGF-β / IL-6 / IL4+13 | Expression replication; response | Yes |
| GSE221834 | Mouse | Nav1.8-lineage sensory neurons | CFA / SNI inflammation comparator | Inflammation comparison | No; not included in the main analysis |
| GSE242488 | Human | Sensory neuron | IL4 / IL13 / IL33 | Occupancy-response calibration reference | No; not included in the main analysis |

The five datasets marked Yes constitute the independent validation set in Section 3.4. GSE221834 and GSE242488 were retained as background references but were not used to score the 113 gated paths; their grouping did not match the main endpoint design. Human-to-mouse mapping used the HGNC–MGI official gene-symbol correspondence; unresolved identifiers were kept missing.

# Part 3. Supplementary Figures

![Figure S1. Baseline plasma occupancy across the 22 curated paths.](../figures/fig_round2_occupancy.png)

**Figure S1.** Baseline plasma occupancy across the 22 curated paths, with the 20% occupancy reference line.

![Figure S2. Enrichment factor E20 across the 22 curated paths.](../figures/fig_round2_affinity.png)

**Figure S2.** Enrichment factor E20 across the 22 curated paths on a log scale, with the Tier 1 and Tier 2 threshold lines.

![Figure S3. Threshold robustness by same-decision probability.](../figures/fig_threshold_sdp.png)

**Figure S3.** Same-decision probability (SDP) across the nine threshold combinations for the 28 paths with an E20 estimate. Twenty-three paths retain the same tier (SDP=1); five Tier2 paths are threshold-sensitive (SDP=0.667) and are treated as borderline.
