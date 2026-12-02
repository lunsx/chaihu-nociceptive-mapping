# -*- coding: utf-8 -*-
import os
import sys
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT

D = str(PATHS["work"] / "wp26_pair_affinity") + "/"
OUT = str(PATHS["work"] / "wp26_pair_affinity" / "Supplementary_Materials.md")

r2 = pd.read_csv(D + "pair_affinity_round2.csv")
s9 = pd.read_csv(D + "pair_affinity_summary.csv")
upd = pd.read_csv(D + "falsifier_results_updated.csv")
base = str(REPO_ROOT / "data" / "processed_small" / "decimap3_full") + "/"
ts = pd.read_csv(base + "threshold_sensitivity.csv")

en = {
 "内吞清除受体(非信号)": "Endocytic clearance receptor (non-signaling)",
 "髓系免疫受体": "Myeloid immune receptor",
 "BMP信号受体复合物": "BMP signaling receptor complex",
 "TGF信号受体(激酶)": "TGF signaling receptor (kinase)",
 "RTK信号受体": "RTK signaling receptor",
 "B细胞免疫受体": "B-cell immune receptor",
 "TAM信号受体(PtdSer协同)": "TAM signaling receptor (PtdSer co-assembly)",
 "共受体(非独立信号)": "Co-receptor (non-standalone)",
 "免疫共刺激受体": "Immune co-stimulatory receptor",
 "VEGFR1 RTK(常作decoy)": "VEGFR1 RTK (often decoy)",
 "诱饵受体(decoy)": "Decoy receptor",
 "死亡受体(凋亡)": "Death receptor (apoptosis)",
 "IL1信号受体": "IL1 signaling receptor",
}

rec_en = {
 "不计入信号通讯(内吞受体)；92pM小鼠数据有争议": "Excluded from signaling (endocytic receptor); 92 pM from disputed mouse data",
 "物理Tier1，髓系免疫受体，次级候选需实验确认": "Physical Tier1, myeloid immune receptor; secondary candidate, needs validation",
 "物理Tier1但供给不稳健，不升级为最终候选": "Physical Tier1 but supply not robust; not promoted",
 "物理Tier1，BMP信号受体复合物，次级候选需实验确认": "Physical Tier1, BMP receptor complex; secondary candidate, needs validation",
 "物理Tier1，TGF信号受体(激酶)，次级候选需实验确认": "Physical Tier1, TGF receptor kinase; secondary candidate, needs validation",
 "物理Tier1，RTK信号受体，次级候选需实验确认": "Physical Tier1, RTK; secondary candidate, needs validation",
 "物理Tier1，B细胞免疫受体，次级候选需实验确认": "Physical Tier1, B-cell receptor; secondary candidate, needs validation",
 "物理Tier1，TAM信号受体(PtdSer协同)，次级候选需实验确认": "Physical Tier1, TAM receptor (PtdSer); secondary candidate, needs validation",
 "物理Tier2，TAM信号受体(PtdSer协同)": "Physical Tier2, TAM receptor (PtdSer)",
 "物理Tier2，B细胞免疫受体": "Physical Tier2, B-cell receptor",
 "物理Tier2，共受体(非独立信号)": "Physical Tier2, co-receptor (non-standalone)",
 "物理Tier2，免疫共刺激受体": "Physical Tier2, immune co-stimulatory receptor",
 "物理Tier2但供给不稳健，不升级为最终候选": "Physical Tier2 but supply not robust; not promoted",
 "循环占据极低，维持局部": "Negligible plasma occupancy; remains local",
}

tier_en = {
 "Tier3_供给不稳健": "Tier3, supply not robust",
 "剔除_受体DRG不可测": "Excluded, receptor undetectable in DRG",
 "Tier3_数据不足(已穷尽主流库)": "Tier3, insufficient data (mainstream resources exhausted)",
 "Tier3_局部旁分泌+供给稳健": "Tier3, local paracrine, robust supply",
 "剔除_误关联": "Excluded, non-cognate pair",
 "Tier2_需局部富集+供给稳健": "Tier2, local enrichment, robust supply",
 "Tier3_局部旁分泌(有配对Kd)": "Tier3, local paracrine (pair Kd available)",
 "Tier3_数据不足(有配对Kd无血浆)": "Tier3, insufficient data (Kd but no plasma)",
 "Tier1_循环可达+供给稳健": "Tier1, circulation accessible, robust supply",
 "Tier1_循环可达(暂定)": "Tier1, circulation accessible (provisional)",
 "Provisional_功能结合线索(无平衡结合Kd)": "Provisional functional-binding lead (no equilibrium binding Kd)",
 "Tier2_需局部富集": "Tier2, local enrichment",
}

# Physics-tier labels carried in the round2 pair-affinity table (baseline,
# total-plasma caliber). Kept as an explicit map so a new tier label fails
# loud below instead of silently falling back to a bare Chinese key.
tier_phys_en = {
 "Tier1": "Tier1",
 "Tier2": "Tier2",
 "Tier3局部": "Tier3 (local)",
}

unmapped = set()

def map_label(table, mapping, value):
    out = mapping.get(value, value)
    if value not in mapping:
        unmapped.add(f"{table}: {value!r}")
    return out

def md_table(df, cols, headers, fmts=None):
    fmts = fmts or {}
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join(["---"] * len(headers)) + "|"]
    for _, x in df.iterrows():
        cells = []
        for c in cols:
            v = x[c]
            if c in fmts:
                v = fmts[c](v)
            cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)

def sci(v):
    try:
        return f"{float(v):.3e}"
    except Exception:
        return str(v)

# ---- Table S1 round2 ----
r2s = r2.sort_values("E20")
t1 = md_table(
    r2s,
    ["path_id", "ligand_receptor", "Kd_median_nM", "Kd_min", "Kd_max",
     "theta", "E20", "physics_tier", "receptor_class", "final_recommendation"],
    ["Path", "Ligand-Receptor", "Kd median (nM)", "Kd min (nM)", "Kd max (nM)",
     "theta0", "E20", "Baseline physical tier (total plasma)", "Receptor class", "Recommendation"],
    fmts={"receptor_class": lambda v: map_label("receptor_class", en, v),
          "final_recommendation": lambda v: map_label("final_recommendation", rec_en, v),
          "physics_tier": lambda v: map_label("physics_tier", tier_phys_en, v),
          "theta": lambda v: f"{v:.4f}", "E20": lambda v: f"{v:.3g}",
          "Kd_median_nM": lambda v: f"{v:g}", "Kd_min": lambda v: f"{v:g}",
          "Kd_max": lambda v: f"{v:g}"})

# ---- Table S2 nine ----
t2 = md_table(
    s9,
    ["path_id", "ligand_symbol", "receptor_partner", "pair_Kd_median_nM",
     "pair_Kd_min_nM", "pair_Kd_max_nM", "assay_types", "sources",
     "receptor_subunit_symbols"],
    ["Path", "Ligand", "Receptor", "Kd median (nM)", "Kd min (nM)",
     "Kd max (nM)", "Assay", "Source", "Binding subunit(s)"],
    fmts={"pair_Kd_median_nM": lambda v: f"{v:g}",
          "pair_Kd_min_nM": lambda v: f"{v:g}", "pair_Kd_max_nM": lambda v: f"{v:g}"})

# ---- Table S3 tier counts ----
vc = upd["updated_evidence_tier"].value_counts().reset_index()
vc.columns = ["updated_evidence_tier", "n"]
t3 = md_table(vc, ["updated_evidence_tier", "n"], ["Updated evidence tier", "Count"],
              fmts={"updated_evidence_tier": lambda v: map_label("updated_evidence_tier", tier_en, v)})

# ---- Table S4 threshold ----
t4 = md_table(
    ts,
    ["pct_threshold", "receptor_replication_rate", "ligand_local_source_rate",
     "complete_local_unit_rate"],
    ["Detection threshold", "Receptor replication", "Ligand local source",
     "Complete local unit"],
    fmts={"pct_threshold": lambda v: f"{v:g}",
          "receptor_replication_rate": lambda v: f"{v:.3f}",
          "ligand_local_source_rate": lambda v: f"{v:.3f}",
          "complete_local_unit_rate": lambda v: f"{v:.3f}"})

# ---- Table S5 46 unassigned ----
ex = upd[upd["updated_evidence_tier"] == "Tier3_数据不足(已穷尽主流库)"]
remain = ex[~ex.path_id.isin(set(r2.path_id))].copy()
t5 = md_table(
    remain,
    ["path_id", "ligand_symbol", "receptor_partner", "c_plasma_M"],
    ["Path", "Ligand", "Receptor", "Plasma concentration (M)"],
    fmts={"c_plasma_M": sci})

doc = f"""# Supplementary Materials

## DECIMAP: a falsifiable, physics-constrained computational framework for screening cross-organ cell-cell communication

This document provides the implementation details, derivations, database versions, and full machine-readable tables that support the main manuscript. Every quantitative value in the tables below is generated directly from the versioned analysis scripts and the curated source files; no value is imputed where a measured affinity is absent.

# Part 1. Supplementary Methods

## S1. Database versions and scope

Pair-specific binding affinities were drawn from resources whose access status and version were recorded at the time of analysis. The IUPHAR/BPS Guide to Pharmacology download page was release 2026.2 (data file version 2026.3.1, published 2026-10-12); its FAQ states that complex receptors are mapped at the minimal 1:1 level to the directly binding subunit. The integrated PPB-Affinity resource was obtained from its public GitHub repository (main @ commit f1a1698ba8, 2024-08-22) and contains 12,062 entries with a reported KD. Protein-protein thermodynamics resources reviewed for coverage included SKEMPI v2.0, PROXiMATE, Affinity Benchmark, AB-Bind, SAbDab, ATLAS, PPB-Affinity, and the membrane-specific MPAD; most require a PDB structure and are dominated by soluble, antibody, or TCR interactions. The membrane-specific MPAD contains 5,376 membrane PPIs but its full dataset requires a request form and was not obtained. ChEMBL is a small-molecule medicinal-chemistry resource and does not catalogue direct endogenous protein-to-receptor binding, so it was not used for endogenous pair affinities.

## S2. Pair-specific curation rules and exclusions

A pair-specific affinity was used only when it described direct, endogenous protein binding to the cognate receptor with an explicit source and assay. Following the IUPHAR convention, complex receptors were mapped at the minimal 1:1 level to the subunit that directly binds the ligand. Measurements against therapeutic antibodies or viral binding proteins were excluded because they do not represent the endogenous signaling receptor; within PPB-Affinity such entries were flagged in a separate audit table and removed. Receptor-level median affinities were not substituted for an unavailable pair-specific value. When several measurements existed, the median was retained together with the reported minimum and maximum so that method-driven spread is visible rather than hidden.

## S3. Targeted literature curation

For paths not covered by batch-queryable resources, the primary literature was read for each well-studied pair. Only direct equilibrium binding measurements (for example SPR, BLI, ITC, or saturation cell binding) with an explicit source were retained. Functional potency values such as calcium-flux, migration, or proliferation EC50 were not substituted for a binding KD when no equilibrium affinity was available. The assay type, measured range, and dependence on lipidation, oligomerization, or co-factors were recorded per pair. Two paths were deliberately left without a value: ANXA1-FPR3 because no FPR3-specific affinity exists and an FPR2 value cannot be substituted, and CCL28-CCR10 because only functional EC50 and no absolute KD are available.

## S4. Occupancy and enrichment-factor derivation

Under a single-site Langmuir model with free ligand concentration c and dissociation constant Kd, baseline receptor occupancy is

\\[\\theta_0 = \\frac{{c}}{{c+K_d}}.\\]

The enrichment factor required to reach 20% occupancy is defined by inverting the same equation at \\(\\theta=0.20\\):

\\[E_{{20}} = 0.25\\,\\frac{{K_d}}{{c}}.\\]

The thresholds are \\(E_{{20}}\\leq 10\\) for Tier 1 (circulation accessible) and \\(E_{{20}}\\leq 100\\) for Tier 2 (local enrichment); paths above 100 remain Tier 3. Because c is taken from total plasma concentration, the computed occupancy is an upper-bound estimate for ligands that circulate in a latent, particle-bound, or co-factor-dependent form.

## S5. Receptor functional classification

Each receptor was annotated by functional class so that high occupancy at a non-signaling receptor is not misread as communication. The classes are signaling receptor, endocytic clearance receptor, decoy receptor, and co-receptor. The LCN2-SLC22A17 pair, despite a very high computed occupancy, is excluded from signaling links because SLC22A17 is an endocytic clearance receptor and its sub-nanomolar value derives from a mouse system with disputed human relevance. Decoy receptors such as IL1R2 bind ligand without initiating signaling.

# Part 2. Supplementary Tables

## Table S1. Targeted-literature pair affinities (22 paths)

{t1}

The "Baseline physical tier" column in Table S1 is computed from total plasma concentration without active-fraction (f_act) correction; the active-fraction-corrected occupancy and E20 are reported in Table S10, and the corrected band-sensitivity tier in Table S11. The two tier calibers are not directly comparable. A Table S1 baseline tier must not be used to promote a path to a principal candidate; promotion relies on the corrected estimates in Tables S10/S11 together with supply robustness.

## Table S2. First-round pair-specific affinities (9 paths)

{t2}

## Table S3. Updated evidence-tier distribution across all 856 paths

{t3}

## Table S4. Threshold sensitivity of external replication

{t4}

## Table S5. The 46 paths that remain unassigned after targeted curation

{t5}

# Part 3. Supplementary Figures

![Figure S1. Baseline plasma occupancy across the 22 curated paths.](../figures/fig_round2_occupancy.png)

**Figure S1.** Baseline plasma occupancy across the 22 curated paths, with the 20% occupancy reference line.

![Figure S2. Enrichment factor E20 across the 22 curated paths.](../figures/fig_round2_affinity.png)

**Figure S2.** Enrichment factor E20 across the 22 curated paths on a log scale, with the Tier 1 and Tier 2 threshold lines.
"""

with open(OUT, "w", encoding="utf-8") as f:
    f.write(doc)
print("written:", OUT)
print("unassigned count in Table S5:", len(remain))
if unmapped:
    print("WARNING: unmapped labels in supplementary tables:")
    for u in sorted(unmapped):
        print("  -", u)
    sys.exit(1)
print("all labels mapped; no unmapped labels in supplementary tables.")
