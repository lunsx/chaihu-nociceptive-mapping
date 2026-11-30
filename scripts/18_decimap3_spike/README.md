# DECIMAP 3.0 — Gate 2 minimal spike

Physically constrained, falsifiable cross-organ communication spike
(liver → DRG). Only small derived tables are committed; the gigabyte-scale
h5ad inputs and the CellPhoneDB clone are not. See
`docs/DECIMAP3_关卡2最小spike决策报告.md` for the full go/no-go argument.

## Run order

1. `build_lr_pairs.py` — parse CellPhoneDB interactions into a directional
   LR reference (`lr_reference.csv`).
2. `liver_ligand_de.py` — per-cell-type disease logFC of secretable ligands
   in the PSC liver atlas.
3. `check_key_receptors.py` — audit key receptors in the human DRG clusters.
4. `drg_receptor_integrate.py` + `ligand_summary.py` — join liver ligands
   with DRG receptors and rank candidate paths.
5. `ot_coupling.py` — unpaired Sinkhorn OT (with an exact LP check).
6. `physical_occupancy.py` then `physical_occupancy_v2.py` — reaction-
   diffusion, Langmuir occupancy, Fisher-information identifiability.
7. `geo_search.py`, `analyze_gs71021.R` — external perturbation evidence
   (GSE71021). `install_bioc.R` provisions the R/Bioconductor packages.
8. `chembl_probe.py`, `fetch_ednra_activity.py`, `parse_bindingdb.py` —
   external affinity anchors (ChEMBL CHEMBL252 / BindingDB P25101).
9. `discrimination_eval.py` — final separation and go/no-go metrics.

## Key outputs (in data/processed_small/decimap3_spike/)

- `spike_gonogo_metrics.csv` — headline pass/fail table.
- `candidate_ligand_summary.csv`, `candidate_paths.csv` — path ranking.
- `ot_coupling_PSC_sinkhorn.csv` — probability coupling.
- `enrichment_occupancy_curve.csv` — occupancy vs local enrichment.
- `bindingdb_ednra.csv` — 1889 EDNRA affinity records.
- `GSE71021_ET1_vs_control_DE.csv` — external perturbation DE.
