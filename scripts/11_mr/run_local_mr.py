"""End-to-end local-file driver for the DECIMAP 3.0 P2-1 two-sample MR / coloc.

Stages
  A. exposure plasma pQTL  -> receptor tissue eQTL  (colocalisation)
  B. exposure plasma pQTL  -> outcome UKB-SAIGE GWAS (two-sample MR)

Hard gates (do not write any genetic-support claim before these pass):
  * Instrument overlap between the two aligned sets must be >= 1.
  * Estimates (run_all / coloc_abf) are computed only after alignment; if the
    overlap is zero the pair is recorded as blocked, with no effect size or
    PP.H4 written back to the manuscript.

Paths default to local disk; override via environment variables:
  CHAIHU_PQTL_DIR, CHAIHU_EQTL_DIR, CHAIHU_GWAS_DIR, CHAIHU_MR_WORKDIR
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mr_io_local as io  # noqa: E402
from local_mr import select_instruments, harmonize_local  # noqa: E402
from mr_methods import run_all  # noqa: E402
from coloc import coloc_abf  # noqa: E402

PQTL_DIR = os.environ.get("CHAIHU_PQTL_DIR",
                          r"C:\dockwork\decimap\mr_inputs\pqtl\european")
EQTL_DIR = os.environ.get("CHAIHU_EQTL_DIR",
                           r"C:\dockwork\decimap\mr_inputs\eqtl")
GWAS_DIR = os.environ.get("CHAIHU_GWAS_DIR", r"D:\decimap_mr_data\gwas")
WORKDIR = os.environ.get("CHAIHU_MR_WORKDIR", r"C:\dockwork\decimap")

EQTL_FILE = {
    "liver": "QTD000266.cc.tsv.gz",
    "tibial_nerve": "QTD000286.cc.tsv.gz",
    "spinal_cord": "QTD000201.cc.tsv.gz",
    "cortex": "QTD000171.cc.tsv.gz",
}
# outcome phecode -> local vcf.gz basename stem
OUTCOME_FILE = {
    "571": "PheCode_571_SAIGE_MACge20.txt.vcf.gz",
    "571.5": "PheCode_571.5_SAIGE_MACge20.txt.vcf.gz",
    "338.2": "PheCode_338.2_SAIGE_MACge20.txt.vcf.gz",
    "760": "PheCode_760_SAIGE_MACge20.txt.vcf.gz",
    "773": "PheCode_773_SAIGE_MACge20.txt.vcf.gz",
    "766": "PheCode_766_SAIGE_MACge20.txt.vcf.gz",
}


def pqtl_tar(ligand_symbol):
    hits = glob.glob(os.path.join(PQTL_DIR, f"{ligand_symbol}_*.tar"))
    return hits[0] if hits else None


def run_pair(ligand, receptor_ensg, tissue):
    """Run stage A (pQTL->eQTL coloc) and stage B (pQTL->GWAS MR) for one pair."""
    report = {"ligand": ligand, "receptor_ensg": receptor_ensg, "tissue": tissue}

    tar = pqtl_tar(ligand)
    if not tar:
        report["blocker"] = "pQTL tar missing"
        return report
    exp = io.load_ukbppp_tar(tar)
    exp_iv = select_instruments(exp)
    report["exposure_total"] = len(exp)
    report["exposure_iv"] = len(exp_iv)

    # ---- Stage A: receptor eQTL colocalisation ----
    eq_path = os.path.join(EQTL_DIR, tissue, EQTL_FILE[tissue])
    eq = io.load_eqtl_cc(eq_path, [receptor_ensg])
    eq_iv = select_instruments(eq)
    report["receptor_total"] = len(eq)
    report["receptor_iv"] = len(eq_iv)

    bx, by, sx, sy, kept, dropped = harmonize_local(exp_iv, eq_iv)
    report["stageA_overlap"] = len(kept)
    report["stageA_dropped_n"] = len(dropped)
    if len(kept) >= 1:
        report["stageA_coloc"] = coloc_abf(bx, sx ** 2, by, sy ** 2)
    else:
        report["stageA_coloc"] = None
        report["stageA_blocker"] = "no aligned instrument overlap"

    # ---- Stage B: outcome GWAS MR ----
    report["stageB"] = {}
    for code, fname in OUTCOME_FILE.items():
        op = os.path.join(GWAS_DIR, fname)
        entry = {}
        if not os.path.exists(op):
            entry["blocker"] = "outcome file missing"
            report["stageB"][code] = entry
            continue
        out = io.load_saige_vcf(op)
        bx2, by2, sx2, sy2, kept2, drop2 = harmonize_local(exp_iv, out)
        entry["overlap"] = len(kept2)
        if len(kept2) >= 1:
            entry["estimates"] = {
                k: [round(float(v[0]), 6), None if v[1] is None else round(float(v[1]), 6),
                    None if v[2] is None else round(float(v[2]), 6)]
                for k, v in run_all(bx2, by2, sx2, sy2).items()}
        else:
            entry["blocker"] = "no aligned instrument overlap"
        report["stageB"][code] = entry
    return report


def main():
    mapping = os.path.join(WORKDIR, "mr_candidate_mapping.csv")
    pairs = []
    if os.path.exists(mapping):
        import csv
        with open(mapping, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                for rec, ensg in zip(row["receptor_symbol"].split(";"),
                                     row["receptor_ensembl_list"].split(";")):
                    pairs.append((row["ligand_symbol"], ensg.strip(), rec.strip()))

    # tissues with local cc files; receptor hit scan already restricted to these
    tissues = ["tibial_nerve", "liver"]
    results = []
    for ligand, ensg, rec in pairs:
        for tissue in tissues:
            print(f"\n=== {ligand} -> {rec} ({ensg}) @ {tissue} ===")
            try:
                results.append(run_pair(ligand, ensg, tissue))
            except Exception as e:  # keep the batch going; record failure
                results.append({"ligand": ligand, "receptor_ensg": ensg,
                                "tissue": tissue, "blocker": f"exception: {e}"})

    out = os.path.join(WORKDIR, "local_mr_results.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    print("\nsaved", out)


if __name__ == "__main__":
    main()
