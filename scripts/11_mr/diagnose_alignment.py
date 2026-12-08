"""Diagnostic: genome build provenance and cross-source variant overlap.

Readiness / provenance checks only. No MR effect size, coloc posterior or
genetic-support annotation is produced.

Build assignments (local evidence + source naming; see round-19 report):
  * UKB-PPP plasma pQTL tar ............ GRCh38  (cis-band significant-SNP test)
  * GTEx v10 eQTL Catalogue cc ........ GRCh38
  * UKBB-SAIGE-HRC outcome VCF ......... GRCh37/hg19

Alignment keys
  * rsid is build-stable; receptor eQTL and outcome VCF both carry rsid.
  * Position+allele key only aligns across sources on the same build; a
    GRCh38 source cannot be position-matched to a GRCh37 source without
    liftOver. The exposure pQTL carries no rsid (rsid map lives behind a
    controlled Synapse download).
"""
import glob
import gzip
import json
import os
import sys
import tarfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BUILD = {
    "pqtl_ukbppp": "GRCh38",
    "eqtl_gtex_v10": "GRCh38",
    "gwas_saige_hrc": "GRCh37/hg19",
}

PQTL_DIR = os.environ.get(
    "CHAIHU_PQTL_DIR", r"C:\dockwork\decimap\mr_inputs\pqtl\european")
EQTL_DIR = os.environ.get(
    "CHAIHU_EQTL_DIR", r"C:\dockwork\decimap\mr_inputs\eqtl")
GWAS_DIR = os.environ.get(
    "CHAIHU_GWAS_DIR", r"D:\decimap_mr_data\gwas")
WORKDIR = os.environ.get(
    "CHAIHU_MR_WORKDIR", r"C:\dockwork\decimap")

EQTL_FILE = {
    "liver": "QTD000266.cc.tsv.gz",
    "tibial_nerve": "QTD000286.cc.tsv.gz",
    "spinal_cord": "QTD000201.cc.tsv.gz",
    "cortex": "QTD000171.cc.tsv.gz",
}


def receptor_rsids(eqtl_path, ensg):
    """Return {rsid: (chrom, pos, ref, alt)} for one receptor gene."""
    want = {ensg}
    out = {}
    with gzip.open(eqtl_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        gi = idx["gene_id"]
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[gi] not in want:
                continue
            out[p[idx["rsid"]]] = (p[idx["chromosome"]], p[idx["position"]],
                                   p[idx["ref"]], p[idx["alt"]])
    return out


def outcome_rsid_hits(vcf_path, rsids):
    """Stream an outcome VCF; return hits keyed by rsid."""
    rsids = set(rsids)
    hits = {}
    n = 0
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            n += 1
            p = line.rstrip("\n").split("\t")
            if p[2] in rsids:
                hits[p[2]] = (p[0], p[1], p[3], p[4])
    return hits, n


def exposure_window(tar, chrom, lo, hi):
    """Count exposure variants and p<5e-8 hits inside a genomic window."""
    with tarfile.open(tar, "r") as t:
        frames = []
        for m in t.getmembers():
            if m.name.endswith(".gz"):
                with gzip.GzipFile(fileobj=t.extractfile(m)) as gz:
                    frames.append(pd.read_csv(gz, sep=r"\s+", low_memory=False))
    df = pd.concat(frames, ignore_index=True)
    df["p"] = 10 ** (-pd.to_numeric(df["LOG10P"], errors="coerce"))
    win = df[(df.CHROM.astype(str) == str(chrom))
             & (df.GENPOS >= lo) & (df.GENPOS <= hi)]
    return {"rows_in_window": int(len(win)),
            "sig_in_window": int((win.p < 5e-8).sum())}


def main():
    report = {"build": BUILD}

    # receptor eQTL <-> outcome VCF rsid channel (example: GPR37 @ tibial
    # nerve against neuralgia outcome 766)
    eq = receptor_rsids(
        os.path.join(EQTL_DIR, "tibial_nerve", EQTL_FILE["tibial_nerve"]),
        "ENSG00000170775")
    vcf = os.path.join(GWAS_DIR, "PheCode_766_SAIGE_MACge20.txt.vcf.gz")
    hits, scanned = outcome_rsid_hits(vcf, eq)
    report["receptor_to_outcome_rsid"] = {
        "receptor_variants": len(eq),
        "outcome_rows_scanned": scanned,
        "rsid_overlap": len(hits),
        "overlap_fraction": round(len(hits) / len(eq), 4) if eq else None,
    }

    # exposure pQTL variants falling in the receptor cis window (PSAP ->
    # GPR37); confirms zero-overlap is cis-window sparsity, not a key bug.
    tar = glob.glob(os.path.join(PQTL_DIR, "PSAP_*.tar"))
    if tar:
        report["exposure_in_receptor_window"] = exposure_window(
            tar[0], 7, 123_700_000, 125_800_000)

    out = os.path.join(WORKDIR, "diagnose_alignment.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
    print(json.dumps(report, ensure_ascii=False, indent=1))
    print("\nsaved", out)


if __name__ == "__main__":
    main()
