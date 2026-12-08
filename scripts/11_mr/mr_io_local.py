"""Local file readers for the DECIMAP 3.0 P2-1 two-sample MR / coloc pipeline.

Replaces the OpenGWAS API extraction when summary statistics are read from
local files. Produces a standardised schema:

    rsid, variant, beta, se, pvalue, ea, nea, eaf, gene_id, an, N,
    chrom, pos, pos_key

Sources covered:
  - UKB-PPP plasma pQTL tar (space-separated gz inside tar; no rsid)
  - EBI eQTL Catalogue GTEx v10 cc.tsv.gz (tab-separated)
  - UKB-SAIGE outcome VCF.gz (read-only helper; see load_saige_vcf)

Alignment note: UKB-PPP carries no rsid. When rsid is absent the harmoniser
falls back to a canonical position key ``chrom:pos:ref/alt``; direction is
reconciled by effect allele + EAF.
"""
import gzip
import os
import tarfile

import pandas as pd

EQTL_KEEP = ["chromosome", "position", "ref", "alt", "variant", "maf",
             "pvalue", "beta", "se", "an", "gene_id", "rsid"]

PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


def _pos_key(chrom, pos, ref, alt):
    ref, alt = str(ref).upper(), str(alt).upper()
    lo, hi = sorted((ref, alt))
    return f"{chrom}:{pos}:{lo}/{hi}"


def _num(s):
    return pd.to_numeric(s, errors="coerce")


def load_ukbppp_tar(path: str, gene_id: str | None = None) -> pd.DataFrame:
    """Read a UKB-PPP protein tar into the standard schema.

    Raw columns: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE
                  CHISQ LOG10P EXTRA
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    frames = []
    with tarfile.open(path, "r") as t:
        for m in t.getmembers():
            if not m.name.endswith(".gz"):
                continue
            with gzip.GzipFile(fileobj=t.extractfile(m)) as gz:
                frames.append(pd.read_csv(gz, sep=r"\s+", low_memory=False))
    df = pd.concat(frames, ignore_index=True)

    chrom = df["CHROM"].astype(str)
    pos = df["GENPOS"].astype(str)
    ea = df["ALLELE1"].str.upper()
    nea = df["ALLELE0"].str.upper()
    out = pd.DataFrame({
        "variant": df["ID"],
        "ea": ea,
        "nea": nea,
        "beta": _num(df["BETA"]),
        "se": _num(df["SE"]),
        "eaf": _num(df["A1FREQ"]),
        "N": _num(df["N"]),
        "chrom": chrom,
        "pos": pos,
    })
    out["pvalue"] = 10 ** (-_num(df["LOG10P"]))
    out["rsid"] = pd.NA
    out["an"] = pd.NA
    out["gene_id"] = gene_id
    out["pos_key"] = [_pos_key(c, p, n, e) for c, p, n, e in
                      zip(chrom, pos, nea, ea)]
    out = out.dropna(subset=["beta", "se"]).reset_index(drop=True)
    return out


def load_eqtl_cc(path: str, ensg_list: list[str] | None = None) -> pd.DataFrame:
    """Read an EBI eQTL Catalogue cc.tsv.gz, streaming and filtering by gene.

    The cc files decompress to several GB, so rows are filtered line by line
    instead of being read whole into memory.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    want = set(ensg_list) if ensg_list else None
    kept = []
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        gi = idx.get("gene_id")
        cols = [c for c in EQTL_KEEP if c in idx]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if want and parts[gi] not in want:
                continue
            kept.append([parts[idx[c]] for c in cols])
    df = pd.DataFrame(kept, columns=cols)
    if df.empty:
        return df.assign(**{c: pd.NA for c in
                            ["variant", "ea", "nea", "beta", "se", "eaf", "N",
                             "chrom", "pos", "pos_key"]})
    chrom = df["chromosome"].astype(str)
    pos = df["position"].astype(str)
    ea = df["alt"].str.upper()
    nea = df["ref"].str.upper()
    out = pd.DataFrame({
        "rsid": df.get("rsid", pd.NA),
        "variant": df["variant"],
        "ea": ea,
        "nea": nea,
        "beta": _num(df["beta"]),
        "se": _num(df["se"]),
        "pvalue": _num(df["pvalue"]),
        "eaf": _num(df["maf"]),
        "an": _num(df["an"]),
        "gene_id": df["gene_id"],
        "chrom": chrom,
        "pos": pos,
    })
    out["N"] = pd.NA
    out["pos_key"] = [_pos_key(c, p, n, e) for c, p, n, e in
                      zip(chrom, pos, nea, ea)]
    out = out.dropna(subset=["beta", "se"]).reset_index(drop=True)
    return out


def load_saige_vcf(path: str, limit: int | None = None) -> pd.DataFrame:
    """Read a UKB-SAIGE outcome VCF.gz into the standard schema.

    SAIGE wide-table columns:
      #CHROM POS ID REF ALT ac af num_cases num_controls beta sebeta
      Tstat pval pval_SAIGE_NoSPA Is_Converged varT varTstar
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    frames = []
    with gzip.open(path, "rt") as f:
        header = None
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                continue
            frames.append(line.rstrip("\n").split("\t"))
            if limit and len(frames) >= limit:
                break
    if not frames:
        return pd.DataFrame()
    df = pd.DataFrame(frames, columns=header)

    chrom = df["#CHROM"].astype(str)
    pos = df["POS"].astype(str)
    ea = df["ALT"].str.upper()
    nea = df["REF"].str.upper()
    out = pd.DataFrame({
        "rsid": df["ID"],
        "variant": df["ID"],
        "ea": ea,
        "nea": nea,
        "beta": _num(df["beta"]),
        "se": _num(df["sebeta"]),
        "pvalue": _num(df["pval"]),
        "eaf": _num(df["af"]),
        "an": _num(df["ac"]),
        "gene_id": pd.NA,
        "chrom": chrom,
        "pos": pos,
    })
    cases = _num(df["num_cases"])
    controls = _num(df["num_controls"])
    out["N"] = cases + controls
    out["pos_key"] = [_pos_key(c, p, n, e) for c, p, n, e in
                      zip(chrom, pos, nea, ea)]
    return out.dropna(subset=["beta", "se"]).reset_index(drop=True)
