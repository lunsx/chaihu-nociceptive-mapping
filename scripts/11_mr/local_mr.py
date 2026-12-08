"""Local-file MR instrument selection and harmonisation helpers.

Pairs with mr_io_local readers and reuses mr_methods.run_all / coloc.coloc_abf.
No genetic conclusion is written until an estimate is actually computed; these
functions only select and align instruments.
"""
import numpy as np
import pandas as pd

PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


def instrument_f(beta: pd.Series, se: pd.Series) -> pd.Series:
    """Per-variant Wald F = (beta/se)^2."""
    return (beta / se) ** 2


def select_cis(df: pd.DataFrame, chrom: str | None = None,
               start: int | None = None, end: int | None = None,
               window: int = 1_000_000) -> pd.DataFrame:
    """Keep variants within `window` bp of the gene body (same chromosome).

    Coordinate build must match the caller's dataset: UKB-PPP pQTL and GTEx v10
    eQTL are GRCh38; UKBB-SAIGE-HRC outcome VCFs are GRCh37/hg19. Mixing
    builds in a position filter produces no overlap. If coordinates are
    missing the window filter is skipped (only p-value / strength filters
    apply).
    """
    if chrom is None or start is None or end is None:
        return df
    same = df["chrom"].astype(str) == str(chrom)
    pos = pd.to_numeric(df["pos"], errors="coerce")
    dist = np.where(pos < start, start - pos,
                    np.where(pos > end, pos - end, 0))
    cis = same & (dist <= window)
    out = df[cis].copy()
    out["distance_to_gene"] = dist[cis]
    return out.reset_index(drop=True)


def select_instruments(df: pd.DataFrame, p_thresh: float = 5e-8,
                       f_min: float = 10.0) -> pd.DataFrame:
    """Genome-wide significant instruments with Wald F >= f_min."""
    d = df.dropna(subset=["beta", "se"]).copy()
    d["F"] = instrument_f(d["beta"], d["se"])
    d = d[(d["pvalue"] < p_thresh) & (d["F"] >= f_min)]
    return d.reset_index(drop=True)


def harmonize_local(exposure: pd.DataFrame, outcome: pd.DataFrame):
    """Align exposure/outcome instruments.

    Alignment key: rsid first; if absent on either side, fall back to
    canonical position key ``chrom:pos:ref/alt``. Alleles are oriented;
    palindromic variants are kept only when EAFs agree.

    Returns bx, by, sx, sy, kept_keys, dropped list.
    """
    out_by_rs = {r["rsid"]: r for _, r in outcome.iterrows()
                 if pd.notna(r.get("rsid"))}
    out_by_pos = {r["pos_key"]: r for _, r in outcome.iterrows()}

    bx, by, sx, sy, kept, dropped = [], [], [], [], [], []
    def _label(row):
        return row.get("rsid") if pd.notna(row.get("rsid")) else row.get("pos_key")

    for _, e in exposure.iterrows():
        o = None
        key = None
        if pd.notna(e.get("rsid")) and e["rsid"] in out_by_rs:
            o = out_by_rs[e["rsid"]]
            key = e["rsid"]
        elif e.get("pos_key") in out_by_pos:
            o = out_by_pos[e["pos_key"]]
            key = e["pos_key"]
        if o is None or pd.isna(o.get("beta")):
            dropped.append((_label(e), "missing in other set"))
            continue

        ea, nea = str(e["ea"]).upper(), str(e["nea"]).upper()
        oea, onea = str(o["ea"]).upper(), str(o["nea"]).upper()
        if ea == oea and nea == onea:
            flip = False
        elif ea == onea and nea == oea:
            flip = True
        else:
            dropped.append((key, "allele mismatch"))
            continue
        if frozenset((ea, nea)) in PALINDROMIC:
            eaf_e, eaf_o = e.get("eaf"), o.get("eaf")
            if pd.notna(eaf_e) and pd.notna(eaf_o):
                if abs(eaf_e - eaf_o) > 0.2 and abs(eaf_e - (1 - eaf_o)) > 0.2:
                    dropped.append((key, "ambiguous palindrome"))
                    continue
        beta_y = -o["beta"] if flip else o["beta"]
        bx.append(e["beta"]); by.append(beta_y)
        sx.append(e["se"]); sy.append(o["se"])
        kept.append(key)
    return (np.array(bx, float), np.array(by, float),
            np.array(sx, float), np.array(sy, float), kept, dropped)
