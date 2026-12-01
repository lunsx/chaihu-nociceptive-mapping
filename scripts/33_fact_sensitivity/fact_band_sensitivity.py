"""
WP38 (Round 2). Active-fraction band sensitivity + wide-Kd-range audit.

Reviewer findings R2-C3c / R2-M5:
  - The f_act prior bands are hard-coded mechanistic priors; this script checks
    whether tier/occupancy conclusions survive widening or narrowing each band.
  - Paths with a Kd range spanning >2 orders of magnitude are flagged so the
    dominance of the low endpoint is visible.

For every signaling path in pair_affinity_round2.csv (non-signaling receptors
excluded), three MC runs (10000 draws each) sample f_act and Kd:
  baseline  : nominal band
  widen     : lower bound x0.5, upper bound +0.2 (capped at 1)
  narrow    : lower bound x1.5, upper bound x0.8
Tier is assigned from median E20: <=10 Tier1, <=100 Tier2, else Tier3.
"""

import os
import glob
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(REPO, "data", "processed_small", "decimap3_full")
SRC = glob.glob(os.path.join(BASE, "wp26_pair_affinity",
                             "pair_affinity_round2.csv"))[0]
OUT_DIR = os.path.join(BASE, "wp33_fact_sensitivity")
os.makedirs(OUT_DIR, exist_ok=True)

N_SIM = 10000
SEED = 42

BANDS = {
    "latent": (0.05, 0.30),
    "particle": (0.10, 0.50),
    "cofactor": (0.20, 0.60),
    "free": (0.70, 1.00),
}


def classify(lig, cls, caveat):
    cls = str(cls)
    caveat = str(caveat)
    txt = (cls + " " + caveat).lower()
    if any(k in cls for k in ["内吞", "decoy", "诱饵", "共受体"]):
        return "non_signaling"
    if lig == "TGFB1" or "潜伏" in caveat:
        return "latent"
    if lig == "APOE" or "脂蛋白" in caveat:
        return "particle"
    if "ptdser" in txt or "三方" in caveat or lig == "GAS6":
        return "cofactor"
    return "free"


def perturb(band, mode):
    lo, hi = BANDS[band]
    if mode == "baseline":
        return lo, hi
    if mode == "widen":
        return lo * 0.5, min(1.0, hi + 0.2)
    if mode == "narrow":
        lo2, hi2 = lo * 1.5, hi * 0.8
        if lo2 >= hi2:  # keep a valid interval around the midpoint
            mid = (lo + hi) / 2
            lo2, hi2 = mid - 0.05, mid + 0.05
        return lo2, hi2
    raise ValueError(mode)


def loguniform(lo, hi, n, rng):
    if pd.isna(lo) or pd.isna(hi) or hi <= 0:
        return None
    return np.exp(rng.uniform(np.log(lo), np.log(hi), n))


def tier_from_e20(e20_med):
    if pd.isna(e20_med):
        return "NA"
    if e20_med <= 10:
        return "Tier1"
    if e20_med <= 100:
        return "Tier2"
    return "Tier3"


def run_one(c, kd_med, kd_lo, kd_hi, flow, fhigh, rng):
    f = rng.uniform(flow, fhigh, N_SIM)
    kd = loguniform(kd_lo, kd_hi, N_SIM, rng)
    if kd is None:
        kd = np.full(N_SIM, kd_med)
    fac = f * c
    theta = fac / (fac + kd)
    e20 = 0.25 * kd / fac
    return float(np.median(theta)), float(np.median(e20))


def main():
    rng = np.random.default_rng(SEED)
    df = pd.read_csv(SRC)
    rows = []

    for _, r in df.iterrows():
        lig, rec = str(r["ligand_receptor"]).split("-", 1)
        band = classify(lig, r["receptor_class"], r["caveat"])
        c = r["c_plasma_M"]
        kd_med = r["Kd_median_nM"] * 1e-9
        kd_lo = r["Kd_min"] * 1e-9 if not pd.isna(r["Kd_min"]) else None
        kd_hi = r["Kd_max"] * 1e-9 if not pd.isna(r["Kd_max"]) else None

        if band == "non_signaling":
            rows.append({"ligand_receptor": r["ligand_receptor"],
                          "band": band, "kd_range_order": np.nan,
                          "base_tier": "non_signaling", "widen_tier": "non_signaling",
                          "narrow_tier": "non_signaling", "tier_flips": False,
                          "base_theta_med": np.nan, "widen_theta_med": np.nan,
                          "narrow_theta_med": np.nan})
            continue

        kd_order = (np.log10(r["Kd_max"] / r["Kd_min"])
                    if not pd.isna(r["Kd_min"]) and r["Kd_min"] > 0 else np.nan)

        res = {}
        for mode in ("baseline", "widen", "narrow"):
            flow, fhigh = perturb(band, mode)
            theta_m, e20_m = run_one(c, kd_med, kd_lo, kd_hi, flow, fhigh, rng)
            res[mode] = (theta_m, e20_m, tier_from_e20(e20_m))

        tiers = [res["baseline"][2], res["widen"][2], res["narrow"][2]]
        flips = len(set(tiers)) > 1
        rows.append({
            "ligand_receptor": r["ligand_receptor"],
            "band": band,
            "kd_range_order": round(kd_order, 2) if not pd.isna(kd_order) else np.nan,
            "wide_kd_range": bool(not pd.isna(kd_order) and kd_order > 2),
            "base_tier": tiers[0], "widen_tier": tiers[1], "narrow_tier": tiers[2],
            "tier_flips": flips,
            "base_theta_med": round(res["baseline"][0], 4),
            "widen_theta_med": round(res["widen"][0], 4),
            "narrow_theta_med": round(res["narrow"][0], 4),
            "base_E20_med": round(res["baseline"][1], 3),
        })

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT_DIR, "fact_band_sensitivity.csv"),
               index=False, encoding="utf-8-sig")

    sig = out[out.band != "non_signaling"]
    print("Signaling paths:", len(sig))
    print("Tier flips under band perturbation:", int(sig.tier_flips.sum()))
    print("Wide Kd range (>2 orders):",
          sig.loc[sig.wide_kd_range, "ligand_receptor"].tolist())
    print("\nSensitivity table:")
    print(sig[["ligand_receptor", "band", "kd_range_order", "base_tier",
               "widen_tier", "narrow_tier", "tier_flips"]].to_string(index=False))


if __name__ == "__main__":
    main()
