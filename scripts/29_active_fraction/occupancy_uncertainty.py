"""
WP28 active-fraction occupancy reconstruction with uncertainty propagation.

The baseline occupancy uses total plasma concentration and a single Kd. Here
we introduce an active-fraction prior f_act that reflects the ligand's
circulating state (latent, particle-bound, co-factor dependent, free, or
non-signaling). Monte Carlo samples f_act and the Kd range; plasma total
concentration is held fixed because no measured free-fraction uncertainty is
available in the public resources. Outputs report median and 95% interval
occupancy and E20 instead of point estimates.

NOTE: f_act bands are conservative mechanistic priors, not measured free
fractions. They must not be read as experimental active concentrations.
"""

import os
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(
    REPO, "data", "processed_small", "decimap3_full",
    "wp26_pair_affinity", "pair_affinity_round2.csv",
)
OUT_DIR = os.path.join(
    REPO, "data", "processed_small", "decimap3_full", "wp29_active_fraction",
)
os.makedirs(OUT_DIR, exist_ok=True)

N_SIM = 10000
SEED = 42

# Mechanism -> active-fraction prior band (low, high). Non-signaling classes
# are excluded from signaling occupancy.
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


def loguniform(lo, hi, n, rng):
    if pd.isna(lo) or pd.isna(hi) or hi <= 0:
        return None
    return np.exp(rng.uniform(np.log(lo), np.log(hi), n))


def main():
    rng = np.random.default_rng(SEED)
    df = pd.read_csv(SRC)
    rows = []

    for _, r in df.iterrows():
        lig, rec = str(r["ligand_receptor"]).split("-", 1)
        band = classify(lig, r["receptor_class"], r["caveat"])
        c = r["c_plasma_M"]
        kd_med = r["Kd_median_nM"] * 1e-9
        kd_lo = (r["Kd_min"] * 1e-9) if not pd.isna(r["Kd_min"]) else None
        kd_hi = (r["Kd_max"] * 1e-9) if not pd.isna(r["Kd_max"]) else None

        if band == "non_signaling":
            rows.append({
                "ligand_receptor": r["ligand_receptor"],
                "ligand": lig, "receptor": rec,
                "active_band": band,
                "f_low": np.nan, "f_high": np.nan,
                "theta_median": np.nan, "theta_lo95": np.nan,
                "theta_hi95": np.nan, "E20_median": np.nan,
                "E20_lo95": np.nan, "E20_hi95": np.nan,
                "original_theta": r["theta"], "original_E20": r["E20"],
                "note": "Non-signaling receptor (endocytic/decoy/co-receptor); "
                        "not counted as a communication link.",
            })
            continue

        flow, fhigh = BANDS[band]
        f = rng.uniform(flow, fhigh, N_SIM)
        kd_samples = loguniform(kd_lo, kd_hi, N_SIM, rng)
        if kd_samples is None:
            kd_samples = np.full(N_SIM, kd_med)

        fac = f * c
        theta = fac / (fac + kd_samples)
        e20 = 0.25 * kd_samples / fac

        rows.append({
            "ligand_receptor": r["ligand_receptor"],
            "ligand": lig, "receptor": rec,
            "active_band": band,
            "f_low": flow, "f_high": fhigh,
            "theta_median": round(float(np.median(theta)), 4),
            "theta_lo95": round(float(np.quantile(theta, 0.025)), 4),
            "theta_hi95": round(float(np.quantile(theta, 0.975)), 4),
            "E20_median": round(float(np.median(e20)), 3),
            "E20_lo95": round(float(np.quantile(e20, 0.025)), 3),
            "E20_hi95": round(float(np.quantile(e20, 0.975)), 3),
            "original_theta": r["theta"], "original_E20": r["E20"],
            "note": "Active-fraction band is a mechanistic prior, not a "
                    "measured free fraction.",
        })

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT_DIR, "occupancy_uncertainty.csv"),
               index=False, encoding="utf-8-sig")

    print("Written occupancy_uncertainty.csv:", out.shape)
    print("\nActive-band counts:")
    print(out["active_band"].value_counts().to_string())
    print("\nOccupancy uncertainty (signaling paths):")
    sig = out[out.active_band != "non_signaling"]
    print(sig[["ligand_receptor", "active_band", "theta_median",
               "theta_lo95", "theta_hi95", "E20_median"]].to_string(index=False))

    # Summary: how many signaling paths drop below 20% occupancy at median
    below20 = int((sig.theta_median < 0.20).sum())
    print(f"\nSignaling paths with median occupancy <20%: {below20}/{len(sig)}")


if __name__ == "__main__":
    main()
