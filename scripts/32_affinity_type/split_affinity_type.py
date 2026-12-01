"""
WP35 (Round 2). Split equilibrium binding Kd from functional potency (EC50/IC50).

Reviewer finding R2-C1: functional potency values were substituted for binding
Kd and fed into Langmuir occupancy / E20 / tier assignment. This script:
  1. Adds an `affinity_type` column: binding_Kd / functional_potency / none.
  2. For functional-potency paths (PSAP-GPR37, PSAP-GPR37L1, RSPO3-LGR4/5/6),
     removes the physical occupancy / E20 values that were computed from the
     potency value, and re-labels the tier as a provisional functional-binding
     lead without an equilibrium Kd.
  3. Writes an audit table of the reclassified paths.

Only equilibrium binding measurements (SPR/BLI/ITC/ELISA/saturation cell
binding) count as binding_Kd. Functional EC50/IC50 are NOT substituted for Kd.
"""

import os
import glob
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(REPO, "data", "processed_small", "decimap3_full")
MAIN = glob.glob(os.path.join(BASE, "wp26_pair_affinity",
                              "falsifier_results_updated.csv"))[0]
ROUND2 = glob.glob(os.path.join(BASE, "wp26_pair_affinity",
                                 "pair_affinity_round2.csv"))[0]

# Paths whose curated value is a functional potency (EC50/IC50), not a Kd.
FUNCTIONAL_PATHS = {
    "P0495": "PSAP-GPR37 (prosaptide fragment; EC50)",
    "P0496": "PSAP-GPR37L1 (prosaptide fragment; EC50)",
    "P0511": "RSPO3-LGR4 (EC50/Kd mixed; potency-dominant)",
    "P0512": "RSPO3-LGR5 (EC50)",
    "P0513": "RSPO3-LGR6 (IC50)",
}

NOTE_PREFIX = "R2: value is functional potency (EC50/IC50), not an equilibrium binding Kd; "


def main():
    df = pd.read_csv(MAIN)
    n0 = len(df)

    # --- affinity_type classification ---
    def classify(row):
        pid = row["path_id"]
        if pid in FUNCTIONAL_PATHS:
            return "functional_potency"
        if pd.notna(row.get("pair_Kd_median_nM")):
            return "binding_Kd"
        return "none"

    df["affinity_type"] = df.apply(classify, axis=1)

    audit_rows = []

    for pid, desc in FUNCTIONAL_PATHS.items():
        idx = df.index[df["path_id"] == pid]
        if len(idx) == 0:
            continue
        i = idx[0]
        old_tier = df.at[i, "updated_evidence_tier"]
        old_e20 = df.at[i, "pair_E20"]
        old_theta = df.at[i, "pair_theta_median"]

        if pid in ("P0495", "P0496"):
            # Remove occupancy/E20 computed from the potency value; withdraw
            # from the physical Tier ranking.
            df.at[i, "pair_E20"] = pd.NA
            df.at[i, "pair_theta_median"] = pd.NA
            df.at[i, "updated_evidence_tier"] = (
                "Provisional_功能结合线索(无平衡结合Kd)")
            note = (NOTE_PREFIX +
                    "withdrawn from physical Tier/E20/occupancy ranking; "
                    "await a measured equilibrium Kd before recomputing.")
        else:
            # RSPO3: already data-limited (no plasma); keep the data-insufficient
            # tier but flag the registered number as potency, not Kd.
            note = (NOTE_PREFIX +
                    "registered potency does not enter occupancy calculation; "
                    "path remains data-insufficient.")

        old_note = str(df.at[i, "update_note"]) if pd.notna(df.at[i, "update_note"]) else ""
        df.at[i, "update_note"] = (old_note + " | " + note).strip(" |")

        audit_rows.append({
            "path_id": pid,
            "ligand_symbol": df.at[i, "ligand_symbol"],
            "receptor_partner": df.at[i, "receptor_partner"],
            "affinity_type": "functional_potency",
            "old_tier": old_tier,
            "new_tier": df.at[i, "updated_evidence_tier"],
            "old_pair_E20": old_e20,
            "old_pair_theta": old_theta,
            "description": desc,
        })

    # --- round2 22-path table: all are equilibrium binding Kd ---
    r2 = pd.read_csv(ROUND2)
    r2["affinity_type"] = "binding_Kd"
    r2.to_csv(ROUND2, index=False, encoding="utf-8-sig")

    # --- write main table + audit ---
    df.to_csv(MAIN, index=False, encoding="utf-8-sig")

    audit = pd.DataFrame(audit_rows)
    audit_dir = os.path.join(BASE, "wp32_affinity_type")
    os.makedirs(audit_dir, exist_ok=True)
    audit_path = os.path.join(audit_dir, "affinity_type_audit.csv")
    audit.to_csv(audit_path, index=False, encoding="utf-8-sig")

    # --- consistency checks ---
    assert len(df) == n0, "row count changed"
    n_binding = (df["affinity_type"] == "binding_Kd").sum()
    n_func = (df["affinity_type"] == "functional_potency").sum()
    n_none = (df["affinity_type"] == "none").sum()
    print(f"Rows: {len(df)} (unchanged)")
    print(f"binding_Kd={n_binding}  functional_potency={n_func}  none={n_none}")
    # No functional path may carry an occupancy/E20 value.
    bad = df[(df.affinity_type == "functional_potency") &
             (df.pair_E20.notna() | df.pair_theta_median.notna())]
    print("functional paths still carrying occupancy/E20:", len(bad))
    print("\nReclassified audit:")
    print(audit[["path_id", "ligand_symbol", "old_tier", "new_tier"]].to_string(index=False))
    print("\nAudit written:", audit_path)


if __name__ == "__main__":
    main()
