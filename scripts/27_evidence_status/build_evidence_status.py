"""
WP29 evidence-status reconstruction.

Re-labels the 856 candidate paths into four transparent states, separating
"evidence of absence" (contradicted / not supported) from "absence of
evidence" (insufficient data). Original columns are preserved; new columns
are appended.

States
------
Surviving             : passes supply/physical/response gates on available
                        evidence; evidence nature = supported.
Inconclusive          : retained but lacks quantitative affinity or plasma
                        data; evidence absent, not contradicted
                        (absence of evidence).
Not_supported         : eliminated because supply is non-robust, receptor
                        undetectable, or the pair is non-cognate
                        (evidence of absence / directional negative).
Falsified_longrange  : EDN1 long-range circulating delivery was
                        quantitatively falsified; the local paracrine mode
                        is retained. Evidence of absence applies to the
                        long-range mode only.
"""

import os
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(
    REPO, "data", "processed_small", "decimap3_full",
    "wp26_pair_affinity", "falsifier_results_updated.csv",
)
OUT_DIR = os.path.join(
    REPO, "data", "processed_small", "decimap3_full", "wp27_evidence_status",
)
os.makedirs(OUT_DIR, exist_ok=True)


def classify(row):
    ligand = str(row["ligand_symbol"])
    tier = str(row["updated_evidence_tier"])
    survives = bool(row["survives_falsification"])
    data_limited = "数据不足" in tier

    if ligand == "EDN1":
        return (
            "Falsified_longrange",
            "evidence of absence (long-range delivery)",
            "Long-range circulating delivery falsified quantitatively "
            "(precursor ~6 orders of magnitude below enzyme Km); local "
            "endothelial-neural paracrine retained.",
        )
    if survives and not data_limited:
        return (
            "Surviving",
            "supported",
            "Passed supply, physical, and response gates on available evidence.",
        )
    if survives and data_limited:
        return (
            "Inconclusive",
            "absence of evidence",
            "Retained but lacks quantitative affinity or plasma concentration; "
            "evidence is absent, not contradicted.",
        )
    if data_limited:
        return (
            "Inconclusive",
            "absence of evidence",
            "No quantitative binding measurement after targeted search; "
            "unassigned rather than imputed.",
        )
    return (
        "Not_supported",
        "evidence of absence",
        "Not supported: supply non-robust, receptor undetectable in DRG, "
        "or non-cognate / enzyme-only association.",
    )


def main():
    df = pd.read_csv(SRC)
    statuses, natures, notes = [], [], []
    for _, row in df.iterrows():
        s, n, note = classify(row)
        statuses.append(s)
        natures.append(n)
        notes.append(note)
    df["evidence_status"] = statuses
    df["evidence_nature"] = natures
    df["status_note"] = notes

    out_csv = os.path.join(OUT_DIR, "evidence_status_table.csv")
    df.to_csv(out_csv, index=False, encoding="utf-8-sig")

    summary = (
        df.groupby(["evidence_status", "evidence_nature"]).size()
        .reset_index(name="n")
        .sort_values("n", ascending=False)
    )
    summary_csv = os.path.join(OUT_DIR, "evidence_status_summary.csv")
    summary.to_csv(summary_csv, index=False, encoding="utf-8-sig")

    print("Written:", out_csv)
    print("Written:", summary_csv)
    print("\nStatus counts:")
    print(df["evidence_status"].value_counts().to_string())
    print("\nNature counts:")
    print(df["evidence_nature"].value_counts().to_string())
    assert len(df) == 856, f"expected 856 rows, got {len(df)}"


if __name__ == "__main__":
    main()
