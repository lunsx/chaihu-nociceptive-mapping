# -*- coding: utf-8 -*-
"""Box-free DiffDock-L pose analysis for the 5KIR-luteolin case.

The official DiffDock source was run locally on a CPU-only machine with the
released DiffDock-L checkpoints and a local ESM-2 (650M) model; ten box-free
poses were generated without any binding-site box. This script parses those
poses and, for each one, reports:

  * centroid distance to the canonical luteolin centroid (no alignment),
  * fixed-frame docking RMSD in the common protein frame (no centring),
  * centred, rotation-minimised shape RMSD (internal geometry only),
  * the nearest P2Rank 2.3.1 pocket and its centre distance.

The centred shape RMSD removes translation and is therefore not a binding-site
hit metric; the translation-preserving centroid distance and docking RMSD are.
"""
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from config import PATHS  # noqa: E402

# DiffDock source sits next to the project folder under the 草药 root.
DIFFDOCK_DIR = Path(os.environ.get(
    "CHAIHU_DIFFDOCK_DIR",
    PATHS["project_root"].parents[1] / "DiffDock-main"))
POSE_DIR = DIFFDOCK_DIR / "results" / "5kir_luteolin" / "5KIR_luteolin"
CANON_SDF = PATHS["dock_root"] / "md" / "luteolin_docked.sdf"
P2RANK_CSV = PATHS["processed_small"] / "pocket_validation_p2rank_predictions.csv"
OUT_CSV = PATHS["processed_small"] / "pocket_validation_diffdock_poses.csv"

# Use the spyrmsd package bundled with the DiffDock source.
sys.path.insert(0, str(DIFFDOCK_DIR))
from spyrmsd.rmsd import symmrmsd  # noqa: E402


def mol_from_path(path):
    # RDKit 2022.03 cannot open non-ASCII Windows paths via its file reader;
    # read the mol block in Python (Unicode-safe) and parse from string.
    block = Path(path).read_text(encoding="utf-8", errors="replace")
    return Chem.MolFromMolBlock(block, removeHs=True, sanitize=True)


def heavy_info(path):
    m = mol_from_path(path)
    conf = m.GetConformer()
    coords = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                        conf.GetAtomPosition(i).z]
                       for i in range(m.GetNumAtoms())])
    anum = np.array([a.GetAtomicNum() for a in m.GetAtoms()])
    n = m.GetNumAtoms()
    adj = np.zeros((n, n), dtype=int)
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i, j] = 1
        adj[j, i] = 1
    return coords, anum, adj


def load_p2rank_centres():
    p = pd.read_csv(P2RANK_CSV, skipinitialspace=True)
    p.columns = [c.strip() for c in p.columns]
    p["name"] = p["name"].str.strip()
    return p


def main():
    ccoords, canum, cadj = heavy_info(CANON_SDF)
    p2 = load_p2rank_centres()
    pcent = p2[["center_x", "center_y", "center_z"]].to_numpy()

    files = sorted(POSE_DIR.glob("rank*_confidence*.sdf"),
                   key=lambda p: int(re.search(r"rank(\d+)_", p.name).group(1)))
    if not files:
        raise FileNotFoundError(f"no DiffDock poses in {POSE_DIR}")

    rows = []
    for f in files:
        rank = int(re.search(r"rank(\d+)_", f.name).group(1))
        conf = float(re.search(r"confidence(-?\d+\.\d+)", f.name).group(1))
        coords, anum, adj = heavy_info(f)
        centroid = coords.mean(axis=0)
        centroid_dist = float(np.linalg.norm(
            centroid - ccoords.mean(axis=0)))
        shape_rmsd = float(symmrmsd(ccoords, coords, canum, anum, cadj, adj,
                                    center=True, minimize=True))
        docking_rmsd = float(symmrmsd(ccoords, coords, canum, anum, cadj, adj,
                                      center=False, minimize=False))
        pdists = np.linalg.norm(pcent - centroid, axis=1)
        j = int(pdists.argmin())
        rows.append({
            "rank": rank,
            "confidence": round(conf, 4),
            "centroid_distance_A": round(centroid_dist, 4),
            "docking_rmsd_noalign_A": round(docking_rmsd, 4),
            "shape_rmsd_centered_A": round(shape_rmsd, 4),
            "nearest_p2rank_pocket": p2.loc[j, "name"],
            "nearest_pocket_rank": int(p2.loc[j, "rank"]),
            "nearest_pocket_probability": round(float(p2.loc[j, "probability"]), 3),
            "pocket_center_distance_A": round(float(pdists[j]), 4),
            "centroid_x": round(centroid[0], 4),
            "centroid_y": round(centroid[1], 4),
            "centroid_z": round(centroid[2], 4),
        })

    frame = pd.DataFrame(rows)
    frame.to_csv(OUT_CSV, index=False)
    print(frame.to_string(index=False))
    d = frame["centroid_distance_A"].to_numpy()
    print("-" * 70)
    print(f"poses={len(frame)}  within_5A={int((d <= 5).sum())}  "
          f"within_10A={int((d <= 10).sum())}  min_centroid_dist={d.min():.2f} A")
    print("saved", OUT_CSV)


if __name__ == "__main__":
    main()
