# Runtime environment

This document records the exact CPU-only software stack used to produce every
result in the repository. No CUDA or OpenCL device is available, and no
wet-lab experiments are performed. Third-party binaries and gigabyte-scale data
are deliberately kept out of git; each is identified here with its version,
source, and license so a fresh machine can be rebuilt.

## 1. Hardware and operating system

- CPU-only workstation; no CUDA/OpenCL GPU. DiffDock and the molecular-dynamics
  runs therefore use multi-threaded CPU kernels.
- Windows, with PowerShell 7.6.4 as the shell. Portable Git is used for all
  version-control operations; `Bash` is not used on this host.
- A local HTTP proxy at `http://127.0.0.1:8902` is used for large downloads and
  for git traffic.

## 2. Python environments

Two interpreters are used because DiffDock pins an older scientific stack.

### 2.1 Main analysis interpreter (Python 3.13.16)

Used for docking analysis, molecular dynamics, MM-GBSA, figure rendering, and
the Word build scripts.

| Package | Version |
|---|---|
| Python | 3.13.16 |
| OpenMM | 8.6.1 |
| NumPy | 2.5.4 |
| pandas | 3.1.1 |
| SciPy | 1.18.1 |
| MDTraj | 1.11.2 |
| matplotlib | 3.11.2 |
| RDKit | 2026.09.2 |
| python-docx | 1.2.0 |

The OpenFF Sage 2.1.0 force field and TIP3P water model are used with OpenMM.

### 2.2 DiffDock conda environment (Python 3.9.25)

A Miniconda environment named `diffdock` holds the pinned DiffDock-L stack,
including PyTorch 1.13.1 (CPU build) and the four PyTorch Geometric extensions.
The complete locked package list is in
`scripts/17_runtime/environment_diffdock.yml` and is reproduced with:

```
conda env create -f scripts/17_runtime/environment_diffdock.yml
```

Key packages: Python 3.9.25, torch 1.13.1+cpu, torch-geometric 2.2.0,
torch-cluster/scatter/sparse/spline-conv (+pt113cpu), e3nn 0.5.1, fair-esm
2.0.0, rdkit-pypi 2022.3.3, prody 2.2.0, NumPy 1.23.5.

## 3. External executables and engines

| Tool | Version | Runtime requirement | License |
|---|---|---|---|
| AutoDock Vina | 1.2.7 (standalone `vina.exe`, supports the Vinardo scoring function) | native executable | Apache License 2.0 |
| P2Rank | 2.3.1 | Java 8 | MIT |
| P2Rank | 2.5.1 | Java 17 or newer | MIT |
| P2Rank | 2.4.2 | Java 8 (present locally; not used in the reported analysis) | MIT |
| DiffDock | DiffDock-L, official gcorso/DiffDock source | conda env above, CPU | MIT |

- Java: a Java 8 runtime is the default on `PATH` (used for P2Rank 2.3.1), and
  JDK 25 is installed separately for P2Rank 2.5.1.
- P2Rank distributions and their source tarballs are stored under the local
  docking work root; they are not redistributed in git.
- The `spyrmsd` implementation used for RMSD is the copy bundled inside the
  DiffDock source tree, not a separately installed package. On 2026-12-02 a
  standalone `spyrmsd` 0.9.0 (with `rustworkx` 0.18.1) was additionally pip-installed
  so the legacy `16_pocket_validation` import resolves; it is not part of the stack
  that produced the reported 3.0 results.

## 4. Model checkpoints and language-model files

All checkpoints are loaded from local disk after a one-time download; the
inference code never reaches the network once they are cached.

| File | Size (bytes) | Source |
|---|---|---|
| DiffDock-L score model `best_ema_inference_epoch_model.pt` | 121,063,553 | released DiffDock-L checkpoints |
| DiffDock-L confidence model `best_model_epoch75.pt` | 19,312,669 | released DiffDock-L checkpoints |
| ESM-2 650M `esm2_t33_650M_UR50D.pt` | 2,604,537,549 | https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t33_650M_UR50D.pt |
| ESM-2 contact regression | 3,687 | https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t33_650M_UR50D-contact-regression.pt |

The ESM checkpoint is required because DiffDock hard-codes protein language
model embeddings (ESM-2, representation layer 33, 1,280 dimensions); it cannot
be disabled. On this network a single long connection was throttled while a
fresh connection ran faster, so the resumable driver
`scripts/17_runtime/download_esm_loop.ps1` reconnects periodically and resumes
with `curl -C -` until the exact byte count is present.

## 5. Configuration via environment variables

The shared configuration lives in `scripts/config.py`. Environment variables
override the defaults so the same scripts run on the workstation, the Linux
cloud host, or a fresh clone.

| Variable | Consumed by | Purpose |
|---|---|---|
| `CHAIHU_PROJECT_ROOT` | `scripts/config.py` | project work root holding the analysis folders |
| `CHAIHU_DOCK_ROOT` | `scripts/config.py` | docking and heavy-IO root (default `C:\dockwork`) |
| `CHAIHU_VINA` | `scripts/config.py` | AutoDock Vina executable path |
| `CHAIHU_DIFFDOCK_DIR` | `scripts/16_pocket_validation/08_diffdock_boxfree.py` | DiffDock source directory; default is the project root's parent plus `DiffDock-main` |

## 6. What is intentionally excluded from git

The local docking work root contains regenerable or licensed material that is
not committed: the single-cell collection (about 14.8 GB), MD trajectories
(about 6.3 GB), the P2Rank distributions and tarballs (about 1.6 GB), local
build wheels (about 159 MB), and the DiffDock checkpoint archive (about 124
MB). These are re-fetchable from the sources and licenses listed above. Only
small derived tables, figures, source code, and the driver scripts in
`scripts/17_runtime/` are versioned; the derived tables are covered by the
SHA-256 checksum manifest under `data/processed_small/`.

## 7. Reproducibility drivers in this folder

- `environment_diffdock.yml`: locked conda specification for the DiffDock CPU
  environment.
- `download_esm_loop.ps1`: parameterized, resumable downloader for the ESM-2
  650M checkpoint under a throttled proxy.
