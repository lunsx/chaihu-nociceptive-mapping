# DECIMAP 3.0: a falsifiable, physics-constrained computational framework for screening cross-organ cell–cell communication

Reproducible code and versioned result tables for the manuscript:

> **DECIMAP: a falsifiable, physics-constrained computational framework for screening cross-organ cell–cell communication**
> Fengkai Liu, Tianhui Gao*
> Target journal: *Computer Methods and Programs in Biomedicine* (Elsevier)
> Affiliation: School of Pharmacy, Qilu Medical University, Zibo, Shandong, China

DECIMAP 3.0 screens proposed ligand–receptor links between a diseased organ and a
distant sensory ganglion by falsification rather than expression ranking. Starting
from a curated ligand–receptor reference, candidate paths are registered with
explicit provenance; a donor-level abundance posterior, leave-one-donor-out
(LODO) stability, and a donor-level mixed-effects model test the supply side with
the donor (not the cell) as the independent unit; a physical compartment model
converts plasma concentration and binding affinity into receptor occupancy under a
three-scenario Monte Carlo; a response-side module converts receptor mRNA to
relative protein; and three executed falsification gates (supply, physical
accessibility, response) assign each path to an evidence tier. A genetic-anchoring
dimension is recorded where a public anchor exists but is not used as a pass/fail
gate. The pipeline is replicated in five independent public datasets.

The motivating case here is liver-to-dorsal root ganglion (DRG) communication in
chronic liver disease. Of 856 registered paths, 113 passed the initial
falsification gates (54 ligands, 89 receptors); under the four-state evidence
classification 45 were supported, 66 remained inconclusive for lack of quantitative
affinity or plasma data, 743 were not supported on directional negative evidence,
and two endothelin-1 long-range paths were quantitatively falsified for long-range
delivery while their local paracrine mode was retained. The study is entirely
computational: public de-identified data, no new human subjects, no animals, no
cell experiments.

## Repository layout

The active DECIMAP 3.0 analysis lives in numbered modules `18`–`33` and the
versioned result tables under `data/processed_small/decimap3_full/`.

```
chaihu-nociceptive-mapping/
├── README.md                 # this file
├── LICENSE                   # MIT
├── pyproject.toml            # Python package build and console entry point
├── requirements.txt          # 3.0 required Python packages (legacy deps commented)
├── environment.yml           # equivalent conda environment (name: decimap3)
├── manuscript/               # manuscript, supplementary materials, references
├── figures/                  # versioned publication figures
├── docs/                     # review reports, method notes, solution plans
├── data/
│   ├── processed_small/      # small result tables versioned in git
│   │   └── decimap3_full/   # DECIMAP 3.0 result tables (WP19–WP33)
│   └── raw_external_links/  # manifest.csv: data provenance, accession, status
├── scripts/
│   ├── 18_decimap3_spike/       # spike/sanity checks
│   ├── 19_candidate_registry/   # candidate path registration and provenance
│   ├── 20_supply_posterior/     # donor-level abundance posterior
│   ├── 21_physical/             # compartment model, occupancy, E20, precursor enzyme
│   ├── 22_response_side/         # mRNA-to-protein conversion, signaling interface
│   ├── 23_falsifier/            # integrated three-gate falsification and tiers
│   ├── 24_external_validation/  # five-dataset replication and endpoint analysis
│   ├── 25_software_manuscript/  # manuscript docx build, checksums
│   ├── 26_pair_affinity/         # pair-specific curated Kd / potency
│   ├── 27_evidence_status/       # four-state evidence classification
│   ├── 28_threshold_sdp/          # threshold robustness (same-decision probability)
│   ├── 29_active_fraction/       # active-fraction prior and occupancy correction
│   ├── 30_donor_mixed/           # donor-level mixed-effects model (variancePartition dream)
│   ├── 31_endpoints/            # endpoint matrix across external datasets
│   ├── 32_affinity_type/         # equilibrium Kd vs functional-potency audit
│   └── 33_fact_sensitivity/      # affinity fact-band sensitivity analysis
├── src/decimap/              # legacy v2.1.1 Python package (see below)
└── tests/                    # lightweight sanity checks and checksums
```

### Legacy assets (not part of the DECIMAP 3.0 analysis)

Modules `01`–`17`, the `src/decimap/` Python package, and the bundled
`chaihu_*` / `jinling_*` / `gse89632_*` CSV files belong to the earlier v2.1.1
formula-level de-circularization benchmark. They are retained to preserve the
historical record and prior reproducibility; the DECIMAP 3.0 scripts in modules
`18`–`33` do **not** import this package. The legacy console commands
(`decimap benchmark/degree/calibrate/portability/simulate/validate`) operate only
on the old formula benchmark data and should not be read as running the 3.0
falsification pipeline. The `src/decimap.egg-info/` directory is a regenerable
build artifact (produced by `pip install -e .`) and is excluded from version
control.

## Environment and reproduction

```bash
python -m venv .venv
.venv\Scripts\activate                  # Windows
python -m pip install -r requirements.txt
```

The DECIMAP 3.0 pipeline is CPU-based. The Python side is locked in
`requirements.txt` / `environment.yml`; the R side is locked separately in
`scripts/30_donor_mixed/r_environment.md` (R 4.6.2, Bioconductor 3.24;
variancePartition 1.44.0, edgeR 5.0.0, Seurat 6.0.0 are the packages actually
loaded by the 3.0 scripts). limma, lme4, ashr, and dreamlet are installed
locally but are not loaded by the 3.0 scripts.

### Local heavy-IO root and path configuration

Large raw objects (PSC/DRG h5ad, downloaded GEO references, HPA cache) are
excluded from version control. Scripts resolve their location through
`scripts/config.py`, which honours two environment variables:

- `CHAIHU_DOCK_ROOT` — local heavy-IO root (default `C:\dockwork`); holds the
  `psc/`, `drg/`, and `decimap/` working-cache subdirectories.
- `CHAIHU_PROJECT_ROOT` — project work root holding the analysis folders;
  defaults to the parent of the repository on a fresh clone.

On a new machine, place the raw objects under the equivalent subdirectories of
`CHAIHU_DOCK_ROOT` (or set the variable to point at them); repository-internal
result tables are located relative to the repository root and need no local
path configuration.

Large raw objects are not versioned in git; their provenance and download
links are recorded in `data/raw_external_links/manifest.csv`, where each
entry is tagged `decimap3 ...` (used in this round) or `legacy / not used in
DECIMAP 3.0`.

Result tables are checksummed; `scripts/25_software_manuscript/` provides
`generate_checksums.py` and `verify_checksums.py`. The checksum table covers
files tracked in version control; after staging new 3.0 result tables, rerun
`generate_checksums.py` and then `verify_checksums.py` before release.

### Documentation distribution boundary

`docs/` contains both the current 3.0 method notes and historical v2.1.1
exploration reports (cross-formula benchmark, docking/MM-GBSA, MR, legacy
review Q&A). The DECIMAP 3.0 methods are those in the manuscript (`manuscript/`)
and supplementary materials; the legacy reports are retained for traceability
only. Whether the legacy `docs/` reports are included in the public release
package is a packaging decision made before submission.

## Reproducibility boundaries

- Random seeds are fixed in stochastic scripts; multiple testing uses
  Benjamini–Hochberg FDR within the candidate subset.
- The spatial-proximity endpoint could not be assessed: no spatial transcriptomic
  data on the liver–DRG axis were analyzed this round.
- The donor–disease comparison is non-paired and group-level, not individual-level;
  the donor random effect absorbs between-donor variation but cannot remove the
  donor–condition nesting or identify individual-level causal effects.
- Direct binding, downstream causal perturbation, and analgesic efficacy are not
  demonstrated here and are left to later experimental work.
- Conclusions are scoped to the liver-to-DRG system studied here.

## Citation and archived data

The DECIMAP 3.0 release archive DOI will be assigned when the frozen snapshot is
published on Zenodo; it is to be added here after release and is not pre-assigned.
The legacy DOI badge below resolves to the earlier v2.1.1 formula-benchmark
release and is retained only to identify that prior archive:

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24283745.svg)](https://doi.org/10.5281/zenodo.24283745)

All source data come from public repositories named in
`data/raw_external_links/manifest.csv` and `docs/data_sources.md`.

## License

Code is released under the MIT License (`LICENSE`). Third-party databases retain
their own licenses.

## Contact

- Corresponding author: Tianhui Gao, gaotianhui@qlmu.edu.cn
- First author: Fengkai Liu
