# R environment for DECIMAP 3.0

This file locks the R side of the DECIMAP 3.0 donor-level mixed-effects model
and the PBMC external-validation conversion. The Python side is locked in
the repository root `environment.yml` / `requirements.txt`.

## Runtime

- R: 4.6.2 (2026-10-29, UCRT)
- Bioconductor: 3.24

## Packages actually loaded by the 3.0 scripts

| Package | Version (local snapshot 2026-12-01) | Loaded in |
|---|---|---|
| variancePartition | 1.44.0 | `donor_mixed_model.R`, `debug_fit_structure.R`, `list_fns.R` |
| edgeR | 5.0.0 | `donor_mixed_model.R`, `debug_fit_structure.R` |
| Seurat | 6.0.0 | `../24_external_validation/export_pbmc.R` |

## Installed locally but NOT loaded by the 3.0 scripts

These are recorded for traceability only; they are not required to reproduce
the 3.0 mixed-model or external-validation results.

| Package | Version (local snapshot) | Note |
|---|---|---|
| limma | 4.0.0 | available; not called by the 3.0 scripts |
| lme4 | 2.1-0 | available; not called by the 3.0 scripts |
| ashr | 2.2-63 | available; not called by the 3.0 scripts |
| dreamlet | 1.12.0 | later single-cell extension; not loaded in this analysis |

## Reproduce the R environment

```r
install.packages("BiocManager")
BiocManager::install(version = "3.24", ask = FALSE)
BiocManager::install(c("variancePartition", "edgeR", "Seurat"), ask = FALSE)
```

Record the exact session snapshot after install:

```r
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
```

> Version note: the versions above were recorded from the local analysis
> machine on 2026-12-01. If Bioconductor 3.24 resolves different patch
> versions on a fresh install, record the resulting `sessionInfo.txt` in this
> directory rather than back-filling unverified version numbers.
