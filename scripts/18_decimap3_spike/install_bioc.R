# LEGACY v2.1.1 rat-chip annotation setup (affy/rat2302.db); NOT used by the
# DECIMAP 3.0 pipeline. Required R packages for 3.0 are listed in
# scripts/30_donor_mixed/r_environment.md.
options(repos = c(CRAN = "https://cloud.r-project.org"))
library(BiocManager)
install(c("affy", "rat2302.db"), update = FALSE, ask = FALSE, quiet = TRUE)
suppressPackageStartupMessages({
  library(affy)
  library(rat2302.db)
})
cat("BIOC_PACKAGES_OK\n")
cat("affy version:", as.character(packageVersion("affy")), "\n")
