options(repos = c(CRAN = "https://cloud.r-project.org"))
library(BiocManager)
install(c("affy", "rat2302.db"), update = FALSE, ask = FALSE, quiet = TRUE)
suppressPackageStartupMessages({
  library(affy)
  library(rat2302.db)
})
cat("BIOC_PACKAGES_OK\n")
cat("affy version:", as.character(packageVersion("affy")), "\n")
