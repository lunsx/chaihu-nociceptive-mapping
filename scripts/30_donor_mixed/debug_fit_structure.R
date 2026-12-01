# 调试 dream 返回对象结构（小基因子集，快速）
suppressMessages({ library(variancePartition); library(edgeR) })
repo_root <- Sys.getenv("CHAIHU_PROJECT_ROOT",
                        unset = normalizePath(file.path(getwd(), "..", ".."),
                                               mustWork = FALSE))
OUT <- file.path(repo_root, "data", "processed_small", "decimap3_full",
                 "wp30_donor_mixed")
counts <- read.csv(file.path(OUT,"counts_pseudobulk.csv"), row.names=1, check.names=FALSE)
meta   <- read.csv(file.path(OUT,"metadata_pseudobulk.csv"), check.names=FALSE)
cand   <- read.csv(file.path(OUT,"candidate_ligands.csv"), check.names=FALSE)$ligand_symbol
counts <- counts[, meta$sample, drop=FALSE]
rownames(meta) <- meta$sample
meta$disease_short <- ifelse(meta$disease=="primary sclerosing cholangitis","PSC",
                      ifelse(meta$disease=="primary biliary cholangitis","PBC","normal"))
meta$disease_short <- factor(meta$disease_short, levels=c("normal","PSC","PBC"))
meta$cell_type <- factor(meta$cell_type); meta$donor_id <- factor(meta$donor_id)
y <- calcNormFactors(DGEList(counts=as.matrix(counts)))
logcpm <- cpm(y, log=TRUE, prior.count=1)
# 候选 + 方差最高的 60 个基因
v <- apply(logcpm,1,var)
top <- names(sort(v, decreasing=TRUE))[1:60]
genes <- unique(c(cand[cand %in% rownames(logcpm)], top))
logcpm <- logcpm[genes,]
cat("genes:", nrow(logcpm), "\n")
fit <- dream(logcpm, ~ disease_short + cell_type + (1|donor_id), data=meta, suppressMessages=TRUE)
cat("\n=== names(fit) ===\n"); print(names(fit))
cat("\n=== class ===\n"); print(class(fit))
cat("\n=== coefficients dim ===\n"); print(dim(fit$coefficients))
cat("\n=== p.values class/dim ===\n")
print(class(fit$p.values)); if(!is.null(fit$p.values)) print(dim(fit$p.values))
cat("\n=== varPar class/colnames ===\n")
print(class(fit$varPar)); if(!is.null(fit$varPar)){ print(colnames(fit$varPar)); print(head(fit$varPar)) }
cat("\n=== p.values head ===\n")
if(!is.null(fit$p.values)) print(head(fit$p.values[, grep("disease", colnames(fit$p.values)), drop=FALSE]))
cat("\n=== fit$df.residual / other slots ===\n")
for(nm in names(fit)){ cat(nm,":",class(fit[[nm]]),"\n") }
