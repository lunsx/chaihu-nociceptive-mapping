# WP30 供体级混合模型（variancePartition dream; dreamlet 为后续单细胞扩展包，本脚本未加载）
# 输入: wp30_donor_mixed/counts_pseudobulk.csv, metadata_pseudobulk.csv, candidate_ligands.csv
# 输出: wp30_donor_mixed/mixed_model_results.csv  候选配体疾病效应、供体方差占比、与 LODO 方向一致率
#
# 设计局限（须在文稿/报告中写明）:
#   每个供体仅属一个疾病组，供体与疾病完全嵌套（非配对、无个体内重复）；
#   供体随机效应只能吸收供体间变异、缓解伪重复，不能消除设计混杂，也不能识别个体因果效应。

suppressMessages({
  library(variancePartition)
  library(edgeR)
})

# Repository root: honour CHAIHU_PROJECT_ROOT, otherwise resolve relative to
# the working directory (run from scripts/30_donor_mixed/). No local
# workstation absolute path is hard-coded.
repo_root <- Sys.getenv("CHAIHU_PROJECT_ROOT",
                        unset = normalizePath(file.path(getwd(), "..", ".."),
                                               mustWork = FALSE))
OUT <- file.path(repo_root, "data", "processed_small", "decimap3_full",
                 "wp30_donor_mixed")

counts <- read.csv(file.path(OUT, "counts_pseudobulk.csv"), row.names = 1, check.names = FALSE)
meta   <- read.csv(file.path(OUT, "metadata_pseudobulk.csv"), check.names = FALSE)
cand   <- read.csv(file.path(OUT, "candidate_ligands.csv"), check.names = FALSE)$ligand_symbol

# 样本对齐
counts <- counts[, meta$sample, drop = FALSE]
rownames(meta) <- meta$sample

# 疾病短标签，normal 为参照
meta$disease_short <- ifelse(meta$disease == "primary sclerosing cholangitis", "PSC",
                       ifelse(meta$disease == "primary biliary cholangitis", "PBC", "normal"))
meta$disease_short <- factor(meta$disease_short, levels = c("normal", "PSC", "PBC"))
meta$cell_type     <- factor(meta$cell_type)
meta$donor_id      <- factor(meta$donor_id)

# logCPM 标准化（pseudobulk 计数）
y <- DGEList(counts = as.matrix(counts))
y <- calcNormFactors(y)
logcpm <- cpm(y, log = TRUE, prior.count = 1)

# 低表达过滤：至少在 10% 样本 logCPM > 0；候选配体强制保留；再取高变异 top2000 提速
keep <- rowSums(logcpm > 0) >= 0.10 * ncol(logcpm)
keep[rownames(logcpm) %in% cand] <- TRUE
logcpm <- logcpm[keep, , drop = FALSE]
varg <- apply(logcpm, 1, var)
top_var <- names(sort(varg, decreasing = TRUE))[1:2000]
logcpm <- logcpm[unique(c(top_var, cand[cand %in% rownames(logcpm)])), , drop = FALSE]
cat("genes after low-expression filter:", nrow(logcpm), "\n")
cat("pseudobulk samples:", ncol(logcpm), " donors:", nlevels(meta$donor_id), "\n")

# 供体随机效应混合模型
form <- ~ disease_short + cell_type + (1 | donor_id)
fit  <- dream(logcpm, form, data = meta, suppressMessages = TRUE)

# 候选配体结果提取
coef_names <- colnames(fit$coefficients)
cat("model coefficients:", paste(coef_names, collapse = ", "), "\n")

get_coef <- function(gene, cname) {
  if (!(gene %in% rownames(fit$coefficients)) || !(cname %in% coef_names)) return(NA_real_)
  fit$coefficients[gene, cname]
}
get_p <- function(gene, cname) {
  if (!(gene %in% rownames(fit$p.value)) || !(cname %in% coef_names)) return(NA_real_)
  fit$p.value[gene, cname]
}

# 供体随机效应方差占比：对候选配体子集单独做方差分区（避免全基因二次慢模型）
cand_in <- cand[cand %in% rownames(logcpm)]
vp <- NULL
tryCatch({
  vp_fit <- fitExtractVarPartModel(
    logcpm[cand_in, , drop = FALSE],
    ~ disease_short + cell_type + (1 | donor_id), data = meta,
    suppressMessages = TRUE)
  vp <- as.data.frame(vp_fit)
  donor_col <- grep("donor_id", colnames(vp), value = TRUE)
}, error = function(e) { cat("varPart error:", conditionMessage(e), "\n") })

get_donor_var <- function(gene) {
  if (is.null(vp) || !(gene %in% rownames(vp)) || length(donor_col) == 0) return(NA_real_)
  vp[gene, donor_col[1]]
}

res <- data.frame(
  ligand_symbol = cand,
  in_model = cand %in% rownames(fit$coefficients),
  PSC_logFC = NA_real_, PSC_p = NA_real_,
  PBC_logFC = NA_real_, PBC_p = NA_real_,
  PSC_q = NA_real_, PBC_q = NA_real_, q_pooled = NA_real_,
  donor_var_frac = NA_real_,
  n_samples = NA_integer_, n_donors = NA_integer_,
  stringsAsFactors = FALSE
)

cPSC <- grep("disease_shortPSC", coef_names, value = TRUE)
cPBC <- grep("disease_shortPBC", coef_names, value = TRUE)

for (i in seq_len(nrow(res))) {
  g <- res$ligand_symbol[i]
  if (!res$in_model[i]) next
  if (length(cPSC) == 1) { res$PSC_logFC[i] <- get_coef(g, cPSC); res$PSC_p[i] <- get_p(g, cPSC) }
  if (length(cPBC) == 1) { res$PBC_logFC[i] <- get_coef(g, cPBC); res$PBC_p[i] <- get_p(g, cPBC) }
  res$donor_var_frac[i] <- get_donor_var(g)
  res$n_samples[i] <- sum(meta$donor_id %in% meta$donor_id[meta$sample %in% colnames(logcpm)])
  res$n_donors[i] <- nlevels(meta$donor_id)
}

# --- Benjamini-Hochberg multiple-testing correction (R2, reviewer R2-C2) ---
# Within the candidate-ligand subset. Separate PSC/PBC BH plus a pooled BH over
# both coefficients. NA p-values stay NA. Raw p-values are retained for reference;
# significance statements in the manuscript must use the BH q-values.
bh <- function(p) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  q[ok] <- p.adjust(p[ok], method = "BH")
  q
}
res$PSC_q <- bh(res$PSC_p)
res$PBC_q <- bh(res$PBC_p)
pooled_p <- c(res$PSC_p, res$PBC_p)
pooled_q <- bh(pooled_p)
res$q_pooled <- pooled_q[seq_len(nrow(res))]

# --- 与现有 LODO 方向核对（ligand 级聚合） ---
lodo_path <- file.path(repo_root, "data", "processed_small", "decimap3_full",
                       "lodo_direction_stability.csv")
if (file.exists(lodo_path)) {
  lodo <- read.csv(lodo_path, check.names = FALSE)
  lodo_agg <- aggregate(logFC_PSC ~ ligand_symbol, lodo, function(x) sign(mean(x, na.rm = TRUE)))
  names(lodo_agg)[2] <- "lodo_PSC_sign"
  lodo_cons <- aggregate(direction_consistent ~ ligand_symbol, lodo, any)
  names(lodo_cons)[2] <- "lodo_any_consistent"
  res <- merge(res, lodo_agg, by = "ligand_symbol", all.x = TRUE)
  res <- merge(res, lodo_cons, by = "ligand_symbol", all.x = TRUE)
  res$dream_PSC_sign <- sign(res$PSC_logFC)
  res$direction_agree_PSC <- with(res, !is.na(lodo_PSC_sign) & lodo_PSC_sign == dream_PSC_sign)
} else {
  res$lodo_PSC_sign <- NA; res$direction_agree_PSC <- NA
}

write.csv(res, file.path(OUT, "mixed_model_results.csv"), row.names = FALSE)

# 汇总
cat("\n=== mixed model summary ===\n")
cat("candidate ligands:", nrow(res), "\n")
cat("in model:", sum(res$in_model, na.rm = TRUE), "\n")
cat("PSC logFC > 0:", sum(res$PSC_logFC > 0, na.rm = TRUE),
    " PSC logFC < 0:", sum(res$PSC_logFC < 0, na.rm = TRUE), "\n")
if ("direction_agree_PSC" %in% names(res)) {
  agree <- res$direction_agree_PSC[!is.na(res$direction_agree_PSC)]
  cat("LODO vs dream PSC direction agreement:", sum(agree), "/", length(agree),
      "=", round(100 * mean(agree), 1), "%\n")
}
cat("\nTop candidate ligands by |PSC logFC|:\n")
ord <- order(-abs(res$PSC_logFC), na.last = NA)
print(head(res[ord, c("ligand_symbol", "PSC_logFC", "PSC_p", "PSC_q", "donor_var_frac", "direction_agree_PSC")], 15), row.names = FALSE)

cat("\nBH-corrected (q<0.05): PSC=", sum(res$PSC_q < 0.05, na.rm = TRUE),
    " PBC=", sum(res$PBC_q < 0.05, na.rm = TRUE), "\n", sep = "")
cat("Raw p<0.05 but BH q>=0.05 (exploratory only): PSC=",
    sum(res$PSC_p < 0.05 & res$PSC_q >= 0.05, na.rm = TRUE), "\n", sep = "")
