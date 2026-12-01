# LEGACY v2.1.1 rat-chip spike analysis (affy/rat2302.db); NOT part of the
# DECIMAP 3.0 liver-to-DRG pipeline. Retained for historical traceability.
suppressPackageStartupMessages({
  library(affy)
  library(rat2302.db)
})

dock_root <- Sys.getenv("CHAIHU_DOCK_ROOT", unset = "C:/dockwork")
cel_dir <- file.path(dock_root, "decimap", "geo_gs71021")
cels <- list.files(cel_dir, pattern = "\\.CEL$", full.names = TRUE)
raw <- ReadAffy(filenames = cels)
eset <- rma(raw, verbose = FALSE)
expr <- exprs(eset)

# 从文件名解析分组
base <- gsub("\\.CEL$", "", basename(cels))
# 去掉结尾的 "-重复号"：ET-1-1 -> ET-1；control-1 -> control
groups <- sapply(strsplit(base, "_"),
                 function(x) sub("-[0-9]+$", "", x[2]))
cat("样本分组:\n")
print(table(groups))

# 探针 -> 基因符号
probe_ids <- rownames(expr)
annot <- mapIds(rat2302.db, keys = probe_ids, column = "SYMBOL",
                keytype = "PROBEID", multiVals = "first")
expr_df <- data.frame(expr, symbol = annot, stringsAsFactors = FALSE)
expr_df <- expr_df[!is.na(expr_df$symbol), ]

# 基因级取均值（同基因多探针）
gene_mat <- rowsum(expr_df[, seq_len(ncol(expr))], group = expr_df$symbol)
cnt <- table(expr_df$symbol)
gene_mat <- gene_mat / as.numeric(cnt[rownames(gene_mat)])
symbols <- rownames(gene_mat)

do_de <- function(treat_name) {
  tr <- groups == treat_name
  ct <- groups == "control"
  out <- do.call(rbind, lapply(seq_len(nrow(gene_mat)), function(i) {
    x <- as.numeric(gene_mat[i, tr])
    y <- as.numeric(gene_mat[i, ct])
    data.frame(gene = symbols[i],
               logFC = mean(x) - mean(y),
               pval = tryCatch(t.test(x, y)$p.value,
                               error = function(e) NA_real_))
  }))
  out$padj <- p.adjust(out$pval, method = "BH")
  out[order(out$pval), ]
}

de1 <- do_de("ET-1")
write.csv(de1, file.path(dock_root, "decimap", "GSE71021_ET1_vs_control_DE.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\n===== ET-1 vs control 全局响应 =====\n")
cat("检测基因数:", nrow(de1), "\n")
cat("nominal p<0.05 基因数:", sum(de1$pval < 0.05, na.rm = TRUE), "\n")
cat("BH padj<0.05 基因数:", sum(de1$padj < 0.05, na.rm = TRUE), "\n")
cat("|logFC|>0.5 基因数:", sum(abs(de1$logFC) > 0.5), "\n")
cat("上调(logFC>0.3)基因数:", sum(de1$logFC > 0.3), "\n")

cat("\n差异最显著的前20个基因:\n")
print(head(de1, 20), row.names = FALSE)

# 三个内皮素处理的响应幅度对比
for (g in c("ET-1", "ET-2", "ET-3")) {
  d <- do_de(g)
  cat(sprintf("\n%s: 中位|logFC|=%.3f, p<0.05 数=%d, 上调数=%d\n",
              g, median(abs(d$logFC)), sum(d$pval < 0.05, na.rm = TRUE),
              sum(d$logFC > 0.3)))
}
