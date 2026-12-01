suppressPackageStartupMessages(library(Seurat))
# Local heavy-IO root; override with CHAIHU_DOCK_ROOT on another machine.
dock_root <- Sys.getenv("CHAIHU_DOCK_ROOT", unset = "C:/dockwork")
f <- file.path(dock_root, "decimap", "geo_external", "GSE239592",
               "GSE239592_UPMC_scRNA.rds")
out <- file.path(dock_root, "decimap", "wp24_external", "pbmc")
x <- readRDS(f)
assay_use <- "SCT"
DefaultAssay(x) <- assay_use
# 按 细胞类型 x 疾病治疗分组
x$grp <- paste(x$cellType.SCT, x$Type_treatment2, sep = "|")
Idents(x) <- x$grp
avg <- AverageExpression(x, assays = assay_use, slot = "data", verbose = FALSE)[[assay_use]]
ncells <- table(x$grp)
data_layer <- GetAssayData(x, assay = assay_use, layer = "data")
pct <- sapply(levels(Idents(x)), function(ct) {
  cells <- WhichCells(x, ident = ct)
  Matrix::rowMeans(data_layer[, cells, drop = FALSE] > 0)
})
write.csv(as.data.frame(avg), file = paste0(out, "_avg.csv"))
write.csv(as.data.frame(pct), file = paste0(out, "_pct.csv"))
write.csv(data.frame(group = names(ncells), n_cells = as.integer(ncells)),
          file = paste0(out, "_ncells.csv"), row.names = FALSE)
cat("exported groups:", ncol(avg), " genes:", nrow(avg), "\n")
