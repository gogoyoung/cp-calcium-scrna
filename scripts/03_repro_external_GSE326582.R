# ==============================================================================
# 03_repro_external_GSE326582.R — 外部队列 GSE326582 独立复核 (repro_v4)
# 输入: 原始数据/GSE326582/
# 输出: repro_v4/results/F_GSE326582_repro_*.csv
# ==============================================================================
suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
  library(limma)
})

base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
raw_dir   <- file.path(base_proj, "原始数据/GSE326582")
orig_proj <- file.path(base_proj, "迁移数据/calcium_pancreatitis_project_20261226/calcium_pancreatitis_project")
out_dir   <- file.path(base_proj, "repro_v4/results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(orig_proj, "calcium_config.R"))

# 1. Read phenotype & FPKM
gse <- getGEO(filename = file.path(raw_dir, "matrix/GSE326582_series_matrix.txt.gz"), getGPL = FALSE)
ph <- pData(gse)
write.csv(ph, file.path(out_dir, "GSE326582_phenotype_full.csv"))

fpkm <- fread(file.path(raw_dir, "supplementary/GSE326582_gene_fpkm.txt.gz"))
cat(sprintf("GSE326582 FPKM dim: %d x %d\n", nrow(fpkm), ncol(fpkm)))

# Match CTRL (5) & CP (7) samples explicitly (per original F_GSE326582_scores.csv)
orig_scores <- fread(file.path(orig_proj, "results_bundle/F_GSE326582_scores.csv"))
samples_use <- orig_scores$样本
groups_use  <- orig_scores$分组
stopifnot(all(samples_use %in% colnames(fpkm)))

# Deduplicate gene_name keeping highest mean expression
fpkm_sub <- fpkm[!is.na(gene_name) & gene_name != ""]
expr_m <- as.matrix(fpkm_sub[, ..samples_use])
rownames(expr_m) <- fpkm_sub$gene_name
row_means <- rowMeans(expr_m, na.rm = TRUE)
ord <- order(row_means, decreasing = TRUE)
expr_m <- expr_m[ord, , drop = FALSE]
expr_m <- expr_m[!duplicated(rownames(expr_m)), , drop = FALSE]

# Log2(FPKM + 1)
log_expr <- log2(expr_m + 1)

# Match 31 calcium genes
ca_present <- rownames(log_expr)[tolower(rownames(log_expr)) %in% tolower(CALCIUM_GENES)]
# Filter genes with non-zero variance across the 12 samples
ca_var <- apply(log_expr[ca_present, , drop = FALSE], 1, sd)
ca_active <- ca_present[ca_var > 0]
cat(sprintf("Calcium genes in GSE326582: %d matched, %d with non-zero variance\n",
            length(ca_present), length(ca_active)))

# Z-score per gene across the 12 samples, then mean per sample
z_ca <- t(scale(t(log_expr[ca_active, , drop = FALSE])))
ca_score <- colMeans(z_ca, na.rm = TRUE)

repro_df <- data.frame(
  sample = samples_use,
  group = groups_use,
  repro_ca_score = as.numeric(ca_score[samples_use]),
  orig_ca_score = orig_scores$钙评分,
  stringsAsFactors = FALSE
)
write.csv(repro_df, file.path(out_dir, "F_GSE326582_repro_scores.csv"), row.names = FALSE)
print(repro_df, row.names = FALSE)

cp_v <- repro_df$repro_ca_score[repro_df$group == "CP"]
ct_v <- repro_df$repro_ca_score[repro_df$group == "CTRL"]
cat(sprintf("\nRepro GSE326582: CP=%.4f (n=%d) vs CTRL=%.4f (n=%d) | Delta=%+.4f | exact Wilcoxon p=%.4f | approx p=%.4f | cor with orig=%.4f\n",
            mean(cp_v), length(cp_v), mean(ct_v), length(ct_v),
            mean(cp_v) - mean(ct_v),
            wilcox.test(cp_v, ct_v, exact = TRUE)$p.value,
            suppressWarnings(wilcox.test(cp_v, ct_v, exact = FALSE)$p.value),
            cor(repro_df$repro_ca_score, repro_df$orig_ca_score)))

# limma gene-level DE on detected calcium genes
grp_f <- factor(groups_use, levels = c("CTRL", "CP"))
design <- model.matrix(~ grp_f)
fit <- lmFit(log_expr[ca_active, samples_use, drop = FALSE], design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = "grp_fCP", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
write.csv(tt, file.path(out_dir, "F_GSE326582_repro_genes.csv"), row.names = FALSE)
cat(sprintf("Gene-level limma: %d up, %d down, %d adj.P.Val < 0.05\n",
            sum(tt$logFC > 0), sum(tt$logFC < 0), sum(tt$adj.P.Val < 0.05)))
cat("\n=== 03_repro_external_GSE326582.R COMPLETED ===\n")
