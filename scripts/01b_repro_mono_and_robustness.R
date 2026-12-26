# Resume steps [6/7] and [7/7] directly from saved GSE165045_seurat_v4.rds
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(DESeq2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(data.table)
  library(dplyr)
  library(Matrix)
})

set.seed(42)
options(timeout = 600)

base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
orig_proj <- file.path(base_proj, "迁移数据/calcium_pancreatitis_project_20261226/calcium_pancreatitis_project")
out_dir   <- file.path(base_proj, "repro_v4/results")

source(file.path(orig_proj, "calcium_config.R"))
cp <- readRDS(file.path(out_dir, "GSE165045_seurat_v4.rds"))
k1 <- read.csv(file.path(out_dir, "K1_sample_level_repro.csv"), stringsAsFactors = FALSE)
genes_found <- rownames(cp)[tolower(rownames(cp)) %in% tolower(CALCIUM_GENES)]
stopifnot(length(genes_found) == 31)

calc_group_stats <- function(x, y, label) {
  nx <- length(x); ny <- length(y)
  mx <- mean(x); my <- mean(y)
  delta <- mx - my
  sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
  d_pooled <- if (!is.na(sp) && sp > 0) delta / sp else NA_real_
  w_exact  <- tryCatch(wilcox.test(x, y, exact = TRUE)$p.value, error = function(e) NA_real_)
  w_approx <- suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value)
  tt <- t.test(x, y, var.equal = FALSE)
  data.frame(
    comparison = label,
    n1 = nx, mean1 = mx, n2 = ny, mean2 = my,
    delta = delta,
    wilcox_p_exact = w_exact,
    wilcox_p_approx = w_approx,
    welch_t_p = tt$p.value,
    ci95_low = tt$conf.int[1],
    ci95_high = tt$conf.int[2],
    cohen_d_pooled = d_pooled,
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# [6/7] Monocyte Pseudobulk DESeq2, Ligands & KEGG GSEA
# ==============================================================================
cat("\n=== [6/7] Monocyte Pseudobulk DESeq2, Ligands & KEGG GSEA ===\n")
mono <- subset(cp, subset = celltype == "Monocytes")
counts_mat <- GetAssayData(mono, assay = "RNA", layer = "counts")
samples_u <- sort(unique(mono$sample))
pb_counts <- sapply(samples_u, function(s) Matrix::rowSums(counts_mat[, mono$sample == s, drop = FALSE]))
coldata <- as.data.frame(k1[match(samples_u, k1$sample), c("sample", "condition", "subtype")])
rownames(coldata) <- coldata$sample
coldata$condition <- factor(coldata$condition, levels = c("Normal", "CP"))
stopifnot(identical(colnames(pb_counts), rownames(coldata)))

keep_genes <- rowSums(pb_counts >= 10) >= 3
dds <- DESeqDataSetFromMatrix(countData = round(pb_counts[keep_genes, ]), colData = coldata, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds, contrast = c("condition", "CP", "Normal")))
res$gene <- rownames(res)
res <- res[order(res$padj), ]
write.csv(res, file.path(out_dir, "K7_monocyte_DESeq2_repro.csv"), row.names = FALSE)
cat(sprintf("Monocyte pseudobulk genes tested: %d | padj < 0.05: %d\n",
            nrow(res), sum(res$padj < 0.05, na.rm = TRUE)))
cat("Top 10 monocyte DEGs by padj:\n")
print(head(res[, c("gene", "log2FoldChange", "pvalue", "padj")], 10), row.names = FALSE)

# Key ligands
ligands <- intersect(c("CXCL8", "CXCL2", "CXCL3", "IL1B", "CCL3", "CCL4", "SPP1", "MIF", "TNF"), rownames(mono))
data_mat <- GetAssayData(mono, assay = "RNA", layer = "data")
lig_donor <- sapply(samples_u, function(s) Matrix::rowMeans(data_mat[ligands, mono$sample == s, drop = FALSE]))
lig_df <- data.frame(gene = rownames(lig_donor), lig_donor, check.names = FALSE)
write.csv(lig_df, file.path(out_dir, "K8_monocyte_ligand_donor_repro.csv"), row.names = FALSE)

lig_stats <- do.call(rbind, lapply(ligands, function(g) {
  vals <- as.numeric(lig_donor[g, ])
  cp_v <- vals[coldata$condition == "CP"]; ct_v <- vals[coldata$condition == "Normal"]
  data.frame(
    gene = g,
    mean_CP = mean(cp_v), mean_Ctl = mean(ct_v),
    deseq2_log2FC = res$log2FoldChange[match(g, res$gene)],
    deseq2_padj = res$padj[match(g, res$gene)],
    wilcox_p_exact = tryCatch(wilcox.test(cp_v, ct_v, exact = TRUE)$p.value, error = function(e) NA_real_),
    wilcox_p_approx = suppressWarnings(wilcox.test(cp_v, ct_v, exact = FALSE)$p.value),
    stringsAsFactors = FALSE
  )
}))
write.csv(lig_stats, file.path(out_dir, "K8_monocyte_ligand_stats_repro.csv"), row.names = FALSE)
cat("\nMonocyte ligand stats:\n")
print(lig_stats, row.names = FALSE)

# KEGG GSEA (ranked by Wald stat)
set.seed(42)
gl <- res$stat
names(gl) <- res$gene
gl <- gl[!is.na(gl) & is.finite(gl)]
gl <- sort(gl, decreasing = TRUE)
map_entrez <- suppressMessages(bitr(names(gl), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
map_entrez <- map_entrez[!duplicated(map_entrez$SYMBOL) & !duplicated(map_entrez$ENTREZID), ]
gl_e <- gl[map_entrez$SYMBOL]
names(gl_e) <- map_entrez$ENTREZID
gl_e <- sort(gl_e, decreasing = TRUE)

gse_kegg <- tryCatch(
  gseKEGG(geneList = gl_e, organism = "hsa", pvalueCutoff = 1.0, pAdjustMethod = "BH", verbose = FALSE, seed = TRUE),
  error = function(e) { cat("gseKEGG failed:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(gse_kegg)) {
  dk <- as.data.frame(gse_kegg)
  write.csv(dk, file.path(out_dir, "I_monocyte_GSEA_KEGG_repro.csv"), row.names = FALSE)
  key_ids <- c("hsa04060", "hsa04657", "hsa04668", "hsa04062", "hsa04064", "hsa04621", "hsa04620", "hsa04020")
  cat("\nKey KEGG pathways in Monocytes:\n")
  print(dk[dk$ID %in% key_ids, c("ID", "Description", "NES", "pvalue", "p.adjust")], row.names = FALSE)
}

# ==============================================================================
# [7/7] Robustness: 2,000 UMI Downsampling & 1,000 Random Gene Sets
# ==============================================================================
cat("\n=== [7/7] Robustness: 2,000 UMI Downsampling & 1,000 Random Gene Sets ===\n")
set.seed(42)
raw_counts <- GetAssayData(cp, assay = "RNA", layer = "counts")
col_sums <- Matrix::colSums(raw_counts)
p_keep <- pmin(1, 2000 / col_sums)
rc <- as(raw_counts, "dgCMatrix")
col_idx <- rep(seq_len(ncol(rc)), diff(rc@p))
rc@x <- as.numeric(rbinom(length(rc@x), size = as.integer(rc@x), prob = p_keep[col_idx]))
rc <- Matrix::drop0(rc)
cp_ds <- CreateSeuratObject(counts = rc, meta.data = cp@meta.data[, c("sample", "condition", "subtype", "celltype")])
cp_ds <- NormalizeData(cp_ds, verbose = FALSE)
set.seed(42)
cp_ds <- AddModuleScore(cp_ds, features = list(genes_found), name = "Calcium_Score")
ds_agg <- cp_ds@meta.data %>%
  group_by(sample, condition, subtype) %>%
  summarise(score = mean(Calcium_Score1), .groups = "drop")
ds_stats <- rbind(
  calc_group_stats(ds_agg$score[ds_agg$subtype == "Idio"], ds_agg$score[ds_agg$subtype == "Ctl"], "ds2000_Idio_vs_Ctl"),
  calc_group_stats(ds_agg$score[ds_agg$subtype == "Her"],  ds_agg$score[ds_agg$subtype == "Ctl"], "ds2000_Her_vs_Ctl"),
  calc_group_stats(ds_agg$score[ds_agg$condition == "CP"], ds_agg$score[ds_agg$condition == "Normal"], "ds2000_CPall_vs_Ctl")
)
write.csv(ds_stats, file.path(out_dir, "A_downsampling_2000umi_repro.csv"), row.names = FALSE)
print(ds_stats, row.names = FALSE)

# 9/9 directional consistency after downsampling
ds_ct <- cp_ds@meta.data %>%
  filter(celltype != "Unknown") %>%
  group_by(celltype, sample, condition) %>%
  summarise(score = mean(Calcium_Score1), .groups = "drop") %>%
  group_by(celltype) %>%
  summarise(delta = mean(score[condition == "CP"]) - mean(score[condition == "Normal"]), .groups = "drop")
cat(sprintf("Downsampled named cell types CP > Ctl: %d/%d (sign test p = %.4f)\n",
            sum(ds_ct$delta > 0), nrow(ds_ct), binom.test(sum(ds_ct$delta > 0), nrow(ds_ct), 0.5)$p.value))

# 1,000 expression-matched random gene sets (save FULL 1,000 vector!)
set.seed(42)
norm_mat <- GetAssayData(cp, assay = "RNA", layer = "data")
inflam_genes <- intersect(c("IL1B", "TNF", "CXCL8", "CXCL2", "CXCL3", "CCL3", "CCL4", "PTGS2", "NFKBIA", "NR4A1", "S100A8", "S100A9", "IL6", "CCL2"), rownames(cp))
cp <- AddModuleScore(cp, features = list(inflam_genes), name = "Inflam_Score")
obs_r <- cor(cp$Calcium_Score1, cp$Inflam_Score1, method = "spearman")

gene_means <- Matrix::rowMeans(norm_mat)
bins <- cut(gene_means, breaks = quantile(gene_means, probs = seq(0, 1, length.out = 25)), include.lowest = TRUE)
names(bins) <- names(gene_means)
ca_bins <- bins[genes_found]
pool_by_bin <- split(setdiff(names(gene_means), genes_found), bins[setdiff(names(gene_means), genes_found)])

inflam_rank <- rank(cp$Inflam_Score1)
null_r <- numeric(1000)
for (b_i in seq_len(1000)) {
  rand_genes <- unlist(lapply(ca_bins, function(bn) sample(pool_by_bin[[as.character(bn)]], 1)))
  sc_vec <- Matrix::colMeans(norm_mat[rand_genes, , drop = FALSE])
  null_r[b_i] <- cor(rank(sc_vec), inflam_rank)
}
emp_p <- (sum(null_r >= obs_r) + 1) / (length(null_r) + 1)
write.csv(data.frame(iter = 1:1000, spearman_r = null_r),
          file.path(out_dir, "E_random_geneset_1000_full_null.csv"), row.names = FALSE)
null_sum <- data.frame(
  obs_spearman_r = obs_r,
  null_mean = mean(null_r),
  null_q95 = as.numeric(quantile(null_r, 0.95)),
  null_max = max(null_r),
  n_valid = length(null_r),
  empirical_p = emp_p
)
write.csv(null_sum, file.path(out_dir, "E_random_geneset_1000_summary_repro.csv"), row.names = FALSE)
cat("\n1,000 expression-matched random gene sets:\n")
print(null_sum, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info_scrna.txt"))
cat("\n=== 01b_repro_mono_and_robustness.R COMPLETED ===\n")
