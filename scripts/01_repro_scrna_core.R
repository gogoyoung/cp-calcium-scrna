# ==============================================================================
# 01_repro_scrna_core.R — GSE165045 单细胞全链路复现与统计校准 (repro_v4)
# 遵守:
#   - set.seed(42) 全程固定
#   - 禁用 HPCA 静默回退（必须 MonacoImmuneData）
#   - BL10/BL12 无 ADT → 整体移除 ADT 层
#   - 样本级 pseudobulk 统计，同时输出 exact=TRUE 与 exact=FALSE Wilcoxon 及标准 pooled-SD Cohen's d
#   - 完整保留 1,000 次随机基因集零分布数组（用于升级 Fig S1B）
#   - 所有输出写入 repro_v4/results/，不覆盖原 results/
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
  library(harmony)
  library(DESeq2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(GEOquery)
  library(data.table)
  library(dplyr)
  library(Matrix)
})

set.seed(42)
options(timeout = 600)

# ---- 路径配置（相对/可配置） ----
base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
raw_dir   <- file.path(base_proj, "原始数据/GSE165045")
orig_proj <- file.path(base_proj, "迁移数据/calcium_pancreatitis_project_20261226/calcium_pancreatitis_project")
out_dir   <- file.path(base_proj, "repro_v4/results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(orig_proj, "calcium_config.R"))
stopifnot(length(CALCIUM_GENES) == 31)

# ---- 辅助函数：标准 pooled-SD Cohen's d + 精确/近似 Wilcoxon + Welch t ----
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
# 1. 读取 12 个 10x h5（逐样本检查 ADT，仅全有才保留）
# ==============================================================================
cat("\n=== [1/7] Reading 12 10x h5 files ===\n")
h5_files <- list.files(file.path(raw_dir, "supplementary"),
                       pattern = "_filtered_feature_bc_matrix\\.h5$",
                       full.names = TRUE)
ord <- as.numeric(sub(".*BL(\\d+)_.*", "\\1", basename(h5_files)))
h5_files <- h5_files[order(ord)]
stopifnot(length(h5_files) == 12)

seurat_list <- list()
n_adt <- 0
for (f in h5_files) {
  sid <- sub("GSE165045_(.+)_filtered_feature_bc_matrix\\.h5", "\\1", basename(f))
  x <- suppressWarnings(Read10X_h5(f))
  if (is.list(x)) {
    ge  <- if ("Gene Expression" %in% names(x)) x[["Gene Expression"]] else x[[1]]
    adt <- if ("Antibody Capture" %in% names(x)) x[["Antibody Capture"]] else NULL
  } else {
    ge <- x; adt <- NULL
  }
  if (!is.null(adt)) n_adt <- n_adt + 1
  colnames(ge) <- paste0(sid, "_", colnames(ge))
  obj <- CreateSeuratObject(counts = ge, project = sid, min.cells = 3, min.features = 200)
  seurat_list[[sid]] <- obj
}
cat(sprintf("Loaded 12 samples. Samples with ADT: %d/12 -> ADT omitted for modality consistency.\n", n_adt))

cp <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = NULL)
cp <- JoinLayers(cp)
DefaultAssay(cp) <- "RNA"
cat(sprintf("Merged raw: %d cells x %d genes\n", ncol(cp), nrow(cp)))

# QC
cp[["percent.mt"]] <- PercentageFeatureSet(cp, pattern = "^MT-")
n_before <- ncol(cp)
cp <- subset(cp, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
cat(sprintf("Post-QC: %d cells (removed %d, %.2f%%)\n",
            ncol(cp), n_before - ncol(cp), 100 * (n_before - ncol(cp)) / n_before))

# ==============================================================================
# 2. 解析 Series Matrix 表型并显式断言对齐（F2 铁律）
# ==============================================================================
cat("\n=== [2/7] Parsing phenotype from local series_matrix.txt.gz ===\n")
sm_file <- file.path(raw_dir, "matrix/GSE165045_series_matrix.txt.gz")
gse <- getGEO(filename = sm_file, getGPL = FALSE)
ph <- pData(gse)
write.csv(ph, file.path(out_dir, "GSE165045_phenotype_full.csv"))

ph_sc <- ph[grepl("scRNA-seq", ph$title), ]
ph_sc$sample <- sub("^([A-Za-z0-9]+),.*", "\\1", ph_sc$title)
dis_col <- grep("disease", names(ph_sc), value = TRUE)[1]
ph_sc$condition <- ifelse(grepl("pancreatitis", ph_sc[[dis_col]], ignore.case = TRUE), "CP", "Normal")
ph_sc$subtype   <- ifelse(grepl("Hereditary", ph_sc[[dis_col]], ignore.case = TRUE), "Her",
                   ifelse(grepl("Idiopathic", ph_sc[[dis_col]], ignore.case = TRUE), "Idio", "Ctl"))

cp$sample <- sub("^(BL[0-9]+)_.*", "\\1", colnames(cp))
stopifnot(setequal(unique(cp$sample), ph_sc$sample))
idx <- match(cp$sample, ph_sc$sample)
stopifnot(!any(is.na(idx)))
cp$condition <- ph_sc$condition[idx]
cp$subtype   <- ph_sc$subtype[idx]
cat("Sample-group table:\n")
print(table(cp$sample, cp$subtype))

# ==============================================================================
# 3. 标准化 + Harmony + UMAP + 严格 Monaco 注释（禁用 HPCA 回退）
# ==============================================================================
cat("\n=== [3/7] Normalize, Harmony, Clustering, Monaco Annotation ===\n")
set.seed(42)
cp <- NormalizeData(cp, verbose = FALSE)
cp <- FindVariableFeatures(cp, nfeatures = 2000, verbose = FALSE)
cp <- ScaleData(cp, verbose = FALSE)
cp <- RunPCA(cp, npcs = 30, verbose = FALSE)
set.seed(42)
cp <- harmony::RunHarmony(cp, group.by.vars = "orig.ident", verbose = FALSE)
set.seed(42)
cp <- FindNeighbors(cp, reduction = "harmony", dims = 1:20, verbose = FALSE)
cp <- FindClusters(cp, resolution = 0.5, verbose = FALSE)
cp <- RunUMAP(cp, reduction = "harmony", dims = 1:20, verbose = FALSE)
cat(sprintf("Clusters (res=0.5): %d\n", length(levels(cp$seurat_clusters))))

saveRDS(cp, file.path(out_dir, "checkpoint_before_annotation_v4.rds"))

# 严格使用 MonacoImmuneData（若失败直接报错，禁止回退 HPCA）
ref <- celldex::MonacoImmuneData()
sce <- as.SingleCellExperiment(cp)
pred <- SingleR(test = sce, ref = ref, labels = ref$label.main)
cp$celltype <- pred$pruned.labels
cp$celltype[is.na(cp$celltype)] <- "Unknown"
cat("Monaco celltype counts:\n")
print(sort(table(cp$celltype), decreasing = TRUE))

# ==============================================================================
# 4. 31 钙基因模块评分 + 完整对象存盘（修复 F16）
# ==============================================================================
cat("\n=== [4/7] Calcium Module Scoring (31 genes) ===\n")
rn <- rownames(cp)
genes_found <- rn[tolower(rn) %in% tolower(CALCIUM_GENES)]
cat(sprintf("Calcium genes matched: %d/%d\n", length(genes_found), length(CALCIUM_GENES)))
stopifnot(length(genes_found) == 31)

set.seed(42)
cp <- AddModuleScore(cp, features = list(genes_found), name = "Calcium_Score")
saveRDS(cp, file.path(out_dir, "GSE165045_seurat_v4.rds"))
cat("Saved complete Seurat object with Calcium_Score1.\n")

# ==============================================================================
# 5. 样本级统计、9/9 细胞类型分层、单核细胞梯度
# ==============================================================================
cat("\n=== [5/7] Sample-level & Cell-type Stratified Statistics ===\n")
md <- cp@meta.data

k1 <- md %>%
  group_by(sample, condition, subtype) %>%
  summarise(
    score = mean(Calcium_Score1),
    n_cell = n(),
    median_umi = median(nCount_RNA),
    mean_umi = mean(nCount_RNA),
    .groups = "drop"
  ) %>%
  arrange(condition, subtype, sample)
write.csv(k1, file.path(out_dir, "K1_sample_level_repro.csv"), row.names = FALSE)
print(as.data.frame(k1), row.names = FALSE)

stats_tbl <- rbind(
  calc_group_stats(k1$score[k1$condition == "CP"], k1$score[k1$condition == "Normal"], "CP_all_vs_Ctl"),
  calc_group_stats(k1$score[k1$subtype == "Idio"], k1$score[k1$subtype == "Ctl"], "Idio_vs_Ctl"),
  calc_group_stats(k1$score[k1$subtype == "Her"],  k1$score[k1$subtype == "Ctl"], "Her_vs_Ctl"),
  calc_group_stats(k1$score[k1$subtype == "Idio"], k1$score[k1$subtype == "Her"], "Idio_vs_Her")
)
write.csv(stats_tbl, file.path(out_dir, "S1_group_stats_repro.csv"), row.names = FALSE)
cat("\nGroup comparison stats (exact vs approx Wilcoxon + pooled Cohen's d):\n")
print(stats_tbl, row.names = FALSE)

# 细胞比例与髓系占比
k5 <- md %>%
  group_by(sample, condition, subtype, celltype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()
write.csv(k5, file.path(out_dir, "K5_celltype_proportion_repro.csv"), row.names = FALSE)

myeloid_types <- c("Monocytes", "Dendritic cells", "Basophils")
myel <- k5 %>%
  group_by(sample, condition) %>%
  summarise(myeloid_prop = sum(prop[celltype %in% myeloid_types]), .groups = "drop")
write.csv(myel, file.path(out_dir, "B_myeloid_proportion_repro.csv"), row.names = FALSE)
cat(sprintf("\nMyeloid fraction: Ctl=%.1f%% vs CP=%.1f%% | exact p=%.4f, approx p=%.4f\n",
            100 * mean(myel$myeloid_prop[myel$condition == "Normal"]),
            100 * mean(myel$myeloid_prop[myel$condition == "CP"]),
            wilcox.test(myel$myeloid_prop[myel$condition == "CP"], myel$myeloid_prop[myel$condition == "Normal"], exact = TRUE)$p.value,
            suppressWarnings(wilcox.test(myel$myeloid_prop[myel$condition == "CP"], myel$myeloid_prop[myel$condition == "Normal"], exact = FALSE)$p.value)))

# 9 个可解析细胞类型内分层（排除 Unknown）
k2 <- md %>%
  group_by(celltype, sample, condition, subtype) %>%
  summarise(score = mean(Calcium_Score1), n_cell = n(), .groups = "drop")
write.csv(k2, file.path(out_dir, "K2_celltype_donor_repro.csv"), row.names = FALSE)

k3_list <- list()
for (ct in sort(unique(k2$celltype))) {
  sub <- k2[k2$celltype == ct, ]
  a <- sub$score[sub$condition == "CP"]; b <- sub$score[sub$condition == "Normal"]
  if (length(a) >= 3 && length(b) >= 2) {
    k3_list[[ct]] <- data.frame(
      celltype = ct,
      cp_mean = mean(a), ctl_mean = mean(b), delta = mean(a) - mean(b),
      n_cp = length(a), n_ctl = length(b),
      wilcox_p_exact = tryCatch(wilcox.test(a, b, exact = TRUE)$p.value, error = function(e) NA_real_),
      wilcox_p_approx = suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value),
      stringsAsFactors = FALSE
    )
  }
}
k3 <- do.call(rbind, k3_list)
k3 <- k3[order(-k3$delta), ]
write.csv(k3, file.path(out_dir, "K3_celltype_delta_repro.csv"), row.names = FALSE)
k3_named <- k3[k3$celltype != "Unknown", ]
n_pos <- sum(k3_named$delta > 0)
cat(sprintf("\nNamed cell types CP > Ctl: %d/%d | two-sided sign test p = %.4f\n",
            n_pos, nrow(k3_named), binom.test(n_pos, nrow(k3_named), p = 0.5)$p.value))

# 单核细胞供者级
k4 <- k2[k2$celltype == "Monocytes", ]
write.csv(k4, file.path(out_dir, "K4_monocyte_donor_repro.csv"), row.names = FALSE)
cat("Monocyte mean by subtype:\n")
print(k4 %>% group_by(subtype) %>% summarise(n = n(), mean_score = mean(score), .groups = "drop"))

# ==============================================================================
# 6. 单核细胞 Pseudobulk DESeq2 + 配体 + KEGG GSEA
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

# 关键配体供者级 log-normalized 均值检验
ligands <- c("CXCL8", "CXCL2", "CXCL3", "IL1B", "CCL3", "CCL4", "SPP1", "MIF", "TNF")
ligands <- intersect(ligands, rownames(mono))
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
print(lig_stats, row.names = FALSE)

# 单核细胞全基因 KEGG GSEA (按 stat 或 log2FC 排序)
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
  ca_row <- dk[dk$ID == "hsa04020", c("ID", "Description", "NES", "pvalue", "p.adjust")]
  cat("\nMonocyte KEGG GSEA hsa04020 (Calcium signaling):\n")
  print(ca_row, row.names = FALSE)
}

# ==============================================================================
# 7. 稳健性：2,000 UMI 统一下采样 + 1,000 次随机基因集完整零分布
# ==============================================================================
cat("\n=== [7/7] Robustness: 2,000 UMI Downsampling & 1,000 Random Gene Sets ===\n")
# 7A. Binomial thinning to 2,000 UMIs (for cells with >= 2000 UMIs, thin; else keep)
set.seed(42)
raw_counts <- GetAssayData(cp, assay = "RNA", layer = "counts")
col_sums <- Matrix::colSums(raw_counts)
p_keep <- pmin(1, 2000 / col_sums)
# Fast vectorized binomial thinning on sparse matrix dgCMatrix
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

# 7B. 1,000 expression-matched random gene sets (保存完整 1,000 个零分布数值！)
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

# Sample 1000 expression-matched 31-gene sets and compute donor/cell Spearman correlation efficiently
# Precompute cell-level inflam rank for speed
inflam_rank <- rank(cp$Inflam_Score1)
null_r <- numeric(1000)
for (b_i in seq_len(1000)) {
  rand_genes <- unlist(lapply(ca_bins, function(bn) sample(pool_by_bin[[as.character(bn)]], 1)))
  sc_vec <- Matrix::colMeans(norm_mat[rand_genes, , drop = FALSE])
  null_r[b_i] <- cor(sc_vec, inflam_rank, method = "pearson") # rank-pearson = spearman on sc_vec? compute exact spearman:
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

# Session info
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info_scrna.txt"))
cat("\n=== 01_repro_scrna_core.R COMPLETED SUCCESSFULLY ===\n")
