# ==============================================================================
# 04_upgrade_figs_and_supptables.R
# 1. 重绘升级 Fig 4D (全量 32,005 细胞 CellChat v2)
# 2. 计算供者级 (n=12) 1,000 次表达匹配随机基因集完整零分布，并重绘升级 Fig S1B (真直方图)
# 3. 整理出版级 Supplementary Tables S1–S6 (repro_v4/supplementary/)
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(data.table)
})

set.seed(42)

base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
orig_proj <- file.path(base_proj, "迁移数据/calcium_pancreatitis_project_20261226/calcium_pancreatitis_project")
res_dir   <- file.path(base_proj, "repro_v4/results")
fig_dir   <- file.path(base_proj, "repro_v4/figures")
sup_dir   <- file.path(base_proj, "repro_v4/supplementary")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(sup_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(orig_proj, "calcium_config.R"))
source(file.path(orig_proj, "manuscript/palettes_topjournal.R"))

# ==============================================================================
# PART 1: 升级 Fig 4D — 全量 32,005 细胞 CellChat v2 单核细胞输出信号发散条形图
# ==============================================================================
cat("=== [1/3] Generating upgraded Figure 4D (Full 32,005-cell CellChat v2) ===\n")
cc_tab <- read.csv(file.path(res_dir, "cellchat_full/I2_cellchat_full_monocyte_signaling.csv"),
                   stringsAsFactors = FALSE)
cc_nonzero <- cc_tab[abs(cc_tab$delta_out) > 1e-4, ]
top_up   <- head(cc_nonzero[cc_nonzero$delta_out > 0, ], 8)
top_down <- tail(cc_nonzero[cc_nonzero$delta_out < 0, ], 8)
plot_cc  <- rbind(top_up, top_down)
plot_cc$direction <- ifelse(plot_cc$delta_out > 0, "Up", "Down")
plot_cc$pathway   <- factor(plot_cc$pathway, levels = plot_cc$pathway[order(plot_cc$delta_out)])

p_4d <- ggplot(plot_cc, aes(x = pathway, y = delta_out, fill = direction)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 0, color = "#333333", linewidth = 0.45) +
  coord_flip() +
  scale_fill_manual(values = c(Up = unname(COL_DIR["Up"]), Down = unname(COL_DIR["Down"])),
                    labels = c(Up = "Higher in CP", Down = "Higher in Control"),
                    name = NULL) +
  labs(
    title = "Monocyte Outgoing Signaling Shift (Full Dataset, CellChat v2)",
    subtitle = "32,005 cells (CP: 27,385 vs Control: 4,620) | Top altered pathways",
    x = NULL,
    y = expression(Delta~"Outgoing Signaling Strength (CP - Control)")
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 9, color = "#555555"),
    legend.position = "top",
    axis.text.y = element_text(size = 9.5, color = "#222222"),
    panel.grid.major.x = element_line(color = "#EEEEEE", linewidth = 0.35)
  )

ggsave(file.path(fig_dir, "Figure4D_CellChat_Full.pdf"), p_4d, width = 6.2, height = 5.0, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure4D_CellChat_Full.png"), p_4d, width = 6.2, height = 5.0, dpi = 600)
cat("Saved Figure4D_CellChat_Full.pdf/.png\n")

# ==============================================================================
# PART 2: 供者级 (n=12) 1,000 次随机基因集零分布 + 升级 Fig S1B 真直方图
# ==============================================================================
cat("\n=== [2/3] Computing donor-level (n=12) 1,000-set null & upgraded Fig S1B ===\n")
cp <- readRDS(file.path(res_dir, "GSE165045_seurat_v4.rds"))
norm_mat <- GetAssayData(cp, assay = "RNA", layer = "data")
genes_found <- rownames(cp)[tolower(rownames(cp)) %in% tolower(CALCIUM_GENES)]
samples_u <- sort(unique(cp$sample))

# Donor-level mean expression matrix (genes x 12 donors)
donor_mat <- sapply(samples_u, function(s) Matrix::rowMeans(norm_mat[, cp$sample == s, drop = FALSE]))

# Composite inflammatory score per donor
inflam_genes <- intersect(c("IL1B", "TNF", "CXCL8", "CXCL2", "CXCL3", "CCL3", "CCL4", "PTGS2", "NFKBIA", "NR4A1"), rownames(donor_mat))
inflam_donor <- colMeans(donor_mat[inflam_genes, , drop = FALSE])

# Observed donor-level calcium score (from AddModuleScore mean per donor)
k1 <- read.csv(file.path(res_dir, "K1_sample_level_repro.csv"), stringsAsFactors = FALSE)
ca_donor <- k1$score[match(samples_u, k1$sample)]
obs_r_donor <- suppressWarnings(cor(ca_donor, inflam_donor, method = "spearman"))

# Expression-matched 24-bin sampling (1,000 sets of 31 genes)
set.seed(42)
gene_means <- Matrix::rowMeans(norm_mat)
bins <- cut(gene_means, breaks = quantile(gene_means, probs = seq(0, 1, length.out = 25)), include.lowest = TRUE)
names(bins) <- names(gene_means)
ca_bins <- bins[genes_found]
pool_by_bin <- split(setdiff(names(gene_means), genes_found), bins[setdiff(names(gene_means), genes_found)])

# Subtract global donor mean (analogous to AddModuleScore control centering)
donor_global_mean <- colMeans(donor_mat)
null_r_donor <- numeric(1000)
for (i in seq_len(1000)) {
  rg <- unlist(lapply(ca_bins, function(bn) sample(pool_by_bin[[as.character(bn)]], 1)))
  sc_d <- colMeans(donor_mat[rg, , drop = FALSE]) - donor_global_mean
  null_r_donor[i] <- suppressWarnings(cor(sc_d, inflam_donor, method = "spearman"))
}
emp_p_donor <- (sum(null_r_donor >= obs_r_donor) + 1) / (length(null_r_donor) + 1)
q95_donor   <- as.numeric(quantile(null_r_donor, 0.95))
mean_donor  <- mean(null_r_donor)
max_donor   <- max(null_r_donor)

write.csv(data.frame(iter = 1:1000, spearman_r = null_r_donor),
          file.path(res_dir, "E_random_geneset_1000_donor_full_null.csv"), row.names = FALSE)
donor_null_sum <- data.frame(
  level = "donor_n12",
  obs_spearman_r = obs_r_donor,
  null_mean = mean_donor,
  null_q95 = q95_donor,
  null_max = max_donor,
  n_valid = length(null_r_donor),
  empirical_p = emp_p_donor
)
write.csv(donor_null_sum, file.path(res_dir, "E_random_geneset_1000_donor_summary.csv"), row.names = FALSE)
print(donor_null_sum, row.names = FALSE)

# Plot upgraded Fig S1B (true histogram of 1,000 expression-matched random sets)
df_null <- data.frame(r = null_r_donor)
p_s1b <- ggplot(df_null, aes(x = r)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "#C5D6E9", color = "#FFFFFF", alpha = 0.9) +
  geom_density(color = "#3484C0", linewidth = 0.9) +
  geom_vline(xintercept = mean_donor, linetype = "dotted", color = "#555555", linewidth = 0.7) +
  geom_vline(xintercept = q95_donor, linetype = "dashed", color = "#E9B539", linewidth = 0.85) +
  geom_vline(xintercept = obs_r_donor, linetype = "solid", color = "#E55E5E", linewidth = 1.0) +
  annotate("text", x = obs_r_donor - 0.03, y = 1.12, hjust = 1,
           label = sprintf("Observed Ca2+ signature\nr = %.3f (emp. p = %.3f)", obs_r_donor, emp_p_donor),
           color = "#E55E5E", size = 3.2, fontface = "bold") +
  annotate("text", x = q95_donor + 0.03, y = 0.92, hjust = 0,
           label = sprintf("95th pct\n= %.3f", q95_donor),
           color = "#B8860B", size = 3.1, fontface = "bold") +
  annotate("text", x = mean_donor - 0.03, y = 1.16, hjust = 1,
           label = sprintf("Null mean = %.3f", mean_donor),
           color = "#555555", size = 2.9) +
  coord_cartesian(xlim = c(-1.0, 1.12)) +
  labs(
    title = "Expression-Matched Random Gene Set Control (1,000 Permutations)",
    subtitle = "Donor-level Spearman correlation with inflammatory score (n = 12 donors)",
    x = "Spearman r (Signature Score vs. Inflammatory Score)",
    y = "Density"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9, color = "#555555")
  )

ggsave(file.path(fig_dir, "FigureS1B_RandomGeneSet_Histogram.pdf"), p_s1b, width = 6.2, height = 4.5, device = cairo_pdf)
ggsave(file.path(fig_dir, "FigureS1B_RandomGeneSet_Histogram.png"), p_s1b, width = 6.2, height = 4.5, dpi = 600)
cat("Saved FigureS1B_RandomGeneSet_Histogram.pdf/.png\n")

# ==============================================================================
# PART 3: 整理出版级 Supplementary Tables S1–S6
# ==============================================================================
cat("\n=== [3/3] Compiling Supplementary Tables S1–S6 ===\n")

# Table S1: 31 calcium genes + monocyte DESeq2 + GSE326582 status
mono_deg <- read.csv(file.path(res_dir, "K7_monocyte_DESeq2_repro.csv"), stringsAsFactors = FALSE)
ext_deg  <- read.csv(file.path(res_dir, "F_GSE326582_repro_genes.csv"), stringsAsFactors = FALSE)
cat_map <- c(
  STIM1="SOCE", STIM2="SOCE", ORAI1="SOCE", ORAI2="SOCE", ORAI3="SOCE", SARAF="SOCE",
  ITPR1="IP3 Receptor", ITPR2="IP3 Receptor", ITPR3="IP3 Receptor",
  RYR1="Ryanodine Receptor", RYR2="Ryanodine Receptor", RYR3="Ryanodine Receptor",
  ATP2A1="SERCA Pump", ATP2A2="SERCA Pump", ATP2A3="SERCA Pump",
  TRPV1="TRPV Channel", TRPV2="TRPV Channel", TRPV3="TRPV Channel", TRPV4="TRPV Channel", TRPV5="TRPV Channel", TRPV6="TRPV Channel",
  TRPC1="TRPC Channel", TRPC3="TRPC Channel", TRPC4="TRPC Channel", TRPC6="TRPC Channel",
  MCU="Mitochondrial Ca2+", ATP2C2="Secretory Ca2+ Pump",
  S100A8="Ca2+-Binding", S100A9="Ca2+-Binding", NINJ1="Ca2+-Associated", PFKFB3="Ca2+-Associated"
)
g_upper <- toupper(CALCIUM_GENES)
t_s1 <- data.frame(
  Gene = g_upper,
  Category = unname(cat_map[g_upper]),
  Detected_GSE165045 = g_upper %in% rownames(cp),
  Monocyte_PB_log2FC = round(mono_deg$log2FoldChange[match(g_upper, mono_deg$gene)], 4),
  Monocyte_PB_padj   = signif(mono_deg$padj[match(g_upper, mono_deg$gene)], 4),
  External_GSE326582_logFC = round(ext_deg$logFC[match(g_upper, ext_deg$gene)], 4),
  External_GSE326582_adjP  = signif(ext_deg$adj.P.Val[match(g_upper, ext_deg$gene)], 4),
  stringsAsFactors = FALSE
)
write.csv(t_s1, file.path(sup_dir, "Table_S1_Calcium_31_Genes.csv"), row.names = FALSE)

# Table S2: 12 donors clinical metadata + scores + depth + myeloid fraction
ph_full <- read.csv(file.path(res_dir, "GSE165045_phenotype_full.csv"), check.names = FALSE, stringsAsFactors = FALSE)
ph_sc   <- ph_full[grepl("scRNA-seq", ph_full$title), ]
ph_sc$sample <- sub("^([A-Za-z0-9]+),.*", "\\1", ph_sc$title)
age_col <- grep("^age:", names(ph_sc), value = TRUE)[1]
sex_col <- grep("^gender:", names(ph_sc), value = TRUE)[1]
mut_col <- grep("^genetic mutations:", names(ph_sc), value = TRUE)[1]
k4 <- read.csv(file.path(res_dir, "K4_monocyte_donor_repro.csv"), stringsAsFactors = FALSE)
myel <- read.csv(file.path(res_dir, "B_myeloid_proportion_repro.csv"), stringsAsFactors = FALSE)

t_s2 <- k1 %>%
  mutate(
    Age = if (!is.na(age_col)) ph_sc[[age_col]][match(sample, ph_sc$sample)] else NA,
    Sex = if (!is.na(sex_col)) ph_sc[[sex_col]][match(sample, ph_sc$sample)] else NA,
    Genetic_Mutations = if (!is.na(mut_col)) ph_sc[[mut_col]][match(sample, ph_sc$sample)] else NA,
    Monocyte_Score = round(k4$score[match(sample, k4$sample)], 4),
    Monocyte_nCells = k4$n_cell[match(sample, k4$sample)],
    Myeloid_Fraction = round(myel$myeloid_prop[match(sample, myel$sample)], 4),
    Whole_Immune_Score = round(score, 4)
  ) %>%
  select(sample, condition, subtype, Age, Sex, Genetic_Mutations, n_cell, median_umi, Whole_Immune_Score, Monocyte_Score, Monocyte_nCells, Myeloid_Fraction)
write.csv(t_s2, file.path(sup_dir, "Table_S2_Donor_Clinical_and_Scores.csv"), row.names = FALSE)

# Table S3: Cell-type stratified scores
t_s3 <- read.csv(file.path(res_dir, "K3_celltype_delta_repro.csv"), stringsAsFactors = FALSE)
t_s3$included_in_sign_test <- t_s3$celltype != "Unknown"
write.csv(t_s3, file.path(sup_dir, "Table_S3_CellType_Stratified_Scores.csv"), row.names = FALSE)

# Table S4: Monocyte pseudobulk significant DEGs & KEGG GSEA
write.csv(mono_deg[!is.na(mono_deg$padj) & mono_deg$padj < 0.05, ],
          file.path(sup_dir, "Table_S4A_Monocyte_Pseudobulk_DEGs_padj05.csv"), row.names = FALSE)
file.copy(file.path(res_dir, "I_monocyte_GSEA_KEGG_repro.csv"),
          file.path(sup_dir, "Table_S4B_Monocyte_KEGG_GSEA.csv"), overwrite = TRUE)

# Table S5: Full 32,005-cell CellChat v2 monocyte signaling
file.copy(file.path(res_dir, "cellchat_full/I2_cellchat_full_monocyte_signaling.csv"),
          file.path(sup_dir, "Table_S5_CellChat_v2_Full_Monocyte_Signaling.csv"), overwrite = TRUE)

# Table S6: External GSE326582 cohort
file.copy(file.path(res_dir, "F_GSE326582_repro_scores.csv"),
          file.path(sup_dir, "Table_S6A_GSE326582_Sample_Scores.csv"), overwrite = TRUE)
file.copy(file.path(res_dir, "F_GSE326582_repro_genes.csv"),
          file.path(sup_dir, "Table_S6B_GSE326582_Calcium_Genes_limma.csv"), overwrite = TRUE)

cat("All Supplementary Tables S1–S6 written to repro_v4/supplementary/\n")
cat("=== 04_upgrade_figs_and_supptables.R COMPLETED ===\n")
