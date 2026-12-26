# ==============================================================================
# 05_build_composite_figs.R
# 构建出版级完整组合图:
#   - Figure4_v4.pdf/.png  (4A 火山图 + 4B Wald-stat KEGG GSEA + 4C 配体精确p + 4D 全量CellChat v2)
#   - FigureS1_v4.pdf/.png (S1A 2000-UMI下采样精确p + S1B 1,000次置换真直方图)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(dplyr)
  library(tidyr)
})

base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
orig_proj <- file.path(base_proj, "迁移数据/calcium_pancreatitis_project_20261226/calcium_pancreatitis_project")
res_dir   <- file.path(base_proj, "repro_v4/results")
fig_dir   <- file.path(base_proj, "repro_v4/figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(orig_proj, "manuscript/palettes_topjournal.R"))

# ------------------------------------------------------------------------------
# FIGURE 4 (A-D)
# ------------------------------------------------------------------------------
# 4A: Volcano
deg <- read.csv(file.path(res_dir, "K7_monocyte_DESeq2_repro.csv"), stringsAsFactors = FALSE)
deg <- deg[!is.na(deg$padj) & !is.na(deg$log2FoldChange), ]
deg$neglog10p <- -log10(pmax(deg$padj, 1e-40))
deg$dir <- ifelse(deg$padj < 0.05 & deg$log2FoldChange > 0, "Up",
           ifelse(deg$padj < 0.05 & deg$log2FoldChange < 0, "Down", "NS"))
n_up   <- sum(deg$dir == "Up")
n_down <- sum(deg$dir == "Down")
lbl_genes <- c("NR4A1", "G0S2", "PTGS2", "NR4A2", "GCH1", "MXD1", "PDE4B", "SIK1B", "CXCL8", "CXCL2", "CXCL3", "IL1B")
deg_lbl <- deg[deg$gene %in% lbl_genes, ]

p4a <- ggplot(deg, aes(x = log2FoldChange, y = neglog10p, color = dir)) +
  geom_point(size = 0.65, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_text_repel(data = deg_lbl, aes(label = gene), color = "#111111",
                  size = 2.8, max.overlaps = 20, box.padding = 0.35, segment.color = "#666666", segment.size = 0.25) +
  scale_color_manual(
    values = c(Up = unname(COL_DIR["Up"]), Down = unname(COL_DIR["Down"]), NS = unname(COL_DIR["NS"])),
    breaks = c("Up", "Down", "NS"),
    labels = c(sprintf("Up (%s)", format(n_up, big.mark=",")),
               sprintf("Down (%s)", format(n_down, big.mark=",")), "NS"),
    name = NULL
  ) +
  labs(title = sprintf("Monocyte pseudobulk: %s genes at padj < 0.05", format(n_up + n_down, big.mark=",")),
       x = expression(log[2]~"fold change (CP / Control)"),
       y = expression(-log[10]~"(adjusted "*italic(p)*")")) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(size = 10.5, face = "bold"),
        legend.position = c(0.82, 0.22),
        legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
        legend.text = element_text(size = 8.5))

# 4B: KEGG GSEA (Wald stat-ranked)
gsea <- read.csv(file.path(res_dir, "I_monocyte_GSEA_KEGG_repro.csv"), stringsAsFactors = FALSE)
key_ids <- c("hsa04060", "hsa04064", "hsa04657", "hsa04668", "hsa04062", "hsa04620", "hsa04621", "hsa04020")
g_sub <- gsea[gsea$ID %in% key_ids, ]
g_sub$sig <- ifelse(g_sub$p.adjust < 0.05, "padj < 0.05", "padj >= 0.05")
g_sub$Description <- factor(g_sub$Description, levels = g_sub$Description[order(g_sub$NES)])

p4b <- ggplot(g_sub, aes(x = Description, y = NES, fill = sig)) +
  geom_col(width = 0.72) +
  coord_flip() +
  scale_fill_manual(values = c("padj < 0.05" = unname(COL_DIR["Up"]), "padj >= 0.05" = "#BFC7CF"), name = NULL) +
  labs(title = "Inflammatory & calcium pathways enriched",
       x = NULL, y = "NES (KEGG GSEA, Wald stat-ranked)") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(size = 10.5, face = "bold"),
        legend.position = c(0.80, 0.16),
        legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
        axis.text.y = element_text(size = 9))

# 4C: Donor-level chemokine/cytokine ligands (exact p = 0.0091)
lig_wide <- read.csv(file.path(res_dir, "K8_monocyte_ligand_donor_repro.csv"), check.names = FALSE, stringsAsFactors = FALSE)
k1 <- read.csv(file.path(res_dir, "K1_sample_level_repro.csv"), stringsAsFactors = FALSE)
lig_long <- lig_wide %>%
  filter(gene %in% c("CXCL8", "CXCL2", "CXCL3", "IL1B")) %>%
  pivot_longer(-gene, names_to = "sample", values_to = "expr") %>%
  left_join(k1[, c("sample", "condition")], by = "sample") %>%
  mutate(
    gene = factor(gene, levels = c("CXCL8", "CXCL2", "CXCL3", "IL1B")),
    cond_lbl = factor(ifelse(condition == "Normal", "Control", "CP"), levels = c("Control", "CP"))
  )

p4c <- ggplot(lig_long, aes(x = cond_lbl, y = expr, fill = cond_lbl)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.45) +
  geom_jitter(width = 0.12, size = 1.6, shape = 21, fill = "white", color = "#222222", stroke = 0.6) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(Control = unname(COL_COND["Control"]), CP = unname(COL_COND["CP"]))) +
  labs(title = "Chemokine/cytokine ligands elevated (all exact p = 0.0091)",
       x = NULL, y = "Mean expression (log-norm)") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(size = 10.5, face = "bold"),
        legend.position = "none",
        strip.background = element_rect(fill = "#F5F5F5", color = "#333333", linewidth = 0.5),
        strip.text = element_text(face = "bold", size = 9),
        axis.text.x = element_text(size = 8.5))

# 4D: Full 32,005-cell CellChat v2 diverging bar plot
cc_tab <- read.csv(file.path(res_dir, "cellchat_full/I2_cellchat_full_monocyte_signaling.csv"), stringsAsFactors = FALSE)
cc_nz  <- cc_tab[abs(cc_tab$delta_out) > 1e-4, ]
plot_cc <- rbind(head(cc_nz[cc_nz$delta_out > 0, ], 8), tail(cc_nz[cc_nz$delta_out < 0, ], 8))
plot_cc$dir <- ifelse(plot_cc$delta_out > 0, "Up", "Down")
plot_cc$pathway <- factor(plot_cc$pathway, levels = plot_cc$pathway[order(plot_cc$delta_out)])

p4d <- ggplot(plot_cc, aes(x = pathway, y = delta_out, fill = dir)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 0, color = "#333333", linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c(Up = unname(COL_DIR["Up"]), Down = unname(COL_DIR["Down"]))) +
  labs(title = "Redistributed communication (full dataset, n = 32,005)",
       x = NULL, y = expression(Delta~"monocyte outgoing signaling (CP - Control)")) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(size = 10.5, face = "bold"),
        legend.position = "none",
        axis.text.y = element_text(size = 8.8))

fig4 <- (p4a | p4b) / (p4c | p4d) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Figure4_v4.pdf"), fig4, width = 12.2, height = 10.0, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure4_v4.png"), fig4, width = 12.2, height = 10.0, dpi = 600)
cat("Saved Figure4_v4.pdf/.png\n")

# ------------------------------------------------------------------------------
# FIGURE S1 (A-B)
# ------------------------------------------------------------------------------
ds <- read.csv(file.path(res_dir, "A_downsampling_2000umi_repro.csv"), stringsAsFactors = FALSE)
ds$label_x <- factor(
  c("Idiopathic vs Control", "Hereditary vs Control", "All CP vs Control"),
  levels = c("Idiopathic vs Control", "Hereditary vs Control", "All CP vs Control")
)
ds$txt <- sprintf("\u0394 = %+.4f\nexact p = %.3f", ds$delta, ds$wilcox_p_exact)
ds$vjust_txt <- ifelse(ds$delta >= 0, -0.25, 1.25)

ps1a <- ggplot(ds, aes(x = label_x, y = delta, fill = label_x)) +
  geom_col(width = 0.56) +
  geom_hline(yintercept = 0, color = "#333333", linewidth = 0.45) +
  geom_text(aes(label = txt, vjust = vjust_txt), size = 3.2) +
  scale_fill_manual(values = c("Idiopathic vs Control" = unname(COL_SUB["Idio"]),
                               "Hereditary vs Control" = unname(COL_SUB["Her"]),
                               "All CP vs Control"     = "#6C7A89")) +
  coord_cartesian(ylim = c(-0.018, 0.056)) +
  labs(title = "Depth normalization preserves the effect",
       x = NULL, y = expression(Delta~"calcium score (2,000-UMI downsampled)")) +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(size = 11, face = "bold"),
        legend.position = "none")

null_df  <- read.csv(file.path(res_dir, "E_random_geneset_1000_donor_full_null.csv"))
null_sum <- read.csv(file.path(res_dir, "E_random_geneset_1000_donor_summary.csv"))

ps1b <- ggplot(null_df, aes(x = spearman_r)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "#C5D6E9", color = "#FFFFFF", alpha = 0.9) +
  geom_density(color = "#3484C0", linewidth = 0.85) +
  geom_vline(xintercept = null_sum$null_mean, linetype = "dotted", color = "#555555", linewidth = 0.65) +
  geom_vline(xintercept = null_sum$null_q95,  linetype = "dashed", color = "#E9B539", linewidth = 0.85) +
  geom_vline(xintercept = null_sum$obs_spearman_r, linetype = "solid", color = "#E55E5E", linewidth = 0.95) +
  annotate("text", x = null_sum$obs_spearman_r - 0.04, y = 1.12, hjust = 1,
           label = sprintf("Observed Ca2+ signature\nr = %.3f (emp. p = %.3f)",
                           null_sum$obs_spearman_r, null_sum$empirical_p),
           color = "#E55E5E", size = 3.0, fontface = "bold") +
  annotate("text", x = null_sum$null_q95 + 0.04, y = 0.90, hjust = 0,
           label = sprintf("95th pct\n= %.3f", null_sum$null_q95),
           color = "#B8860B", size = 2.9, fontface = "bold") +
  annotate("text", x = null_sum$null_mean - 0.04, y = 1.16, hjust = 1,
           label = sprintf("Null mean = %.3f", null_sum$null_mean),
           color = "#555555", size = 2.8) +
  coord_cartesian(xlim = c(-1.0, 1.12)) +
  labs(title = "1,000 expression-matched random gene sets",
       subtitle = "Donor-level Spearman r with inflammatory score (n = 12)",
       x = "Spearman r (signature vs. inflammatory score)", y = "Density") +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 9, color = "#555555"))

figs1 <- (ps1a | ps1b) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "FigureS1_v4.pdf"), figs1, width = 12.2, height = 5.0, device = cairo_pdf)
ggsave(file.path(fig_dir, "FigureS1_v4.png"), figs1, width = 12.2, height = 5.0, dpi = 600)
cat("Saved FigureS1_v4.pdf/.png\n")
