# ==============================================================================
# 02_repro_cellchat_full.R — 全量 32,005 细胞 CellChat v2 分析 (repro_v4)
# 输入: repro_v4/results/GSE165045_seurat_v4.rds
# 输出: repro_v4/results/cellchat_full/
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(patchwork)
  library(ggplot2)
})

set.seed(42)
base_proj <- "//ds920plus/home/Antigravity Workarea/钙稳态与胰腺炎"
res_dir   <- file.path(base_proj, "repro_v4/results")
cc_dir    <- file.path(res_dir, "cellchat_full")
dir.create(cc_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(res_dir, "GSE165045_seurat_v4.rds"))
cat(sprintf("Loaded FULL dataset: %d cells x %d genes\n", ncol(obj), nrow(obj)))
print(table(obj$condition))

build_net <- function(o, tag) {
  data.input <- GetAssayData(o, assay = "RNA", layer = "data")
  meta <- data.frame(labels = o$celltype, samples = factor(o$sample), row.names = colnames(o))
  cc <- createCellChat(object = data.input, meta = meta, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", population.size = FALSE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, file.path(cc_dir, sprintf("cellchat_%s_full.rds", tag)))
  cat(sprintf("  [%s] Done: %d pathways | total interactions = %d | total weight = %.4f\n",
              tag, length(cc@netP$pathways), sum(cc@net$count), sum(cc@net$weight)))
  cc
}

cat("\n=== Building FULL CP network ===\n")
cc_cp <- build_net(subset(obj, subset = condition == "CP"), "CP")
cat("\n=== Building FULL Normal network ===\n")
cc_no <- build_net(subset(obj, subset = condition == "Normal"), "Normal")

ccm <- mergeCellChat(list(CP = cc_cp, Normal = cc_no), add.names = c("CP", "Normal"))
saveRDS(ccm, file.path(cc_dir, "cellchat_merged_full.rds"))

# Summary table
sum_df <- data.frame(
  group = c("CP", "Normal"),
  n_cells = c(sum(obj$condition == "CP"), sum(obj$condition == "Normal")),
  n_interactions = c(sum(cc_cp@net$count), sum(cc_no@net$count)),
  total_weight = c(sum(cc_cp@net$weight), sum(cc_no@net$weight)),
  n_pathways = c(length(cc_cp@netP$pathways), length(cc_no@netP$pathways))
)
write.csv(sum_df, file.path(cc_dir, "I2_cellchat_full_summary.csv"), row.names = FALSE)
print(sum_df, row.names = FALSE)

# Monocyte outgoing / incoming signaling delta
extract_mono <- function(cc, tag) {
  pws <- dimnames(cc@netP$prob)[[3]]
  rows <- lapply(pws, function(pw) {
    m <- cc@netP$prob[, , pw, drop = FALSE][, , 1]
    if (!("Monocytes" %in% rownames(m))) return(NULL)
    data.frame(
      group = tag, pathway = pw,
      mono_out = sum(m["Monocytes", ]),
      mono_in  = sum(m[, "Monocytes"]),
      top_target = names(which.max(m["Monocytes", ])),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
R_all <- rbind(extract_mono(cc_cp, "CP"), extract_mono(cc_no, "Normal"))
w <- merge(
  R_all[R_all$group == "CP", c("pathway", "mono_out", "mono_in", "top_target")],
  R_all[R_all$group == "Normal", c("pathway", "mono_out", "mono_in", "top_target")],
  by = "pathway", suffixes = c("_CP", "_Normal"), all = TRUE
)
for (col in c("mono_out_CP", "mono_in_CP", "mono_out_Normal", "mono_in_Normal")) {
  w[[col]][is.na(w[[col]])] <- 0
}
w$delta_out <- w$mono_out_CP - w$mono_out_Normal
w$delta_in  <- w$mono_in_CP - w$mono_in_Normal
w <- w[order(-w$delta_out), ]
write.csv(w, file.path(cc_dir, "I2_cellchat_full_monocyte_signaling.csv"), row.names = FALSE)

cat("\nTop 10 increased monocyte outgoing pathways (FULL):\n")
print(head(w[, c("pathway", "mono_out_CP", "mono_out_Normal", "delta_out")], 10), row.names = FALSE)
cat("\nTop 10 decreased monocyte outgoing pathways (FULL):\n")
print(tail(w[, c("pathway", "mono_out_CP", "mono_out_Normal", "delta_out")], 10), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(cc_dir, "session_info_cellchat.txt"))
cat("\n=== 02_repro_cellchat_full.R COMPLETED SUCCESSFULLY ===\n")
