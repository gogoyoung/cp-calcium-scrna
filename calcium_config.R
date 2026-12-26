# ==============================================================================
# calcium_config.R — 钙稳态基因集 · 共享配置文件
# 用途：所有分析脚本 source() 此文件，确保基因列表统一
# ==============================================================================

# ---- 钙稳态核心基因集（30个，经过验证） ----
# 分类说明：
# SOCE通路:       Stim1, Stim2, Orai1, Orai2, Orai3, Saraf
# IP3受体:        Itpr1, Itpr2, Itpr3
# Ryanodine受体:  Ryr1, Ryr2, Ryr3
# SERCA钙泵:      Atp2a1, Atp2a2, Atp2a3
# TRP通道:        Trpv1~Trpv6, Trpc1, Trpc3, Trpc4, Trpc6
# 线粒体钙:       Mcu
# 分泌钙泵:       Atp2c2 (SPCA2)
# 钙结合蛋白:     S100a8, S100a9
# 其他相关:       Ninj1, Pfkfb3

CALCIUM_GENES <- c(
  # SOCE 通路
  "Stim1", "Stim2", "Orai1", "Orai2", "Orai3", "Saraf",
  # IP3受体
  "Itpr1", "Itpr2", "Itpr3",
  # Ryanodine受体
  "Ryr1", "Ryr2", "Ryr3",
  # SERCA钙泵
  "Atp2a1", "Atp2a2", "Atp2a3",
  # TRPV通道
  "Trpv1", "Trpv2", "Trpv3", "Trpv4", "Trpv5", "Trpv6",
  # TRPC通道
  "Trpc1", "Trpc3", "Trpc4", "Trpc6",
  # 线粒体钙 + 分泌钙泵
  "Mcu", "Atp2c2",
  # 钙结合及其他
  "S100a8", "S100a9", "Ninj1", "Pfkfb3"
)

# 清理并去重
CALCIUM_GENES <- unique(CALCIUM_GENES[CALCIUM_GENES != ""])

cat(sprintf("  [calcium_config] 已加载钙稳态基因集: %d 个基因\n", length(CALCIUM_GENES)))

# ---- 辅助函数：跨物种大小写不敏感匹配 ----
match_genes <- function(gene_list, rownames_matrix) {
  # 统一转小写比较
  tolower(gene_list) %in% tolower(rownames_matrix)
}

filter_calcium_genes <- function(gene_list, rownames_matrix) {
  matched <- match_genes(gene_list, rownames_matrix)
  found <- gene_list[matched]
  cat(sprintf("  [match] 钙基因命中: %d/%d\n", length(found), length(gene_list)))
  return(found)
}
