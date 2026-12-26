# ==============================================================================
# palettes_topjournal.R — 顶刊配色库
# 来源：公众号《学顶刊科研绘图配色！这一篇就够了👇🏻》
#      （从文中 7 张论文图下方提取的色卡，HEX 逐一转录）
# 规律（原文总结）：① 冷暖色并存，比例有别；② 主色调必配对应色，画面才有层次
# ==============================================================================

# 7 套原始色板（保留原序，供整体调用）
PAL_1 <- c("#DCE8A2","#AFD58C","#77CADB","#A7CD38","#E9B539","#AAD8C2",
           "#EED5E6","#69A930","#43BBC2","#E55E5E","#437235")   # 11色 绿/青/黄/红
PAL_2 <- c("#F7FCFF","#61DCB8","#87BFD6","#F4898B","#9AD1CC","#A5B1DB")  # 6色 清透
PAL_3 <- c("#BFE2F4","#7FCBEB","#3484C0","#0CA4C6","#1CB5BA","#EE8A84",
           "#FBEE70","#F9CDA1","#F6B279","#E0813A")   # 10色 蓝青→暖橙
PAL_4 <- c("#F7CCCD","#F6D8AE","#DCE79C","#B8DA9B","#9DD0F0","#95D1C9",
           "#96CFF0","#B4DCE1")   # 8色 粉彩
PAL_5 <- c("#FEE5BF","#CCD1DB","#C5D6E9","#C3E5E1","#F8D2E3","#C7D8B8")  # 6色 莫兰迪
PAL_6 <- c("#BADDF3","#C8C3E1","#B581B4","#B1A8D3","#B5C3EA","#7FBDB0",
           "#F4E09B","#EAB170","#DA8176","#7BADDF")   # 10色 蓝紫→黄橙
PAL_7 <- c("#BFE2F4","#75C5EB","#96BCD8","#80A2C5","#A3CFA2","#E88A8A",
           "#EC7166","#F7BB81","#EF9963")   # 9色 蓝→绿→红→橙

# ── 本项目专用映射 ──────────────────────────────────────────────────────────
# 病因分组：冷（对照）→ 金（遗传性）→ 暖红（特发性，重点）
COL_SUB  <- c(Ctl = "#77CADB", Her = "#E9B539", Idio = "#E55E5E")
COL_COND <- c(Control = "#77CADB", CP = "#E55E5E")

# 10 类细胞：从文章色板中挑选色相分离度最大者
COL_CELLTYPE <- c(
  "T cells"             = "#3484C0",   # PAL_3 蓝
  "Monocytes"           = "#E0813A",   # PAL_3 深橙（重点细胞，最醒目）
  "CD4+ T cells"        = "#7FCBEB",   # PAL_3 天蓝
  "Dendritic cells"     = "#B581B4",   # PAL_6 紫
  "CD8+ T cells"        = "#1CB5BA",   # PAL_3 青
  "B cells"             = "#A7CD38",   # PAL_1 黄绿
  "Basophils/Mast cells"= "#F8D2E3",   # PAL_5 粉
  "Unknown"             = "#CCD1DB",   # PAL_5 灰
  "NK cells"            = "#7FBDB0",   # PAL_6 鼠尾草绿
  "Progenitors"         = "#E9B539"    # PAL_1 金
)

# 火山图 / 差异方向
COL_DIR <- c(Up = "#E55E5E", Down = "#3484C0", NS = "#D8DDE3")

# GSEA 显著性
COL_SIG <- c("padj < 0.05" = "#E55E5E", "padj \u2265 0.05" = "#BFC7CF")

# 显示全部（自检用）
if (interactive()) {
  cat("已加载 7 套顶刊配色\n")
  for (nm in c("PAL_1","PAL_2","PAL_3","PAL_4","PAL_5","PAL_6","PAL_7")) {
    p <- get(nm); cat(sprintf("  %-6s %2d 色: %s\n", nm, length(p), paste(p, collapse = " ")))
  }
  cat("\n项目映射：\n  病因 =", paste(COL_SUB, collapse=" "), "\n")
  cat("  细胞 =", paste(COL_CELLTYPE, collapse=" "), "\n")
}
