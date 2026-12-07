# ============================================================
# 1. 加载所需的R包
# ============================================================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# 安装 Bioconductor 包（如已安装可注释掉）
# BiocManager::install(c("GEOquery", "limma"))
# install.packages(c("ggplot2", "dplyr", "tibble"))

library(GEOquery)
library(limma)
library(ggplot2)
library(dplyr)
library(tibble)

# ============================================================
# 2. 下载并读取 GSE19665 数据
# ============================================================
# getGEO 直接下载 series matrix 文件
gset <- getGEO("GSE19665", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = ".")
if (length(gset) > 1) idx <- grep("GSE19665", attr(gset, "names")) else idx <- 1
gset <- gset[[idx]]

# 提取表达矩阵与表型信息
exprs_mat <- exprs(gset)
pdata <- pData(gset)

# ============================================================
# 3. 数据预处理：过滤低表达基因 + log2 转换（如需要）
# ============================================================
# 过滤掉在大多数样本中表达量极低的基因（可根据实际分布调整）
keep <- rowSums(exprs_mat > 1) >= ncol(exprs_mat) * 0.5
exprs_mat <- exprs_mat[keep, ]

# 检查是否需要 log2 转换（若最大值 > 50 通常需转换）
if (max(exprs_mat, na.rm = TRUE) > 50) {
  exprs_mat <- log2(exprs_mat + 1)
}

# ============================================================
# 4. 构建分组信息与 design 矩阵
# ============================================================
# 请根据 GSE19665 的实际分组情况修改下面的分组变量
# 例如：若 pdata 中有 "source_name_ch1" 或 "characteristics_ch1" 可提取
group <- factor(pdata$source_name_ch1)  # 需根据实际列名修改
# 假设对照组为第一个水平，实验组为第二个水平（limma 默认比较 实验组-对照组）
levels(group) <- c("Control", "Case")   # 按实际名称修改

design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
rownames(design) <- colnames(exprs_mat)

# ============================================================
# 5. limma 差异分析
# ============================================================
fit <- lmFit(exprs_mat, design)

# 构建比较矩阵：Case vs Control
contrast.matrix <- makeContrasts(Case - Control, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# 提取全部基因的差异分析结果
DEG <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")
DEG$gene <- rownames(DEG)

# ============================================================
# 6. 按阈值分类（|logFC| > 1 且 adj.P.Val < 0.05）
# ============================================================
logFC_cutoff <- 1
padj_cutoff  <- 0.05

DEG <- DEG %>%
  mutate(
    significance = case_when(
      adj.P.Val < padj_cutoff & logFC >=  logFC_cutoff ~ "Up",
      adj.P.Val < padj_cutoff & logFC <= -logFC_cutoff ~ "Down",
      TRUE ~ "Not"
    ),
    significance = factor(significance, levels = c("Down", "Not", "Up"))
  )

# 查看各组基因数量
table(DEG$significance)

# ============================================================
# 7. 绘制火山图（配色与虚线均按图中风格设置）
# ============================================================
# 颜色：Up = 红色系 (#E64B35)，Down = 蓝绿色系 (#4DBBD5)，Not = 灰色 (#7F7F7F)
color_palette <- c(
  "Down" = "#4DBBD5",
  "Not"  = "#7F7F7F",
  "Up"   = "#E64B35"
)

# y 轴截断值：-log10(0.05) ≈ 1.301
y_cut <- -log10(padj_cutoff)

p <- ggplot(DEG, aes(x = logFC, y = -log10(adj.P.Val), color = significance)) +
  geom_point(alpha = 0.7, size = 1.8, shape = 16) +
  scale_color_manual(values = color_palette, name = "Significance") +
  # 竖向虚线：±1
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),
             linetype = "dashed", color = "grey40", linewidth = 0.6) +
  # 横向虚线：adj.P.Val = 0.05
  geom_hline(yintercept = y_cut,
             linetype = "dashed", color = "grey40", linewidth = 0.6) +
  labs(
    title = "GSE19665",
    x = expression(Log[2]~(Fold~Change)),
    y = expression(-Log[10]~(P.adj))
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 18),
    panel.grid.minor = element_blank(),
    legend.position  = "right"
  )

print(p)

# 保存图片
ggsave("GSE19665_volcano.pdf", plot = p, width = 6, height = 5)
ggsave("GSE19665_volcano.png", plot = p, width = 6, height = 5, dpi = 300)