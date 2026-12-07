# ============================================================
# 1. 加载R包
# ============================================================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment"))
# install.packages(c("ggplot2", "dplyr", "tidyr", "ggpubr", "stringr"))

library(TCGAbiolinks)
library(SummarizedExperiment)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(stringr)

# ============================================================
# 2. 从GDC下载TCGA-LIHC的STAR-count数据并提取TPM
# ============================================================
project <- "TCGA-LIHC"

query <- GDCquery(
  project = project,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"   # 对应STAR-count RNA-seq
)

GDCdownload(query, method = "api", files.per.chunk = 10)

# 准备数据（同时包含TPM、FPKM、unstranded counts等）
data <- GDCprepare(query)

# 提取TPM矩阵
tpm_mat <- assay(data, "tpm_unstrand")
# 若你的TCGAbiolinks版本中assay名称不同，可先运行 assayNames(data) 查看，常见为 "tpm_unstranded" 或 "tpm_unstrand"
# tpm_mat <- assay(data, "tpm_unstranded")

# 基因注释：将Ensembl ID映射为Gene Symbol（AKR1B10）
rowData_info <- rowData(data)
akr_rows <- which(rowData_info$gene_name == "AKR1B10")

if (length(akr_rows) == 0) stop("未找到AKR1B10，请检查gene_name列或Ensembl ID映射。")
if (length(akr_rows) > 1) {
  # 若多个转录本/ID对应同一基因，取表达均值最高的一行（通常为最主要的转录本）
  akr_rows <- akr_rows[which.max(rowMeans(tpm_mat[akr_rows, , drop = FALSE]))]
}
akr_expr <- tpm_mat[akr_rows, , drop = FALSE]
rownames(akr_expr) <- "AKR1B10"

# ============================================================
# 3. 识别配对样本（同一患者的原发肿瘤 01 与癌旁正常 11）
# ============================================================
# TCGA barcode：前12位为患者ID，第14-15位为样本类型代码
sample_barcodes <- colnames(akr_expr)
patient_id <- substr(sample_barcodes, 1, 12)
sample_type <- substr(sample_barcodes, 14, 15)  # "01" = Primary Solid Tumor; "11" = Solid Tissue Normal

# 构建样本信息表
sample_info <- data.frame(
  barcode    = sample_barcodes,
  patient    = patient_id,
  type       = sample_type,
  expression = as.numeric(akr_expr[1, ]),
  stringsAsFactors = FALSE
)

# 只保留 01（肿瘤）与 11（正常）样本
sample_info <- sample_info %>% filter(type %in% c("01", "11"))

# 寻找同时拥有 01 和 11 样本的患者
paired_patients <- sample_info %>%
  group_by(patient) %>%
  summarise(
    has_tumor  = any(type == "01"),
    has_normal = any(type == "11"),
    .groups = "drop"
  ) %>%
  filter(has_tumor & has_normal) %>%
  pull(patient)

# 对于每个配对患者，若同一类型有多个样本，取表达值的中位数（避免技术重复偏倚）
paired_df <- sample_info %>%
  filter(patient %in% paired_patients) %>%
  group_by(patient, type) %>%
  summarise(expression = median(expression, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = expression, values_fill = NA) %>%
  rename(Normal = `11`, Tumor = `01`) %>%
  filter(!is.na(Normal) & !is.na(Tumor)) %>%
  mutate(across(c(Normal, Tumor), ~ log2(.x + 1)))  # log2(TPM + 1) 转换

cat("最终配对样本数：", nrow(paired_df), "\n")

# ============================================================
# 4. 配对Wilcoxon符号秩检验
# ============================================================
wilcox_res <- wilcox.test(paired_df$Tumor, paired_df$Normal, paired = TRUE)
p_val <- wilcox_res$p.value
p_label <- ifelse(p_val < 0.001, "***",
                  ifelse(p_val < 0.01, "**",
                         ifelse(p_val < 0.05, "*", "ns")))
cat("Wilcoxon signed-rank p =", p_val, " 显著性：", p_label, "\n")

# ============================================================
# 5. 绘图：配对连线散点图（ggplot2）
# ============================================================
# 长格式转换，用于绘制连线和散点
plot_df <- paired_df %>%
  mutate(ID = factor(row_number())) %>%
  pivot_longer(cols = c(Normal, Tumor), names_to = "Group", values_to = "Expression") %>%
  mutate(Group = factor(Group, levels = c("Normal", "Tumor")))

# 配色（与示例图一致：Normal 蓝绿色，Tumor 红色）
color_palette <- c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")

# 计算显著性标注的 y 位置（在最高点上方留出空间）
y_max <- max(plot_df$Expression, na.rm = TRUE)
y_bracket <- y_max * 1.06
y_text    <- y_max * 1.09

p <- ggplot(plot_df, aes(x = Group, y = Expression)) +
  # 配对连线
  geom_line(aes(group = ID), color = "black", linewidth = 0.4, alpha = 0.8) +
  # 散点（按组着色，带轻微抖动以避免重叠）
  geom_point(aes(color = Group), size = 2.2, alpha = 0.9,
             position = position_jitter(width = 0.08, seed = 123)) +
  scale_color_manual(values = color_palette, guide = "none") +
  # 显著性括号与标记
  annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket,
           linewidth = 0.6, color = "black") +
  annotate("segment", x = 1, xend = 1, y = y_bracket, yend = y_bracket * 0.985,
           linewidth = 0.6, color = "black") +
  annotate("segment", x = 2, xend = 2, y = y_bracket, yend = y_bracket * 0.985,
           linewidth = 0.6, color = "black") +
  annotate("text", x = 1.5, y = y_text, label = p_label, size = 6, fontface = "bold") +
  # 轴标签与主题
  labs(
    x = NULL,
    y = expression("The expression of AKR1B10" ~ Log[2]~(TPM + 1))
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 13),
    axis.line = element_line(linewidth = 0.6)
  )

print(p)

# 保存图片
ggsave("AKR1B10_TCGA_LIHC_paired.pdf", plot = p, width = 3.8, height = 4.8)
ggsave("AKR1B10_TCGA_LIHC_paired.png", plot = p, width = 3.8, height = 4.8, dpi = 300)