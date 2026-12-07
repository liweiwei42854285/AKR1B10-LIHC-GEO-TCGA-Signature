# ============================================================
# 1. 加载R包
# ============================================================
library(glmnet)
library(survival)
library(dplyr)

# ============================================================
# 2. 数据准备（请替换为你实际清洗后的数据）
# ============================================================
# 假设你已经完成了以下步骤：
# (1) 提取TCGA-LIHC的TPM数据，去除了正常样本
# (2) 合并了Liu et al., 2018的临床预后数据，去除了无临床信息的样本
# (3) 表达矩阵进行了 log2(TPM + 1) 转换

# 假设你的表达矩阵名为 expr_mat（行=基因，列=样本），
# 临床数据名为 clinical_data（包含 OS.time 和 OS 两列，且行名与表达矩阵列名一致）

# 【模拟数据，仅供代码测试运行】
set.seed(123)
expr_mat <- matrix(rnorm(2000 * 300), nrow = 2000)
rownames(expr_mat) <- paste0("Gene", 1:2000)
colnames(expr_mat) <- paste0("Sample", 1:300)
clinical_data <- data.frame(
  OS.time = runif(300, 10, 1000),
  OS = sample(0:1, 300, replace = TRUE),
  row.names = colnames(expr_mat)
)
# -----------------------------------------------------------

# 对齐样本（确保临床数据和表达矩阵的样本完全一致且按相同顺序排列）
common_samples <- intersect(colnames(expr_mat), rownames(clinical_data))
expr_mat <- expr_mat[, common_samples]
clinical_data <- clinical_data[common_samples, ]

# glmnet 要求 x 为矩阵，行是样本，列是变量（基因）。因此需要转置。
x <- t(expr_mat)

# 构建生存响应变量 y
y <- Surv(clinical_data$OS.time, clinical_data$OS)

# 【重要提示】: 在进行LASSO前，通常建议去除方差为0的基因，或先用单因素Cox筛选出候选基因，
# 否则直接对几万个基因跑LASSO可能会非常耗时。
# 例如：x <- x[, apply(x, 2, var) > 0]

# ============================================================
# 3. 运行 Lasso 交叉验证 (cv.glmnet)
# ============================================================
set.seed(123) # 保证结果可重复
# family="cox" 表示生存分析，alpha=1 表示Lasso惩罚
cv_fit <- cv.glmnet(x, y, family = "cox", alpha = 1, nfolds = 10)

# 提取最优的 lambda 值
lambda_min <- cv_fit$lambda.min
lambda_1se <- cv_fit$lambda.1se
cat("lambda.min:", lambda_min, "\n")
cat("lambda.1se:", lambda_1se, "\n")
# ============================================================
# 绘图方法二：ggplot2 绘制
# ============================================================
library(ggplot2)
library(tibble)

# 1. 提取作图数据
cv_data <- data.frame(
  log_lambda = log(cv_fit$lambda),
  lambda = cv_fit$lambda,
  cvm = cv_fit$cvm,         # 偏似然偏差 (Y轴)
  cvsd = cv_fit$cvsd,       # 标准误
  nzero = cv_fit$nzero      # 非零系数个数 (顶部数字)
)

# 2. 绘图
p <- ggplot(cv_data, aes(x = log_lambda, y = cvm)) +
  # 绘制灰色误差棒 (对应图中的灰色竖线)
  geom_errorbar(aes(ymin = cvm - cvsd, ymax = cvm + cvsd), 
                width = 0, color = "grey80", size = 0.5) +
  # 绘制蓝绿色圆点 (对应图中的蓝点)
  geom_point(color = "#00BFC4", size = 1.8) +
  # 添加两条垂直虚线
  geom_vline(xintercept = log(lambda_min), linetype = "dashed", color = "black", size = 0.8) +
  geom_vline(xintercept = log(lambda_1se), linetype = "dashed", color = "black", size = 0.8) +
  # 添加顶部的非零系数数字 (nzero)
  # 为了避免数字重叠，可以采用隔几个点取一个的方法，或者根据实际效果微调
  geom_text(data = cv_data[seq(1, nrow(cv_data), by = 1), ], # 这里设为 every 1，即每个点都标，若重叠可改为 by = 2 等
            aes(label = nzero, y = max(cvm + cvsd) * 1.005), 
            size = 3.5, color = "black") +
  # 坐标轴标签
  labs(x = expression(Log(lambda)), 
       y = "Partial Likelihood Deviance") +
  # 主题设置 (模仿图中的黑色边框和刻度)
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(), # 去除网格线
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1), # 黑色外框
    axis.text = element_text(color = "black"),
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10) # 顶部留白给数字
  )

# 3. 打印并保存
print(p)
ggsave("Lasso_CV_Curve.pdf", plot = p, width = 4.5, height = 4.5)
ggsave("Lasso_CV_Curve.png", plot = p, width = 4.5, height = 4.5, dpi = 300)