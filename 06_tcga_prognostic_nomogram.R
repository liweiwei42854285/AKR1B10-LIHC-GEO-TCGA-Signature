# ============================================================
# 1. 加载R包
# ============================================================
library(survival) # 版本 3.3.1
library(rms)      # 版本 6.3-0
library(dplyr)

# ============================================================
# 2. 数据准备（请替换为你实际清洗后的数据）
# ============================================================
# 假设你已经准备好了包含 OS.time, OS, T_stage, AKR1B10 的数据框
# 注意：TCGA的生存时间(OS.time)通常以“天”为单位

# 【模拟数据，仅供代码测试运行，请替换为你的真实数据】
set.seed(123)
n <- 300
# 模拟临床数据
df <- data.frame(
  OS.time = runif(n, 30, 3000),
  OS = sample(c(0, 1), n, replace = TRUE, prob = c(0.4, 0.6)),
  # 模拟病理T分期 (T1, T2, T3&T4)
  Pathologic_T_stage = sample(c("T1", "T2", "T3&T4"), n, replace = TRUE, prob = c(0.4, 0.3, 0.3)),
  # 模拟AKR1B10表达量
  AKR1B10_expr = rnorm(n, mean = 5, sd = 2)
)
# -----------------------------------------------------------

# 【数据处理步骤】
# 1. 确保生存状态为数值型 0/1
df$OS <- as.numeric(as.character(df$OS))

# 2. 将病理T分期转化为因子，并设置参考水平（通常选T1，或者根据你的图选择）
# 图中将 T1, T2, T3&T4 设为不同的点
df$Pathologic_T_stage <- factor(df$Pathologic_T_stage, levels = c("T1", "T2", "T3&T4"))

# 3. 将 AKR1B10 转化为二分类变量 (High / Low)
# 如果你在前期已经根据最佳截断值(如中位数)进行了分组，直接转换为因子即可
df$AKR1B10_group <- ifelse(df$AKR1B10_expr > median(df$AKR1B10_expr), "High", "Low")
df$AKR1B10_group <- factor(df$AKR1B10_group, levels = c("Low", "High"))

# 删除可能存在的缺失值 (NA)
df_clean <- na.omit(df[, c("OS.time", "OS", "Pathologic_T_stage", "AKR1B10_group")])

# ============================================================
# 3. 使用 survival 包进行比例风险(PH)假设检验和 Cox 回归
# ============================================================
# 构建多因素 Cox 模型公式
cox_formula <- Surv(OS.time, OS) ~ Pathologic_T_stage + AKR1B10_group

# 拟合 Cox 模型
cox_model <- coxph(cox_formula, data = df_clean)
print(summary(cox_model))

# PH 假设检验 (Schoenfeld residuals)
# 如果全局 p 值 > 0.05，则满足等比例风险假设，可以构建 Nomogram
ph_test <- cox.zph(cox_model)
print(ph_test)

# ============================================================
# 4. 使用 rms 包构建 Nomogram
# ============================================================
# 注意：rms 包要求使用 cph() 函数拟合模型，并且需要先打包数据环境(datadist)

# 4.1 打包数据
dd <- datadist(df_clean)
options(datadist = "dd")

# 4.2 使用 cph() 重新拟合模型
cph_model <- cph(cox_formula, data = df_clean, x = TRUE, y = TRUE, surv = TRUE)

# 4.3 设置预测的时间点 (注意单位：TCGA通常为“天”)
# 图中需要预测 1年、3年、5年生存率。1年=365.25天，3年=1095.75天，5年=1826.25天
surv_1yr <- function(x) surv(365.25, x)
surv_3yr <- function(x) surv(365.25 * 3, x)
surv_5yr <- function(x) surv(365.25 * 5, x)

# 4.4 构建 Nomogram 对象
nom <- nomogram(cph_model, 
                fun = list(surv_1yr, surv_3yr, surv_5yr), 
                funlabel = c("1-year Survival Probability", 
                             "3-year Survival Probability", 
                             "5-year Survival Probability"),
                lp = TRUE, # 显示线性预测值(Linear Predictor)
                # 可选：控制某些变量的显示范围，具体数值根据你的实际数据分布调整
                fun.at = c(0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.55, 0.5, 0.4, 0.3, 0.2))

# ============================================================
# 5. 可视化 Nomogram
# ============================================================
# 开启一个新的绘图窗口
# 为了让图看起来像你提供的图N，可以调整字体大小和刻度线
plot(nom, 
     xfrac = 0.3,          # 控制左侧标签区的宽度比例
     cex.axis = 0.8,       # 坐标轴刻度字体大小
     cex.var = 0.9,        # 变量名字体大小
     col.grid = gray(c(0.8, 0.95)), # 添加浅灰色网格线 (可选)
     varname.label = TRUE,
     lmgp = 0.2,           # 刻度标签离轴线的距离
     tcl = -0.3)           # 刻度线长度

# ============================================================
# 6. 保存高分辨率图片 (推荐使用 PDF 或高 DPI PNG)
# ============================================================
pdf("Nomogram_TCGA_LIHC.pdf", width = 7, height = 6)
plot(nom, 
     xfrac = 0.3, 
     cex.axis = 0.8, 
     cex.var = 0.9)
dev.off()

# 或者保存为 PNG
png("Nomogram_TCGA_LIHC.png", width = 2100, height = 1800, res = 300)
plot(nom, 
     xfrac = 0.3, 
     cex.axis = 0.8, 
     cex.var = 0.9)
dev.off()