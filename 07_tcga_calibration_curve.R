# ============================================================
# 1. 加载R包
# ============================================================
library(survival) # 版本 3.3.1
library(rms)      # 版本 6.3-0

# ============================================================
# 2. 数据准备（请替换为你实际清洗后的数据）
# ============================================================
# 【模拟数据，仅供代码测试运行，请替换为你的真实数据】
set.seed(123)
n <- 300
df <- data.frame(
  OS.time = runif(n, 30, 3000),
  OS = sample(c(0, 1), n, replace = TRUE, prob = c(0.4, 0.6)),
  Pathologic_T_stage = sample(c("T1", "T2", "T3&T4"), n, replace = TRUE, prob = c(0.4, 0.3, 0.3)),
  AKR1B10_expr = rnorm(n, mean = 5, sd = 2)
)

df$OS <- as.numeric(as.character(df$OS))
df$Pathologic_T_stage <- factor(df$Pathologic_T_stage, levels = c("T1", "T2", "T3&T4"))
df$AKR1B10_group <- ifelse(df$AKR1B10_expr > median(df$AKR1B10_expr), "High", "Low")
df$AKR1B10_group <- factor(df$AKR1B10_group, levels = c("Low", "High"))

df_clean <- na.omit(df[, c("OS.time", "OS", "Pathologic_T_stage", "AKR1B10_group")])
# -----------------------------------------------------------

# ============================================================
# 3. 构建 Cox 比例风险模型 (使用 rms 包的 cph)
# ============================================================
# 打包数据分布
dd <- datadist(df_clean)
options(datadist = "dd")

# 构建模型公式并拟合
cox_formula <- Surv(OS.time, OS) ~ Pathologic_T_stage + AKR1B10_group
cph_model <- cph(cox_formula, data = df_clean, x = TRUE, y = TRUE, surv = TRUE)

# ============================================================
# 4. 计算校准曲线 (Calibration)
# ============================================================
# 设定时间点 (单位:天)
time_1yr <- 365.25
time_3yr <- 365.25 * 3
time_5yr <- 365.25 * 5

# 设置随机种子保证结果可重复
set.seed(123)

# m = 40 (评估点数量), B = 200 (Bootstrap重抽样次数)
# 预测 1 年生存概率的校准
cal_1yr <- calibrate(cph_model, 
                     cmethod = "KM", 
                     method = "boot", 
                     u = time_1yr, 
                     m = 40, 
                     B = 200)

# 预测 3 年生存概率的校准
cal_3yr <- calibrate(cph_model, 
                     cmethod = "KM", 
                     method = "boot", 
                     u = time_3yr, 
                     m = 40, 
                     B = 200)

# 预测 5 年生存概率的校准
cal_5yr <- calibrate(cph_model, 
                     cmethod = "KM", 
                     method = "boot", 
                     u = time_5yr, 
                     m = 40, 
                     B = 200)

# ============================================================
# 5. 绘制校准曲线 (高度还原图中的蓝绿色点+灰色理想线)
# ============================================================
# 定义图中的主题颜色
my_col <- "#00BFC4" # 蓝绿色
ideal_col <- "gray60" # 理想线灰色

# 画 1 年曲线
plot(cal_1yr, 
     xlab = "Nomogram predicted survival probability", 
     ylab = "Observed fraction survival probability",
     subtitles = FALSE, # 不显示副标题
     col = my_col,      # 点和线的颜色
     lwd = 1.5,         # 线宽
     errbar.col = my_col, # 误差棒颜色
     xlim = c(0, 1), ylim = c(0, 1)) # 强制坐标轴为0-1
abline(0, 1, col = ideal_col, lty = 1, lwd = 1) # 添加 45 度理想线
legend("bottomright", legend = c("1-year", "Ideal line"), 
       col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), 
       bty = "n", cex = 0.8)

# 画 3 年曲线
plot(cal_3yr, 
     xlab = "Nomogram predicted survival probability", 
     ylab = "Observed fraction survival probability",
     subtitles = FALSE,
     col = my_col, lwd = 1.5, errbar.col = my_col,
     xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ideal_col, lty = 1, lwd = 1)
legend("bottomright", legend = c("3-year", "Ideal line"), 
       col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), 
       bty = "n", cex = 0.8)

# 画 5 年曲线
plot(cal_5yr, 
     xlab = "Nomogram predicted survival probability", 
     ylab = "Observed fraction survival probability",
     subtitles = FALSE,
     col = my_col, lwd = 1.5, errbar.col = my_col,
     xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ideal_col, lty = 1, lwd = 1)
legend("bottomright", legend = c("5-year", "Ideal line"), 
       col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), 
       bty = "n", cex = 0.8)

# ============================================================
# 6. 保存图片 (高分辨率PDF/PNG)
# ============================================================
# 保存 1 年
pdf("Calibration_1year.pdf", width = 4, height = 4)
plot(cal_1yr, xlab = "Nomogram predicted survival probability", ylab = "Observed fraction survival probability", subtitles = FALSE, col = my_col, lwd = 1.5, errbar.col = my_col, xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ideal_col, lty = 1, lwd = 1)
legend("bottomright", legend = c("1-year", "Ideal line"), col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), bty = "n", cex = 0.8)
dev.off()

# 保存 3 年
pdf("Calibration_3year.pdf", width = 4, height = 4)
plot(cal_3yr, xlab = "Nomogram predicted survival probability", ylab = "Observed fraction survival probability", subtitles = FALSE, col = my_col, lwd = 1.5, errbar.col = my_col, xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ideal_col, lty = 1, lwd = 1)
legend("bottomright", legend = c("3-year", "Ideal line"), col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), bty = "n", cex = 0.8)
dev.off()

# 保存 5 年
pdf("Calibration_5year.pdf", width = 4, height = 4)
plot(cal_5yr, xlab = "Nomogram predicted survival probability", ylab = "Observed fraction survival probability", subtitles = FALSE, col = my_col, lwd = 1.5, errbar.col = my_col, xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ideal_col, lty = 1, lwd = 1)
legend("bottomright", legend = c("5-year", "Ideal line"), col = c(my_col, ideal_col), lty = c(1, 1), pch = c(16, NA), bty = "n", cex = 0.8)
dev.off()