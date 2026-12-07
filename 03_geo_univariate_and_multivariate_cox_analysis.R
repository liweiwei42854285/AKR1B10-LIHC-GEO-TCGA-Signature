# ============================================================
# 1. 加载R包
# ============================================================
library(survival) # 版本 3.3.1
library(rms)      # 版本 6.3-0

# ============================================================
# 2. 数据准备（请替换为你实际清洗后的数据）
# ============================================================
# 假设 expr_mat 为表达矩阵（行=基因，列=样本），已进行 log2(TPM+1) 转换
# 假设 clinical_data 包含 OS.time 和 OS 列，以及行名（样本ID）
# candidate_genes 是经过LASSO等方法筛选出来的候选基因列表

# 【模拟数据，仅供代码跑通测试】
set.seed(123)
n_samples <- 300
n_genes <- 10
expr_mat <- matrix(rnorm(n_genes * n_samples, mean = 5, sd = 2), nrow = n_genes)
rownames(expr_mat) <- paste0("Gene", 1:n_genes)
colnames(expr_mat) <- paste0("Sample", 1:n_samples)
clinical_data <- data.frame(
  OS.time = runif(n_samples, 100, 3000),
  OS = sample(c(0, 1), n_samples, replace = TRUE, prob = c(0.4, 0.6)),
  Age = runif(n_samples, 30, 80),
  Gender = sample(c("Male", "Female"), n_samples, replace = TRUE),
  row.names = colnames(expr_mat)
)
candidate_genes <- rownames(expr_mat) # 假设全是候选基因
# -----------------------------------------------------------

# 对齐样本，确保表达矩阵列名与临床数据行名一致
common_samples <- intersect(colnames(expr_mat), rownames(clinical_data))
expr_mat <- expr_mat[, common_samples]
clinical_data <- clinical_data[common_samples, ]

# 将候选基因的表达量合并到临床数据中
surv_data <- cbind(clinical_data, t(expr_mat[candidate_genes, ]))
# 确保 OS 是数值型 (0/1)
surv_data$OS <- as.numeric(as.character(surv_data$OS))

# 定义生存对象
surv_obj <- Surv(surv_data$OS.time, surv_data$OS)

# ============================================================
# 3. 比例风险 (PH) 假设检验
# ============================================================
# 首先构建一个包含所有候选基因的多因素Cox模型
# 注意：如果基因数很多，建议分批检验或仅用单因素模型检验
multi_formula_all <- as.formula(paste("surv_obj ~", paste(candidate_genes, collapse = " + ")))
cox_all <- coxph(multi_formula_all, data = surv_data)

# 使用 cox.zph 检验 PH 假设
# 如果全局 p 值 > 0.05，且各变量 p 值 > 0.05，则认为满足 PH 假设
ph_test <- cox.zph(cox_all)
print(ph_test)

# ============================================================
# 4. 单因素 Cox 回归分析（筛选 P < 0.05 的变量）
# ============================================================
uni_cox_results <- data.frame()

for (gene in candidate_genes) {
  # 构建单因素Cox公式
  formula_uni <- as.formula(paste("surv_obj ~", gene))
  fit_uni <- coxph(formula_uni, data = surv_data)
  
  # 提取结果
  sum_uni <- summary(fit_uni)
  hr <- sum_uni$conf.int[1, 1]
  hr_lower <- sum_uni$conf.int[1, 3]
  hr_upper <- sum_uni$conf.int[1, 4]
  p_value <- sum_uni$coefficients[1, 5]
  
  # 拼接结果
  res <- data.frame(
    Gene = gene,
    HR = hr,
    HR_lower_95 = hr_lower,
    HR_upper_95 = hr_upper,
    P_value = p_value
  )
  uni_cox_results <- rbind(uni_cox_results, res)
}

# 按 P 值排序并输出单因素结果
uni_cox_results <- uni_cox_results[order(uni_cox_results$P_value), ]
print(uni_cox_results)

# 提取单因素 P < 0.05 的候选基因
sig_genes <- uni_cox_results$Gene[uni_cox_results$P_value < 0.05]
cat("\n满足单因素 P < 0.05 的基因有：", paste(sig_genes, collapse = ", "), "\n")

# ============================================================
# 5. 多因素 Cox 回归分析（独立预后基因鉴定）
# ============================================================
if (length(sig_genes) > 0) {
  
  # 构建多因素Cox公式
  multi_formula_sig <- as.formula(paste("surv_obj ~", paste(sig_genes, collapse = " + ")))
  
  # 使用 survival 包的 coxph
  fit_multi <- coxph(multi_formula_sig, data = surv_data)
  
  # 提取多因素结果
  multi_cox_results <- summary(fit_multi)
  
  # 将结果整理为美观的数据框
  multi_res_df <- data.frame(
    Gene = rownames(multi_cox_results$coefficients),
    coef = multi_cox_results$coefficients[, 1],
    HR = multi_cox_results$coefficients[, 2],
    SE = multi_cox_results$coefficients[, 3],
    Z = multi_cox_results$coefficients[, 4],
    P_value = multi_cox_results$coefficients[, 5],
    HR_lower_95 = multi_cox_results$conf.int[, 3],
    HR_upper_95 = multi_cox_results$conf.int[, 4]
  )
  
  cat("\n--- 多因素 Cox 回归结果 ---\n")
  print(multi_res_df)
  
  # --------------------------------------------------------
  # 补充：使用 rms 包验证多因素模型（可选）
  # --------------------------------------------------------
  # 设定 datadist 以支持 rms 包的函数
  dd <- datadist(surv_data)
  options(datadist = "dd")
  
  # 使用 rms 的 cph 函数拟合
  fit_cph <- cph(multi_formula_sig, data = surv_data, x = TRUE, y = TRUE)
  
  # 打印模型摘要
  cat("\n--- rms 包 cph 模型摘要 ---\n")
  print(fit_cph)
  
  # 可视化森林图（使用 base plot 配合 rms 的 plot 功能）
  # plot(summary(fit_cph)) # 若需绘制森林图可取消注释
  
} else {
  cat("没有基因通过单因素筛选，无法进行多因素Cox回归。\n")
}