KM曲线代码：
library(survival)
library(survminer)
library(ggplot2)
head(data)
#   event     time     value group
# 1     0       NA 10.855413  High
# 2     1 23.73770 12.662910  High
# 3     1 53.24590  2.576982   Low
# 4     0 63.57377  3.735934   Low
# 5     1 83.01639  5.815839   Low
# 6     1 41.67213 11.818469  High
fit <- survfit(Surv(time, event) ~ group, data = data)
print(fit)
# Call: survfit(formula = survival::Surv(time, event) ~ group, data = dat)
# 
#              n events median 0.95LCL 0.95UCL
# group=Low  187     54   69.9    55.2      NA
# group=High 186     76   41.7    33.0      NA
# coxph
fit_cox <- coxph(Surv(time, event) ~ group, data = data)
print(fit_cox)
# Call:
# survival::coxph(formula = survival::Surv(time, event) ~ group, 
#     data = dat)
# 
#   n= 373, number of events= 130 
# 
#             coef exp(coef) se(coef)     z Pr(>|z|)   
# groupHigh 0.5370    1.7109   0.1818 2.953  0.00314 **
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
#           exp(coef) exp(-coef) lower .95 upper .95
# groupHigh     1.711     0.5845     1.198     2.444
# 
# Concordance= 0.569  (se = 0.024 )
# Likelihood ratio test= 8.93  on 1 df,   p=0.003
# Wald test            = 8.72  on 1 df,   p=0.003
# Score (logrank) test = 8.93  on 1 df,   p=0.003
# 
cox.zph(fit_cox)
#         chisq df   p
# group  0.0163  1 0.9
# GLOBAL 0.0163  1 0.9
## plot
ggsurvplot(fit = fit, data = data, fun = "pct",
           palette = c("#4DBBD5", "#E64B35", "#BEBADA", "#FFFFB3", "#8DD3C7"),
           linetype = 1, pval = TRUE, 
           censor = TRUE, censor.size = 7,
           risk.table = FALSE, conf.int = FALSE)
