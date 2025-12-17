## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)
library(SA25204138)
library(coda)
library(microbenchmark)
library(MCMCpack)
library(glmnet)
library(ggplot2)
library(reshape2)

## ----gibbs_demo---------------------------------------------------------------
set.seed(123)
n <- 200
p <- 3
X <- cbind(1, matrix(rnorm(n*(p-1)), n, p-1)) # 设计矩阵包含截距项
beta_true <- c(1, 2, -1) # 真实参数
y <- X %*% beta_true + rnorm(n, sd = 0.5) # 响应变量

# 运行Gibbs采样
result <- bayes_lm_gibbs(X, as.vector(y), n_iter = 5000, a0 = 0.1, b0 = 0.1)

# 查看结果摘要
cat("后验均值估计:\n")
print(colMeans(result$beta_samples))
cat("\n95%可信区间:\n")
apply(result$beta_samples, 2, quantile, probs = c(0.025, 0.975))

## ----gibbs_example------------------------------------------------------------
set.seed(123)
n <- 100
p <- 2
X <- cbind(1, matrix(rnorm(n*(p-1)), n, p-1))
beta_true <- c(0.5, 1.5)
y <- X %*% beta_true + rnorm(n, sd = 0.3)
# 运行Gibbs采样
result <- bayes_lm_gibbs(X, as.vector(y), n_iter = 1000)
# 后验摘要
beta_post_mean <- colMeans(result$beta_samples)
beta_post_ci <- apply(result$beta_samples, 2, quantile, probs = c(0.025, 0.975))
cat("真实参数:", beta_true, "\n")
cat("后验均值:", round(beta_post_mean, 3), "\n")
cat("95%可信区间:\n")
print(round(beta_post_ci, 3))

## ----gibbs_diagnostic---------------------------------------------------------
#收敛诊断（在实际应用中使用更多迭代）

#将结果转换为mcmc对象
beta_mcmc <- mcmc(result$beta_samples)
sigma2_mcmc <- mcmc(result$sigma2_samples)
#Gelman-Rubin诊断（需要多条链）
#geweke收敛检验
geweke_test <- geweke.diag(beta_mcmc)
#自相关图
acf(result$beta_samples[,2], main = "Beta2的自相关函数")
#轨迹图
plot(beta_mcmc[,2], type = "l", main = "Beta2的轨迹图")

## ----performance_comparison---------------------------------------------------
#性能比较示例

#数据准备
set.seed(123)
n <- 500
p <- 4
X <- cbind(1, matrix(rnorm(n*(p-1)), n, p-1))
beta_true <- c(1, 2, -1, 0.5)
y <- X %*% beta_true + rnorm(n)
#性能比较
performance <- microbenchmark(
our_gibbs = bayes_lm_gibbs(X, as.vector(y), n_iter = 1000),
mcmcpack = MCMCregress(y ~ X - 1, mcmc = 1000, burnin = 100),
times = 10
)
print(performance)

## ----lasso_demo---------------------------------------------------------------
#自适应Lasso示例
set.seed(123)
n <- 200
p <- 10
X <- matrix(rnorm(n*p), n, p)
beta_true <- c(3, 2, 1.5, rep(0, p-3)) # 稀疏真实参数
y <- X %*% beta_true + rnorm(n)
#运行自适应Lasso
fit <- adaptive_lasso(X, as.vector(y), lambda = 0.1)
#查看结果
cat("估计系数:\n")
print(fit$beta)
cat("\n自适应权重:\n")
print(fit$weights)
cat("\n收敛信息:\n")
cat("迭代次数:", fit$iterations, "\n")
cat("是否收敛:", fit$converged, "\n")

## ----lasso_example------------------------------------------------------------
#实际运行示例
set.seed(123)
n <- 150
p <- 8
X <- matrix(rnorm(n*p), n, p)
#创建稀疏真实参数
beta_true <- c(2, -1.5, 1, rep(0, p-3))
y <- X %*% beta_true + rnorm(n, sd = 0.5)
#运行自适应Lasso
fit <- adaptive_lasso(X, as.vector(y), lambda = 0.05)
#结果比较
results_comparison <- data.frame(
True = beta_true,
Estimated = round(fit$beta[-1], 3), # 去除截距项
Selected = ifelse(abs(fit$beta[-1]) > 0.01, "Yes", "No")
)
print(results_comparison)

## ----glmnet_comparison--------------------------------------------------------

#比较自适应Lasso与标准Lasso
set.seed(123)
n <- 200
p <- 15
X <- matrix(rnorm(n*p), n, p)
beta_true <- c(2, -1.5, 1, 0.8, rep(0, p-4))
y <- X %*% beta_true + rnorm(n)
#我们的自适应Lasso
our_fit <- adaptive_lasso(X, as.vector(y), lambda = 0.1)
#glmnet的标准Lasso
glmnet_fit <- glmnet(X, y, alpha = 1, lambda = 0.1)
glmnet_coef <- as.numeric(coef(glmnet_fit))[-1] # 去除截距
#比较结果
comparison_df <- data.frame(
Variable = 1:p,
True = beta_true,
AdaptiveLasso = our_fit$beta[-1],
StandardLasso = glmnet_coef
)
#可视化比较

melted_df <- melt(comparison_df, id.vars = "Variable",
variable.name = "Method", value.name = "Coefficient")
ggplot(melted_df, aes(x = Variable, y = Coefficient, color = Method)) +
geom_point(size = 3) +
geom_hline(yintercept = 0, linetype = "dashed") +
labs(title = "自适应Lasso与标准Lasso比较") +
theme_minimal()

## ----efficiency_comparison----------------------------------------------------
#统计效率模拟研究

simulation_study <- function(n_sim = 100, n = 200, p = 20) {
results <- data.frame(
simulation = 1:n_sim,
adaptive_mse = numeric(n_sim),
standard_mse = numeric(n_sim),
adaptive_correct = numeric(n_sim),
standard_correct = numeric(n_sim)
)
for (i in 1:n_sim) {
# 生成相关设计矩阵
Sigma <- toeplitz(0.5^(0:(p-1)))
X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
# 稀疏真实参数
beta_true <- c(2, -1.5, 1, rep(0, p-3))
y <- X %*% beta_true + rnorm(n)

# 我们的自适应Lasso
adaptive_fit <- adaptive_lasso(X, as.vector(y), lambda = 0.1)

# 标准Lasso (glmnet)
standard_fit <- glmnet(X, y, alpha = 1, lambda = 0.1)
standard_coef <- as.numeric(coef(standard_fit))[-1]

# 计算MSE
results$adaptive_mse[i] <- mean((adaptive_fit$beta[-1] - beta_true)^2)
results$standard_mse[i] <- mean((standard_coef - beta_true)^2)

# 计算正确选择率
true_nonzero <- which(beta_true != 0)
true_zero <- which(beta_true == 0)

adaptive_selected <- which(abs(adaptive_fit$beta[-1]) > 0.01)
standard_selected <- which(abs(standard_coef) > 0.01)

results$adaptive_correct[i] <- 
  (sum(adaptive_selected %in% true_nonzero) + 
   sum(true_zero %in% setdiff(1:p, adaptive_selected))) / p

results$standard_correct[i] <- 
  (sum(standard_selected %in% true_nonzero) + 
   sum(true_zero %in% setdiff(1:p, standard_selected))) / p
}
return(results)
}
#运行模拟（小规模演示）
sim_results <- simulation_study(n_sim = 10)
cat("平均MSE比较:\n")
cat("自适应Lasso:", mean(sim_results$adaptive_mse), "\n")
cat("标准Lasso:", mean(sim_results$standard_mse), "\n")
cat("正确选择率比较:\n")
cat("自适应Lasso:", mean(sim_results$adaptive_correct), "\n")
cat("标准Lasso:", mean(sim_results$standard_correct), "\n")

