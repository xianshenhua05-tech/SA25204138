## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)
library(SA25204138)
library(ggplot2)
library(tidyverse,quietly = T)
library(reshape2)
library(bootstrap)
library(boot)
library(tidyr)
library(DAAG)
library(twosamples)
library(coda)
library(linprog)
library(dplyr)
library(Rcpp)

## ----example1, echo=FALSE, fig.cap="随机数据的直方图与正态分布密度曲线"------------------------
# 设置随机种子以保证结果可重现
set.seed(123)

# 生成1000个服从正态分布 N(50, 10) 的随机数
data <- rnorm(1000, mean = 50, sd = 10)

# 计算描述性统计量
summary_stats <- summary(data)
std_dev <- sd(data)

# 输出描述性统计结果
cat("描述性统计量: \n")
print(summary_stats)
cat("\n标准差:", round(std_dev, 2))

# 绘制直方图和密度曲线
hist(data, breaks = 30, freq = FALSE, main = "正态分布数据直方图",
     xlab = "数值", ylab = "密度", col = "lightblue")
curve(dnorm(x, mean = 50, sd = 10), add = TRUE, col = "red", lwd = 2)
legend("topright", legend = c("观测数据", "理论分布"), 
       fill = c("lightblue", "red"))

## ----example2, echo=FALSE, fig.cap="汽车重量与油耗的散点图及回归线"--------------------------

#加载数据集
data(mtcars)

#执行线性回归
model <- lm(mpg ~ wt, data = mtcars)

#显示回归结果摘要
summary_model <- summary(model)

cat("回归模型摘要: \n")

print(summary_model)

#创建回归系数表格
coefficient_table <- data.frame(

Coefficient = c("Intercept", "Weight (wt)"),

Estimate = coef(model),

Std.Error = summary_model$coefficients[, 2],

t.value = summary_model$coefficients[, 3],

p.value = summary_model$coefficients[, 4]

)

#使用kable创建表格
knitr::kable(coefficient_table, caption = "线性回归系数表", digits = 3)

#绘制散点图和回归线
plot(mtcars$wt,mtcars$mpg, main = "汽车重量与油耗的关系",

xlab = "重量 (1000 lbs)", ylab = "每加仑英里数", pch = 19, col = "blue")

abline(model, col = "red", lwd = 2)

#添加回归方程到图中
r_squared <- round(summary_model$r.squared, 3)

eqn <- paste("mpg =", round(coef(model)[1], 2), "+",

round(coef(model)[2], 2), "wt")

text(4, 30, eqn, col = "red")

text(4, 28, paste("R² =", r_squared), col = "red")

## ----example3, echo=FALSE, fig.cap="自动挡与手动挡汽车的油耗比较"---------------------------

#加载数据集
data(mtcars)

#查看变速箱类型的前几个值
cat("变速箱类型的前6个值:\n")

head(mtcars$am)

#将数值编码转换为更有意义的标签
mtcars$transmission<-factor(mtcars$am,

levels = c(0, 1),

labels = c("Automatic", "Manual"))

#按变速箱类型分组计算描述性统计
cat("按变速箱类型分组的油耗描述性统计:\n")

tapply(mtcars$mpg,mtcars$transmission, summary)

#绘制箱线图比较两组油耗
boxplot(mpg ~ transmission, data = mtcars,

main = "自动挡与手动挡汽车的油耗比较",

xlab = "变速箱类型",

ylab = "每加仑英里数 (mpg)",

col = c("lightblue", "lightgreen"))

#添加均值点
means <- tapply(mtcars$mpg,mtcars$transmission, mean)

points(1:2, means, col = "red", pch = 18, cex = 2)

#添加均值标注
text(1:2, means + 1,

labels = paste("Mean =", round(means, 1)),

col = "red")

#执行t检验
t_test <- t.test(mpg ~ transmission, data = mtcars)

cat("独立样本t检验结果:\n")

print(t_test)

## ----echo=TRUE----------------------------------------------------------------
rayleigh<-function(n,sigma){
  u<-runif(n)
  x<-sqrt(-2*sigma^2*log(1-u))
  return(x)
}

## ----echo=FALSE---------------------------------------------------------------
hist(rayleigh(10000,1),prob = TRUE,breaks=30,main="Rayleigh(1)的直方图")
y <- seq(0, 4, 0.01)
lines(y, y*exp(-y^2/2))
text(3,0.4,expression(f(x)==x*e^{-x^2/2}))

## ----echo=FALSE---------------------------------------------------------------
hist(rayleigh(10000,2),prob = TRUE,breaks=30,main="Rayleigh(2)的直方图")
y <- seq(0, 8, 0.01)
lines(y, y*exp(-y^2/8)/4)
text(6,0.2,expression(f(x)=={(x/4)}*e^{-x^2/8}))

## ----echo=TRUE----------------------------------------------------------------
x_values <- 0:4
prob_theoretical <- c(0.1, 0.2, 0.2, 0.2, 0.3)
cp <- cumsum(prob_theoretical)
m <- 1000
U = runif(m)
r <-x_values[findInterval(U,cp)+1]
ct <-as.vector(table(r))
prob_inverse <- ct/sum(ct)
print(prob_inverse)

## ----echo=FALSE---------------------------------------------------------------
names(prob_theoretical) <- x_values
#cat("理论概率分布:\n")
print(prob_theoretical)

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)
sample_r <- sample(x_values, size = 1000, replace = TRUE, prob = prob_theoretical)
empirical_r <- table(sample_r) / 1000
print(empirical_r)

## ----echo=TRUE----------------------------------------------------------------
beta <- function(n, a, b) {
  mode <- (a - 1) / (a + b - 2)
  max_density <- dbeta(mode, a, b)
  samples <- numeric(n)
  count <- 0
  accepted <- 0
  while (accepted < n) {
    count <- count + 1
    x_candidate <- runif(1)
    y_candidate <- runif(1, 0, max_density)
    if (y_candidate <= dbeta(x_candidate, a, b)) {
      accepted <- accepted + 1
      samples[accepted] <- x_candidate
    }
  }
  acceptance_rate <- n / count
  cat("接受率:", acceptance_rate, "\n")
  return(samples)
}

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)
beta_sample <- beta(1000, 3, 2)
summary(beta_sample)

## ----echo=FALSE---------------------------------------------------------------
par(mar = c(4, 4, 2, 1))
hist(beta_sample, prob = TRUE, breaks = 30,main = "Beta(3,2)分布样本直方图与理论密度曲线", xlim = c(0, 1))
curve(dbeta(x, 3, 2), add = TRUE, col = "red", lwd = 2)

## ----echo=TRUE----------------------------------------------------------------
normal_mixture<-function(n,p){
  x1<-rnorm(n,0,1)
  x2<-rnorm(n,3,1)
  z<-rep(0,n)
  u<-runif(n)
  for(i in 1:n){
    if(u[i]<p){
      z[i]<-x1[i]
    }else{
      z[i]<-x2[i]
    }
  }
  return(z)
}

## ----echo=FALSE---------------------------------------------------------------
dmixnorm <- function(x, p1) {
  dens1 <- p1 * dnorm(x, mean = 0, sd = 1)
  dens2 <- (1 - p1) * dnorm(x, mean = 3, sd = 1)
  return(dens1 + dens2)
}
hist(normal_mixture(1000, 0.5), breaks = 30, freq = FALSE, main = "p1=0.5")
curve(dmixnorm(x, 0.5), add = TRUE, col = "red", lwd = 2)

## ----echo=FALSE---------------------------------------------------------------
hist(normal_mixture(1000, 0.25), breaks = 30, freq = FALSE, main = "p1=0.25")
curve(dmixnorm(x, 0.25), add = TRUE, col = "red", lwd = 2)

## ----echo=TRUE----------------------------------------------------------------
set.seed(123)
r <- 4
beta <- 2
n <- 1000
lambda <- rgamma(n, shape = r, rate = beta)
Y <- rexp(n, rate = lambda)

## -----------------------------------------------------------------------------
beta_33_cdf<-function(x){
  m <- 10000
  a <- runif(m, min=0, x)
  theta.hat <- mean(30*a^2*(1-a)^2)*x
}

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)
x<-c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9)
data<-matrix(rep(0,18),2)
for(i in 1:length(x)){
  data[1,i]<-beta_33_cdf(x[i])
  data[2,i]<-pbeta(x[i],3,3)
}
round(data,4)

## -----------------------------------------------------------------------------
n <- 10000

# 简单蒙特卡洛方法
U_simple <- runif(n)
theta_mc <- mean(exp(U_simple))

# 对偶变量法：先生成 n/2 个随机数，另一半为对应的对偶变量
U1 <- runif(n/2)
U2 <- 1 - U1
theta_pairs <- (exp(U1) + exp(U2)) / 2
theta_av <- mean(theta_pairs)

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)
theta_true <- exp(1) - 1
cat(theta_true, "\n")
n <- 10000
U <- runif(n)
X <- exp(U)
Y <- exp(1 - U)
cov_xy <- cov(X, Y)
var_sum_xy <- var(X + Y)
cat(cov_xy, "\n")
cat(var_sum_xy, "\n")
variance_simple_MC <- var(X)
cat(variance_simple_MC, "\n")
variance_duiou <- var_sum_xy / 4
cat(variance_duiou, "\n")
variance_reduction <- (variance_simple_MC - variance_duiou) / variance_simple_MC * 100
cat(variance_reduction, "%\n")

## -----------------------------------------------------------------------------
g <- function(x) {
  (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
}
f1 <- function(x) {
  exp(-(x - 1))
}
f2 <- function(x) {
  dnorm(x) / (1 - pnorm(1))
}

## ----echo=FALSE---------------------------------------------------------------
w1 <- function(x) { g(x) / f1(x) }
w2 <- function(x) { g(x) / f2(x) }

sample_f1 <- function(n) {
  rexp(n, rate = 1) + 1
}

sample_f2 <- function(n) {
  samples <- numeric(n)
  count <- 0
  while (count < n) {
    x <- rnorm(1)
    if (x > 1) {
      count <- count + 1
      samples[count] <- x
    }
  }
  samples
}

samples_f1 <- sample_f1(n)
samples_f2 <- sample_f2(n)

estimate_f1 <- mean(w1(samples_f1))
estimate_f2 <- mean(w2(samples_f2))

variance_f1 <- var(w1(samples_f1)) / n
variance_f2 <- var(w2(samples_f2)) / n

cat("f1(x)产生的方差:",variance_f1, "\n")
cat("f2(x)产生的方差:",variance_f2, "\n")

## -----------------------------------------------------------------------------
n<- c(10^4, 2*10^4, 4*10^4, 6*10^4, 8*10^4)
tn<- n* log(n)
an<- numeric(5)
set.seed(123) 
#快速排序
quick_sort <- function(n) {
  if (length(n) < 2) {
    return(n)
  } else {
    x <- n[1]
    left<- n[n<x]
    right<- n[n>x] 
    return(c(quick_sort(left), x, quick_sort(right)))
  }
}

for (i in 1:length(n)) {
  n0<- n[i]
  #进行1000次模拟
  times<- numeric(1000)  
  for (j in 1:1000) {
    n1 <- sample(1:n0, n0)  
    start<- Sys.time()  
    quick_sort(n1)  
    end<- Sys.time() 
    times[j] <- as.numeric(difftime(end, start, units = "secs"))  
  }
  an[i] <- mean(times)  
}

data <- data.frame(tn = tn, an = an)
model <- lm(an ~ tn, data = data)
summary(model)
ggplot(data, aes(x = tn, y = an)) +
  geom_point(color = 'blue') +  
  geom_smooth(method = "lm", col = "red") + 
  labs(title = "Regression of an on tn",
       x = "tn",
       y = "an")

## ----echo=FALSE---------------------------------------------------------------
# 更清晰的逆变换实现版本
stratified_IS_correct <- function(m = 10000, k = 5) {
  n <- m / k
  estimates <- numeric(k)
  vars <- numeric(k)
  
  # 重要分布的标准化常数
  C <- 1 - exp(-1)
  
  for (j in 1:k) {
    # 生成分层内的均匀随机数
    u_j <- runif(n, 0, 1)
    
    # 应用逆变换法生成重要分布样本
    # 重要分布的分布函数: F(x) = (1 - e^{-x})/C
    # 逆函数: x = -log(1 - u*C)
    
    # 将分层映射到重要分布
    u_layer <- (j-1)/k + u_j/k  # 分层内的均匀分布
    u_transformed <- (u_layer - (j-1)/k) * k  # 映射回[0,1]
    
    x <- -log(1 - u_transformed * C)
    
    # 计算重要比
    g_x <- exp(-x) / C  # 重要分布密度
    f_x <- exp(x) / (1 + x^2)  # 被积函数
    
    estimates[j] <- mean(f_x / g_x)
    vars[j] <- var(f_x / g_x) / n
  }
  
  theta_hat <- mean(estimates)
  se_hat <- sqrt(mean(vars) / k)
  
  return(list(estimate = theta_hat, se = se_hat, estimates = estimates))
}

# 测试正确实现
result_correct <- stratified_IS_correct()
cat("\n正确实现验证:\n")
cat("估计值:", result_correct$estimate, "\n")
cat("标准误差:", result_correct$se, "\n")

## ----echo=FALSE---------------------------------------------------------------
mu0 <- 500       # 原假设的总体均值
sigma <- 100     # 总体标准差
m <- 1000        # 模拟次数
mu <- seq(450, 650, 10)  # 备择假设均值序列
sample_sizes <- c(10, 20, 30, 40, 50)  # 不同样本量

# 初始化结果矩阵
power_matrix <- matrix(0, nrow = length(mu), ncol = length(sample_sizes))
colnames(power_matrix) <- paste0("n=", sample_sizes)

# 模拟计算功效
set.seed(123)  # 设置随机种子保证结果可重现
for (j in 1:length(sample_sizes)) {
  n <- sample_sizes[j]
  for (i in 1:length(mu)) {
    mu1 <- mu[i]
    # 重复模拟m次
    pvalues <- replicate(m, {
      x <- rnorm(n, mean = mu1, sd = sigma)  # 从备择分布生成样本
      ttest <- t.test(x, alternative = "greater", mu = mu0)  # 单侧t检验
      ttest$p.value
    })
    power_matrix[i, j] <- mean(pvalues <= 0.05)  # 计算功效
  }
}

power_df <- as.data.frame(power_matrix)
power_df$mu <- mu
power_long <- melt(power_df, id.vars = "mu", variable.name = "SampleSize", value.name = "Power")

# 绘制功效曲线
ggplot(power_long, aes(x = mu, y = Power, color = SampleSize, linetype = SampleSize)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = mu0, linetype = "dashed", color = "red", alpha = 0.7) +
  labs(title = "t检验功效曲线 (不同样本量)",
       x = "备择假设均值 (μ)",
       y = "检验功效 (1 - β)",
       color = "样本量",
       linetype = "样本量") +
  scale_x_continuous(breaks = seq(450, 650, 25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        legend.position = "right")

## ----echo=FALSE---------------------------------------------------------------
set.seed(123) # 保证结果可重现
n <- 20 # 样本量
B <- 10000 # 蒙特卡罗重复次数
df_chisq <- 2 # 卡方分布自由度
true_mean <- df_chisq # χ²(2)的真实均值
conf_level <- 0.95
alpha <- 1 - conf_level
coverage <- numeric(B)
for (i in 1:B) {
  sample_data <- rchisq(n, df = df_chisq)
  sample_mean <- mean(sample_data)
  sample_sd <- sd(sample_data)
  t_critical <- qt(1 - alpha/2, df = n-1)
  margin_error <- t_critical * sample_sd / sqrt(n)
  lower_bound <- sample_mean - margin_error
  upper_bound <- sample_mean + margin_error
  coverage[i] <- (lower_bound <= true_mean) & (true_mean <= upper_bound)
}
empirical_coverage <- mean(coverage)

cat("蒙特卡罗模拟结果 (B =", B, "次重复):\n")
cat("真实均值:", true_mean, "\n")
cat("理论置信水平:", conf_level, "\n")
cat("经验覆盖率:", round(empirical_coverage, 4), "\n")
cat("覆盖率偏差:", round(empirical_coverage - conf_level, 4), "\n")
se_coverage <- sqrt(empirical_coverage * (1 - empirical_coverage) / B)
cat("标准误差:", round(se_coverage, 5), "\n")

ci_lower <- empirical_coverage - 1.96 * se_coverage
ci_upper <- empirical_coverage + 1.96 * se_coverage
cat("经验覆盖率的95%置信区间: [",
round(ci_lower, 4), ", ", round(ci_upper, 4), "]\n", sep = "")

## ----echo=FALSE---------------------------------------------------------------
hist(coverage, breaks = 50, probability = TRUE,
main = "t区间覆盖率分布 (χ²(2)数据)",
xlab = "覆盖率", col = "lightblue")
abline(v = conf_level, col = "red", lwd = 2, lty = 2)
legend("topright", legend = c("理论水平0.95"),
col = "red", lty = 2, lwd = 2)

cat("\n覆盖率统计摘要:\n")
cat("最小值:", min(coverage), "\n")
cat("最大值:", max(coverage), "\n")
cat("标准差:", sd(coverage), "\n")

## ----echo=FALSE,warning=FALSE-------------------------------------------------
# 设置参数
N_sim <- 10000  # 模拟次数
alpha <- 0.05   # 名义显著性水平
sample_sizes <- c(10, 30, 50, 100)  # 不同的样本大小

# 定义分布及其参数
distributions <- list(
  "Chi-squared(1)" = list(rfunc = rchisq, df = 1, mean = 1),
  "Uniform(0,2)" = list(rfunc = runif, min = 0, max = 2, mean = 1),
  "Exponential(1)" = list(rfunc = rexp, rate = 1, mean = 1)
)

# 初始化结果数据框
results <- data.frame()

# 执行蒙特卡罗模拟
for (dist_name in names(distributions)) {
  dist <- distributions[[dist_name]]
  for (n in sample_sizes) {
    p_values <- numeric(N_sim)
    
    for (i in 1:N_sim) {
      # 从当前分布生成样本
      if (dist_name == "Chi-squared(1)") {
        sample <- dist$rfunc(n, df = dist$df)
      } else if (dist_name == "Uniform(0,2)") {
        sample <- dist$rfunc(n, min = dist$min, max = dist$max)
      } else if (dist_name == "Exponential(1)") {
        sample <- dist$rfunc(n, rate = dist$rate)
      }
      
      # 执行单样本t检验（检验H0: μ = μ0）
      test_result <- t.test(sample, mu = dist$mean)
      p_values[i] <- test_result$p.value
    }
    
    # 计算经验Ⅰ型错误率
    empirical_error_rate <- mean(p_values < alpha)
    
    # 将结果添加到数据框
    results <- rbind(results, data.frame(
      Distribution = dist_name,
      SampleSize = n,
      EmpiricalErrorRate = empirical_error_rate,
      NominalAlpha = alpha
    ))
  }
}

# 显示结果
print(results)

# 可视化结果
ggplot(results, aes(x = SampleSize, y = EmpiricalErrorRate, color = Distribution)) +
  geom_point() +
  geom_line() +
  geom_hline(yintercept = alpha, linetype = "dashed", color = "red") +
  labs(title = "经验Ⅰ型错误率 vs 样本大小",
       x = "样本大小",
       y = "经验Ⅰ型错误率",
       color = "分布") +
  theme_minimal()

## -----------------------------------------------------------------------------
set.seed(123)
N <- 1000
num_null <- 950
num_alt <- 50
alpha <- 0.1
m_replicates <- 10000

results <- matrix(0, nrow = m_replicates, ncol = 6)
colnames(results) <- c("FWER_Bonf", "FDR_Bonf", "TPR_Bonf", "FWER_BH", "FDR_BH", "TPR_BH")

for (i in 1:m_replicates) {
  # 生成p值：前950个为零假设（均匀分布），后50个为备择假设（Beta(0.1,1)）
  p_vals <- c(runif(num_null), rbeta(num_alt, 0.1, 1))
  
  # 真实情况标签：TRUE表示零假设，FALSE表示备择假设
  truth <- c(rep(TRUE, num_null), rep(FALSE, num_alt))
  
  # Bonferroni校正
  p_bonf <- p.adjust(p_vals, method = "bonferroni")
  # B-H校正 (FDR)
  p_bh <- p.adjust(p_vals, method = "BH")
  
  # 判断是否拒绝原假设 (校正后p值 < alpha)
  reject_bonf <- p_bonf < alpha
  reject_bh <- p_bh < alpha
  
  # 计算FWER: 至少犯一次I类错误的概率 (本次模拟中是否有零假设被错误拒绝)
  # 对于Bonferroni
  FWER_bonf <- any(reject_bonf[truth])
  # 对于B-H
  FWER_bh <- any(reject_bh[truth])
  
  # 计算FDR: 错误发现数 / 总拒绝数 (如果总拒绝数为0，则FDR定义为0)
  # 对于Bonferroni
  V_bonf <- sum(reject_bonf & truth) # 错误拒绝的零假设数 (假阳性)
  R_bonf <- sum(reject_bonf) # 总拒绝数
  FDR_bonf <- ifelse(R_bonf > 0, V_bonf / R_bonf, 0)
  # 对于B-H
  V_bh <- sum(reject_bh & truth)
  R_bh <- sum(reject_bh)
  FDR_bh <- ifelse(R_bh > 0, V_bh / R_bh, 0)
  
  # 计算TPR (Power): 正确拒绝的备择假设数 / 总备择假设数
  # 对于Bonferroni
  T_bonf <- sum(reject_bonf & !truth)
  TPR_bonf <- T_bonf / num_alt
  # 对于B-H
  T_bh <- sum(reject_bh & !truth)
  TPR_bh <- T_bh / num_alt
  
  results[i, ] <- c(FWER_bonf, FDR_bonf, TPR_bonf, FWER_bh, FDR_bh, TPR_bh)
}

final_results <- colMeans(results)

result_table <- matrix(final_results, nrow = 3, ncol = 2, byrow = FALSE,
                       dimnames = list(c("FWER", "FDR", "TPR"),
                                       c("Bonferroni correction", "B-H correction")))

print(result_table)

## -----------------------------------------------------------------------------
set.seed(123)
time_h<-c(3,5,7,18,43,85,91,98,100,130,230,487)
mle<-1/mean(time_h)
bootstrap_lambda<-function(data,i) {
  sample<-data[i]
  return(1/mean(sample))
}
results<-boot(data=time_h,statistic=bootstrap_lambda,R=10000)
bias<-mean(results$t)-mle
std<-sd(results$t)

## -----------------------------------------------------------------------------
sigma <- cov(scor)
lambda <- eigen(sigma)$values
theta <- lambda[1]/sum(lambda)
#cat("原始数据的theta估计值:", theta, "\n")

n <- nrow(scor)
bootstrap_theta <- function(data,i){
  sample_data <- data[i, ]
  sample_cov <- cov(sample_data)
  sample_lambda <- eigen(sample_cov)$values
  sample_theta <- sample_lambda[1]/sum(sample_lambda)
  return(sample_theta)
}

set.seed(123)
results <- boot(data = scor, statistic = bootstrap_theta, R = 10000)
bias <- mean(results$t) - theta
std<-sd(results$t)

## -----------------------------------------------------------------------------
sigma<-cov(scor)
lambda<-eigen(sigma)$values
theta<-lambda[1]/sum(lambda)
n<-nrow(scor)
theta_jackknife<-numeric(n)
for(i in 1:n){
  sigma<-cov(scor[-i,])
  lambda<-eigen(sigma)$values
  theta_jackknife[i]<-lambda[1]/sum(lambda)
}
bias<-(n-1)*(mean(theta_jackknife)-theta)
se<-sqrt((n-1)*mean(theta_jackknife-mean(theta_jackknife)^2))

## -----------------------------------------------------------------------------
data(ironslag)

x <- ironslag$chemical
y <- ironslag$magnetic

n <- length(y)
indices <- t(combn(n, 2))
total_pairs <- nrow(indices)

error_sq_matrix <- matrix(NA, nrow = total_pairs, ncol = 4)

for (pair in 1:total_pairs) {
  test_index <- indices[pair, ]
  train_index <- (1:n)[-test_index]
  
  x_train <- x[train_index]
  y_train <- y[train_index]
  x_test <- x[test_index]
  y_test <- y[test_index]
  
  # --- 模型 1: 线性模型 ---
  lm1_model <- lm(y_train ~ x_train)
  y1_pred <- predict(lm1_model, newdata = data.frame(x_train = x_test))
  error1_sq <- (y_test - y1_pred)^2
  
  # --- 模型 2: 二次模型 ---
  lm2_model <- lm(y_train ~ x_train + I(x_train^2))
  y2_pred <- predict(lm2_model, newdata = data.frame(x_train = x_test))
  error2_sq <- (y_test - y2_pred)^2
  
  # --- 模型 3: 指数模型 (在原始尺度上计算误差) ---
  lm3_model <- lm(log(y_train) ~ x_train)
  y3_pred <- exp(predict(lm3_model, newdata = data.frame(x_train = x_test)))
  error3_sq <- (y_test - y3_pred)^2
  
  # --- 模型 4: 对数-对数模型 (在原始尺度上计算误差) ---
  lm4_model <- lm(log(y_train) ~ log(x_train))
  y4_pred <- exp(predict(lm4_model, newdata = data.frame(x_train = x_test)))
  error4_sq <- (y_test - y4_pred)^2
  
  # 将本次测试对的两个误差平方存储起来
  error_sq_matrix[pair, ] <- c(sum(error1_sq), sum(error2_sq), sum(error3_sq), sum(error4_sq))
}

# 计算每个模型的总平均预测误差平方 (MSPE)
mspe_ltocv <- colSums(error_sq_matrix) / (total_pairs * 2)

## ----echo=FALSE---------------------------------------------------------------
names(mspe_ltocv) <- c("Linear", "Quadratic", "Exponential", "Log-Log")

cat("Leave-Two-Out Cross-Validation Results (MSPE):\n")
print(mspe_ltocv)

## -----------------------------------------------------------------------------
# 蒙特卡洛模拟：三种Bootstrap置信区间的覆盖概率研究
set.seed(123)
n_sim <- 1000
n <- 30
B <- 999
true_mean <- 0
true_sd <- 1
alpha <- 0.05

results <- matrix(0, nrow = n_sim, ncol = 9)
colnames(results) <- c("normal_cover", "normal_miss_left", "normal_miss_right",
                      "basic_cover", "basic_miss_left", "basic_miss_right",
                      "percentile_cover", "percentile_miss_left", "percentile_miss_right")

# 进行蒙特卡洛模拟
for(i in 1:n_sim) {
  sample_data <- rnorm(n, mean = true_mean, sd = true_sd)
  sample_mean <- mean(sample_data)
  
  bootstrap_means <- numeric(B)
  for(b in 1:B) {
    bootstrap_sample <- sample(sample_data, n, replace = TRUE)
    bootstrap_means[b] <- mean(bootstrap_sample)
  }
  
  se <- sd(bootstrap_means)
  
  # 1. 标准正态Bootstrap置信区间
  normal_ci <- sample_mean + c(-1, 1) * qnorm(1 - alpha/2) * se
  normal_cover <- as.numeric(true_mean >= normal_ci[1] & true_mean <= normal_ci[2])
  normal_miss_left <- as.numeric(true_mean < normal_ci[1])
  normal_miss_right <- as.numeric(true_mean > normal_ci[2])
  
  # 2. 基本Bootstrap置信区间
  basic_ci <- 2 * sample_mean - quantile(bootstrap_means, c(1 - alpha/2, alpha/2))
  basic_cover <- as.numeric(true_mean >= basic_ci[1] & true_mean <= basic_ci[2])
  basic_miss_left <- as.numeric(true_mean < basic_ci[1])
  basic_miss_right <- as.numeric(true_mean > basic_ci[2])
  
  # 3. 百分位Bootstrap置信区间
  percentile_ci <- quantile(bootstrap_means, c(alpha/2, 1 - alpha/2))
  percentile_cover <- as.numeric(true_mean >= percentile_ci[1] & true_mean <= percentile_ci[2])
  percentile_miss_left <- as.numeric(true_mean < percentile_ci[1])
  percentile_miss_right <- as.numeric(true_mean > percentile_ci[2])
  
  results[i, ] <- c(normal_cover, normal_miss_left, normal_miss_right,
                   basic_cover, basic_miss_left, basic_miss_right,
                   percentile_cover, percentile_miss_left, percentile_miss_right)
}

coverage_probs <- colMeans(results)

## ----echo=FALSE---------------------------------------------------------------
# 准备绘图数据
plot_data <- data.frame(
  Method = rep(c("标准正态", "基本", "百分位"), each = 3),
  Type = rep(c("覆盖概率", "左偏比例", "右偏比例"), 3),
  Value = c(coverage_probs[1:3], coverage_probs[4:6], coverage_probs[7:9])
)

# 绘制覆盖概率比较图
ggplot(plot_data[plot_data$Type == "覆盖概率", ], 
       aes(x = Method, y = Value, fill = Method)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
  labs(title = "三种Bootstrap置信区间的覆盖概率比较",
       y = "覆盖概率", x = "方法") +
  theme_minimal() +
  ylim(0, 1)

# 绘制偏差比例比较图
bias_data <- plot_data[plot_data$Type != "覆盖概率", ]
ggplot(bias_data, aes(x = Method, y = Value, fill = Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "置信区间左偏和右偏比例比较",
       y = "比例", x = "方法") +
  theme_minimal()

# 输出详细的统计摘要
summary_df <- data.frame(
  方法 = c("标准正态Bootstrap", "基本Bootstrap", "百分位Bootstrap"),
  覆盖概率 = coverage_probs[c(1,4,7)],
  左偏比例 = coverage_probs[c(2,5,8)],
  右偏比例 = coverage_probs[c(3,6,9)],
  总偏差比例 = coverage_probs[c(2,5,8)] + coverage_probs[c(3,6,9)]
)
print(summary_df)

## -----------------------------------------------------------------------------
# 指数分布参数λ的Bootstrap模拟研究
set.seed(123)

lambda_true <- 2
sample_sizes <- c(5, 10, 20)
B <- 1000
m <- 1000

results <- matrix(NA, nrow = length(sample_sizes), ncol = 6)
colnames(results) <- c("n", "Theoretical_Bias", "Bootstrap_Bias", 
                      "Theoretical_SE", "Bootstrap_SE", "Relative_Error_SE")
rownames(results) <- paste("n =", sample_sizes)

theoretical_values <- function(lambda, n) {
  bias <- lambda / (n - 1)
  se <- lambda * n / ((n - 1) * sqrt(n - 2))
  return(c(bias = bias, se = se))
}

for (i in 1:length(sample_sizes)) {
  n <- sample_sizes[i]
  
  bootstrap_biases <- numeric(m)
  bootstrap_ses <- numeric(m)
  
  for (j in 1:m) {
    original_sample <- rexp(n, rate = lambda_true)
    lambda_mle <- 1 / mean(original_sample)
    
    bootstrap_lambdas <- numeric(B)
    for (b in 1:B) {
      bootstrap_sample <- sample(original_sample, size = n, replace = TRUE)
      bootstrap_lambdas[b] <- 1 / mean(bootstrap_sample)
    }
    
    bootstrap_biases[j] <- mean(bootstrap_lambdas) - lambda_mle
    bootstrap_ses[j] <- sd(bootstrap_lambdas)
  }
  
  mean_bootstrap_bias <- mean(bootstrap_biases)
  mean_bootstrap_se <- mean(bootstrap_ses)
  
  theoretical <- theoretical_values(lambda_true, n)
  
  results[i, ] <- c(n, theoretical["bias"], mean_bootstrap_bias, 
                   theoretical["se"], mean_bootstrap_se,
                   abs(mean_bootstrap_se - theoretical["se"]) / theoretical["se"])
}

## ----echo=FALSE---------------------------------------------------------------
cat("\n=== 模拟结果汇总 ===\n")
print(round(results, 4))

cat("\n=== 结果分析与评论 ===\n")
for (i in 1:length(sample_sizes)) {
  n <- sample_sizes[i]
  theoretical_bias <- results[i, "Theoretical_Bias"]
  bootstrap_bias <- results[i, "Bootstrap_Bias"]
  cat(sprintf("   n=%2d: 理论偏差=%.4f, Bootstrap偏差=%.4f, 差异=%.4f\n", 
              n, theoretical_bias, bootstrap_bias, bootstrap_bias - theoretical_bias))
}

for (i in 1:length(sample_sizes)) {
  n <- sample_sizes[i]
  theoretical_se <- results[i, "Theoretical_SE"]
  bootstrap_se <- results[i, "Bootstrap_SE"]
  relative_error <- results[i, "Relative_Error_SE"]
  cat(sprintf("   n=%2d: 理论SE=%.4f, Bootstrap SE=%.4f, 相对误差=%.2f%%\n", 
              n, theoretical_se, bootstrap_se, relative_error * 100))
}

# 可视化结果
par(mfrow = c(1, 2))

# 偏差比较图
plot(sample_sizes, results[, "Theoretical_Bias"], type = "b", col = "red", 
     pch = 16, ylim = range(results[, c("Theoretical_Bias", "Bootstrap_Bias")]),
     xlab = "样本量 n", ylab = "偏差", main = "Bootstrap偏差与理论偏差比较")
lines(sample_sizes, results[, "Bootstrap_Bias"], type = "b", col = "blue", pch = 17)
legend("topright", legend = c("理论偏差", "Bootstrap偏差"), 
       col = c("red", "blue"), pch = 16:17)

# 标准误差比较图
plot(sample_sizes, results[, "Theoretical_SE"], type = "b", col = "red", 
     pch = 16, ylim = range(results[, c("Theoretical_SE", "Bootstrap_SE")]),
     xlab = "样本量 n", ylab = "标准误差", main = "Bootstrap SE与理论SE比较")
lines(sample_sizes, results[, "Bootstrap_SE"], type = "b", col = "blue", pch = 17)
legend("topright", legend = c("理论SE", "Bootstrap SE"), 
       col = c("red", "blue"), pch = 16:17)

## -----------------------------------------------------------------------------
set.seed(123)
x <- as.vector(chickwts$weight[chickwts$feed == "soybean"])
y <- as.vector(chickwts$weight[chickwts$feed == "linseed"])
R <- 999
z <- c(x, y)
K <- 1:26
D <- numeric(R)
t0 <- cvm_test(x, y)[1]
for (i in 1:R) {
  k <- sample(K, size = 14, replace = FALSE)
  x1 <- z[k]
  y1 <- z[-k]
  D[i] <- cvm_test(x1, y1)[1]
}
p <- mean(c(t0, D) >= t0)

## -----------------------------------------------------------------------------
# 原始的 Count Five 检验函数
count5test <- function(x, y) {
  x <- x - mean(x)
  y <- y - mean(y)
  extreme_x <- sum(abs(x) > max(abs(y)))
  extreme_y <- sum(abs(y) > max(abs(x)))
  
  # 如果任一组的极端点数量达到5，则拒绝原假设（方差相等）
  return(max(extreme_x, extreme_y) >= 5)
}

# 模拟估计经验I类错误率，在原假设（方差相等）下进行模拟，估计错误拒绝原假设的概率
set.seed(123)
n1 <- 20
n2 <- 30
mu1 <- mu2 <- 0
sigma1 <- sigma2 <- 1
m <- 10000

alphahat_original <- mean(replicate(m, expr = {
  x <- rnorm(n1, mu1, sigma1)
  y <- rnorm(n2, mu2, sigma2)
  count5test(x, y)
}))

print(paste("经验I类错误率 (n1=20, n2=30):", alphahat_original))

## -----------------------------------------------------------------------------
# 定义基于最大极端点数的置换检验函数
count5_permutation_test <- function(x, y, R = 999) {
  # 计算原始数据的检验统计量
  extreme_x <- sum(abs(x - mean(x)) > max(abs(y - mean(y))))
  extreme_y <- sum(abs(y - mean(y)) > max(abs(x - mean(x))))
  stat_original <- max(extreme_x, extreme_y)
  
  n1 <- length(x)
  n2 <- length(y)
  combined <- c(x, y)
  count_extreme <- numeric(R)
  
  # 进行R次置换
  for (i in 1:R) {
    # 随机打乱合并后的数据索引
    index <- sample(n1 + n2, size = n1 + n2, replace = FALSE)
    # 将打乱后的数据分为两组，保持原始样本量
    x_perm <- combined[index[1:n1]]
    y_perm <- combined[index[(n1 + 1):(n1 + n2)]]
    
    # 计算每次置换的统计量
    extreme_x_perm <- sum(abs(x_perm - mean(x_perm)) > max(abs(y_perm - mean(y_perm))))
    extreme_y_perm <- sum(abs(y_perm - mean(y_perm)) > max(abs(x_perm - mean(x_perm))))
    count_extreme[i] <- max(extreme_x_perm, extreme_y_perm)
  }
  
  # 计算p值: (统计量大于等于原始值的次数 + 1) / (总置换次数 + 1)
  p_value <- (sum(count_extreme >= stat_original) + 1) / (R + 1)
  return(p_value)
}

## -----------------------------------------------------------------------------
# 模拟估计置换检验的经验I类错误率
set.seed(123)
alpha_nominal <- 0.05

m_perm <- 1000
R_perm <- 199

alphahat_permutation <- mean(replicate(m_perm, expr = {
  x <- rnorm(n1, mu1, sigma1)
  y <- rnorm(n2, mu2, sigma2)
  p_val <- count5_permutation_test(x, y, R = R_perm)
  # 如果p值小于名义水平，则拒绝原假设
  return(p_val < alpha_nominal)
}))

print(paste("置换检验的经验I类错误率 (n1=20, n2=30, alpha=", alpha_nominal, "):", alphahat_permutation))

## -----------------------------------------------------------------------------
# 定义标准Laplace分布的密度函数（取对数以避免数值下溢）
log_laplace_density <- function(x) {
  -abs(x) - log(2) # 等价于 log( (1/2) * exp(-abs(x)) )
}

# 定义随机游走Metropolis采样函数
rw_metropolis <- function(n_iter, sigma, initial_value = 0) {
  # 初始化
  chain <- numeric(n_iter)
  chain[1] <- initial_value
  accepted <- 0 # 用于计算接受率的计数器

  # 开始迭代
  for (i in 2:n_iter) {
    # 当前状态
    current_x <- chain[i - 1]

    # 从提议分布 N(current_x, sigma^2) 生成候选点
    candidate_x <- rnorm(1, mean = current_x, sd = sigma)

    # 计算对数接受概率（使用对数密度以避免数值问题）
    log_alpha <- log_laplace_density(candidate_x) - log_laplace_density(current_x)

    # 由于我们使用了对数，接受概率为 min(1, exp(log_alpha))
    if (log(runif(1)) < log_alpha) {
      # 接受候选点
      chain[i] <- candidate_x
      accepted <- accepted + 1
    } else {
      # 拒绝候选点，保留当前状态
      chain[i] <- current_x
    }
  }

  # 计算接受率
  acceptance_rate <- accepted / (n_iter - 1)

  # 返回链和接受率
  return(list(chain = chain, acceptance_rate = acceptance_rate))
}

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)
n_iter <- 10000
sigma_values <- c(sqrt(0.5), sqrt(2.5), sqrt(15))
names(sigma_values) <- c("方差=0.5", "方差=2.5", "方差=15")

results <- list()
for (name in names(sigma_values)) {
  sigma <- sigma_values[name]
  results[[name]] <- rw_metropolis(n_iter = n_iter, sigma = sigma, initial_value = 0)
}

## ----echo=FALSE---------------------------------------------------------------
acceptance_df <- data.frame(
  '提议分布方差' = names(sigma_values),
  '标准差(σ)' = round(sigma_values, 2),
  '接受率' = sapply(results, function(x) round(x$acceptance_rate, 3))
)
knitr::kable(acceptance_df, caption = "不同提议分布方差下的接受率")

## -----------------------------------------------------------------------------
gibbs<- function(n_samples) {
  n <- 10 
  x <- numeric(n_samples)
  y<- numeric(n_samples)
  y[1]<-0.5
  x[1]<-0.5
  for (i in 2:n_samples) {
    x1<-x[i-1]
    y1<-y[i-1]
    x1<- rbinom(1, n, y1)
    x[i]<-x1
    y[i]<- rbeta(1, x1+a,n-x1+ b)
  }
  return(data.frame(x,y))
}
    
gelman_rubin <- function(chains) {
  m <- ncol(chains)  
  n <- nrow(chains)
  means <- colMeans(chains)
  overall_mean <- mean(means)
  B <- n * var(means)  #序列间方差
  W <- mean(apply(chains, 2, var))  #序列内方差
  var_hat <- (n - 1) / n * W + B / n
  R_hat <- (var_hat / W)
  return(R_hat)
}
a <- 2     
b <- 3 
n_samples <- 10000
n_chains <- 4
k<-1
n<-10
chainsx<-chainsy<-matrix(NA, n_samples, n_chains)
for (i in 1:n_chains) {
  chainsx[,i]<-gibbs(n_samples)$x
  chainsy[,i]<-gibbs(n_samples)$y
}
R_hat_x<-rep(0,n_samples)
R_hat_y<-rep(0,n_samples)
repeat {
  k<-k+1
  if(k>n_samples){
    break
  }
  R_hat_x[k] <- gelman_rubin(chainsx[1:k,])
  R_hat_y[k] <- gelman_rubin(chainsy[1:k,])
}

## ----echo=FALSE---------------------------------------------------------------
plot(R_hat_x[1:n_samples],type='l')
plot(R_hat_y[1:n_samples],type='l')
par(mfrow=c(1, 2))
hist(chainsx[,1],breaks = seq(-0.5, n + 0.5, by = 1), probability = TRUE,main = "Histogram of x samples",xlab = "x", col = "lightblue", xlim = c(0, n))
hist(chainsy[,1], breaks = 30, probability = TRUE,main = "Histogram of y samples",xlab = "y", col = "lightgreen", xlim = c(0, 1))

## -----------------------------------------------------------------------------
# 练习11.6: Laplace分布的随机游走Metropolis采样器收敛诊断
# 测试不同提议分布方差
proposal_sds <- c(0.5, 1, 2, 4)
n_chains <- 4
n_iter <- 10000
burn_in <- 2000

# 存储多条链的结果
results_11_6 <- list()

for (sd in proposal_sds) {
  chains <- matrix(NA, nrow = n_iter, ncol = n_chains)
  acceptance_rates <- numeric(n_chains)
  
  # 运行多条链（不同初始值）
  for (chain in 1:n_chains) {
    initial_value <- rnorm(1, 0, 3)  # 分散的初始值
    result <- rw_metropolis(n_iter, sd, initial_value)
    chains[, chain] <- result$chain
    acceptance_rates[chain] <- result$acceptance_rate
  }
  
  # 计算Gelman-Rubin统计量（使用coda包）
  chains_mcmc <- mcmc.list(lapply(1:n_chains, function(i) {
    mcmc(chains[(burn_in+1):n_iter, i])
  }))
  
  gelman_result <- gelman.diag(chains_mcmc)
  gelman_plot <- gelman.plot(chains_mcmc, main = paste("标准差 =", sd))
  
  results_11_6[[as.character(sd)]] <- list(
    chains = chains_mcmc,
    gelman_rubin = gelman_result,
    acceptance_rate = mean(acceptance_rates),
    gelman_plot = gelman_plot
  )
}

## ----echo=FALSE---------------------------------------------------------------
# 显示11.6题结果
cat("练习11.6 - 不同提议分布标准差的Gelman-Rubin诊断:\n")
for (sd in proposal_sds) {
  rhat <- results_11_6[[as.character(sd)]]$gelman_rubin$psrf[1]
  cat(sprintf("标准差 %.1f: R-hat = %.4f (接受率: %.3f)\n", 
              sd, rhat, results_11_6[[as.character(sd)]]$acceptance_rate))
}

## -----------------------------------------------------------------------------
# 练习11.10: Gibbs采样器收敛诊断改进

# 改进的Gibbs采样函数，支持多链和不同初始值
gibbs_sampler <- function(n_samples, a = 2, b = 3, n = 10, 
                         initial_x = NULL, initial_y = NULL) {
  x <- numeric(n_samples)
  y <- numeric(n_samples)
  
  # 设置初始值
  if (is.null(initial_x)) initial_x <- rbinom(1, n, 0.5)
  if (is.null(initial_y)) initial_y <- rbeta(1, a, b)
  
  x[1] <- initial_x
  y[1] <- initial_y
  
  for (i in 2:n_samples) {
    # 从条件分布采样
    x[i] <- rbinom(1, n, y[i-1])
    y[i] <- rbeta(1, x[i] + a, n - x[i] + b)
  }
  
  return(data.frame(x = x, y = y))
}

# 运行多条Gibbs链
n_samples <- 10000
burn_in <- 2000
n_chains <- 4

chains_x <- matrix(NA, nrow = n_samples, ncol = n_chains)
chains_y <- matrix(NA, nrow = n_samples, ncol = n_chains)

for (chain in 1:n_chains) {
  # 使用不同的随机初始值
  initial_x <- rbinom(1, 10, runif(1))
  initial_y <- rbeta(1, 2, 3)
  
  result <- gibbs_sampler(n_samples, initial_x = initial_x, initial_y = initial_y)
  chains_x[, chain] <- result$x
  chains_y[, chain] <- result$y
}

# 转换为mcmc.list对象并丢弃预烧期
chains_x_mcmc <- mcmc.list(lapply(1:n_chains, function(i) {
  mcmc(chains_x[(burn_in+1):n_samples, i])
}))

chains_y_mcmc <- mcmc.list(lapply(1:n_chains, function(i) {
  mcmc(chains_y[(burn_in+1):n_samples, i])
}))

# Gelman-Rubin诊断
gelman_x <- gelman.diag(chains_x_mcmc)
gelman_y <- gelman.diag(chains_y_mcmc)

# 绘制收敛诊断图
par(mfrow = c(2, 2))
gelman.plot(chains_x_mcmc, main = "变量X的Gelman-Rubin图")
gelman.plot(chains_y_mcmc, main = "变量Y的Gelman-Rubin图")

## ----echo=FALSE---------------------------------------------------------------
# 显示11.10题结果
cat("\n练习11.10 - Gibbs采样器Gelman-Rubin诊断:\n")
cat(sprintf("变量X: R-hat = %.4f\n", gelman_x$psrf[1]))
cat(sprintf("变量Y: R-hat = %.4f\n", gelman_y$psrf[1]))

# 检查是否收敛（R-hat < 1.2）
cat(sprintf("变量X收敛: %s\n", ifelse(gelman_x$psrf[1] < 1.2, "是", "否")))
cat(sprintf("变量Y收敛: %s\n", ifelse(gelman_y$psrf[1] < 1.2, "是", "否")))

# 实时监控R-hat值（可选）
monitor_convergence <- function(chains, parameter_name) {
  n_iter <- nrow(chains)
  check_points <- seq(1000, n_iter, by = 1000)
  rhat_history <- numeric(length(check_points))
  
  for (i in seq_along(check_points)) {
    end_point <- check_points[i]
    sub_chains <- mcmc.list(lapply(1:ncol(chains), function(j) {
      mcmc(chains[1:end_point, j])
    }))
    rhat_history[i] <- gelman.diag(sub_chains)$psrf[1]
  }
  
  plot(check_points, rhat_history, type = "b", 
       xlab = "迭代次数", ylab = "R-hat", 
       main = paste(parameter_name, "收敛历史"))
  abline(h = 1.2, col = "red", lty = 2)
  abline(h = 1.1, col = "orange", lty = 2)
  abline(h = 1.01, col = "green", lty = 2)
}

# 监控收敛历史
par(mfrow = c(1, 2))
monitor_convergence(chains_x[(burn_in+1):n_samples, ], "变量X")
monitor_convergence(chains_y[(burn_in+1):n_samples, ], "变量Y")

## -----------------------------------------------------------------------------
# 实现重要性抽样函数
importance_sampling_alpha <- function(N, b1, b2, b3, f0, a = 0) {
  # 生成样本
  X1 <- rpois(N, lambda = 1)      # X1 ~ Poisson(1)
  X2 <- rexp(N, rate = 1)          # X2 ~ Exponential(1)
  X3 <- rbinom(N, size = 1, prob = 0.5)  # X3 ~ Bernoulli(0.5)
  
  # 计算逻辑回归概率 p(X)
  linear_combination <- a + b1*X1 + b2*X2 + b3*X3
  p_X <- 1 / (1 + exp(-linear_combination))
  
  # 指示函数 I(p(X) > f0)
  indicator <- as.numeric(p_X > f0)
  
  # 由于我们是从真实分布抽样，权重为1（普通蒙特卡洛方法）
  # 这里实际上就是标准的蒙特卡洛估计
  alpha_estimate <- mean(indicator)
  
  return(alpha_estimate)
}

## -----------------------------------------------------------------------------
# 设置参数
N <- 10^6
b1 <- 1
b2 <- 1
b3 <- -1
f0_values <- c(0.1, 0.01, 0.001, 0.0001)

# 计算每个f0对应的alpha
alpha_results <- numeric(length(f0_values))

for (i in 1:length(f0_values)) {
  alpha_results[i] <- importance_sampling_alpha(N, b1, b2, b3, f0_values[i])
}

# 创建结果数据框
results_df <- data.frame(
  f0 = f0_values,
  alpha = alpha_results,
  neg_log_f0 = -log(f0_values)
)

print(results_df)

## -----------------------------------------------------------------------------
ggplot(results_df, aes(x = neg_log_f0, y = alpha)) +
  geom_point(size = 3, color = "steelblue") +
  geom_line(color = "red", linetype = "dashed") +
  labs(
    title = expression(paste("-log(", f[0], ") 关于 ", alpha, " 的关系")),
    x = expression(paste("-log(", f[0], ")")),
    y = expression(alpha),
    subtitle = "逻辑回归模型尾概率估计"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

## -----------------------------------------------------------------------------
c_vec <- c(4, 2, 9)
A_mat <- matrix(c(2, 1, 1,   # 第一个约束的系数
                  1, -1, 3), # 第二个约束的系数
                nrow = 2, byrow = TRUE) # 按行填充矩阵
b_vec <- c(2, 3)
result <- solveLP(cvec = c_vec, 
                  bvec = b_vec, 
                  Amat = A_mat, 
                  maximum = FALSE)
print(result)

## -----------------------------------------------------------------------------
u <- c(11, 8, 27, 13, 14, 0, 23, 10, 24, 2)
v <- c(12, 13, 28, 14, 17, 1, 24, 11, 25, 3)
n <- length(u)  # 样本量

log_likelihood <- function(lambda) {
  term <- exp(-lambda * u) - exp(-lambda * v)
  term <- pmax(term, 1e-10)  # 避免log(0)
  return(sum(log(term)))
}

gradient <- function(lambda) {
  exp_u <- exp(-lambda * u)
  exp_v <- exp(-lambda * v)
  numerator <- -u * exp_u + v * exp_v
  denominator <- exp_u - exp_v
  denominator <- pmax(denominator, 1e-10)  # 避免除以0
  return(sum(numerator / denominator))
}

hessian <- function(lambda) {
  exp_u <- exp(-lambda * u)
  exp_v <- exp(-lambda * v)
  numerator <- -u * exp_u + v * exp_v
  denominator <- exp_u - exp_v
  term1 <- (u^2 * exp_u + v^2 * exp_v) / denominator
  term2 <- numerator^2 / denominator^2
  return(-sum(term1 - term2))  # Hessian为负（似然函数凹）
}

newton_lambda <- 1.0  # 初始值
tol_newton <- 1e-6    # 收敛阈值
max_iter_newton <- 100
newton_history <- c(newton_lambda)  # 记录迭代历史

for (t in 1:max_iter_newton) {
  g <- gradient(newton_lambda)
  h <- hessian(newton_lambda)
  delta <- g / h  # 牛顿法更新方向
  newton_lambda <- newton_lambda - delta  # 更新参数
  newton_history <- c(newton_history, newton_lambda)
  if (abs(delta) < tol_newton) break
}


em_lambda <- 1.0
tol_em <- 1e-6
max_iter_em <- 100
em_history <- c(em_lambda)

for (t in 1:max_iter_em) {
  # E步：计算条件期望 E[X_i | 数据, λ]
  exp_u <- exp(-em_lambda * u)
  exp_v <- exp(-em_lambda * v)
  denominator <- exp_u - exp_v
  denominator <- pmax(denominator, 1e-10)  # 避免除以0
  numerator <- u * exp_u - v * exp_v
  E_X <- (1 / em_lambda) + numerator / denominator  # 截断指数分布的期望
  
  # M步：更新λ
  new_em_lambda <- n / sum(E_X)
  em_history <- c(em_history, new_em_lambda)
  if (abs(new_em_lambda - em_lambda) < tol_em) break
  em_lambda <- new_em_lambda
}

true_lambda <- newton_lambda

# 计算两种方法的误差
newton_error <- abs(newton_history - true_lambda)
em_error <- abs(em_history - true_lambda)

newton_error_filtered <- newton_error[newton_error > 0]
newton_model <- lm(log(newton_error_filtered) ~ seq_along(newton_error_filtered))

em_error_filtered <- em_error[em_error > 0]
em_model <- lm(log(em_error_filtered) ~ seq_along(em_error_filtered))

# 提取斜率（收敛速度）
newton_slope <- coef(newton_model)[2]
em_slope <- coef(em_model)[2]

## ----echo=FALSE---------------------------------------------------------------
cat("直接极大化（牛顿法）的MLE：", newton_lambda, "\n")
cat("EM算法的MLE：", em_lambda, "\n")

cat("牛顿法的收敛斜率（线性速度）：", newton_slope, "\n")
cat("EM算法的收敛斜率（线性速度）：", em_slope, "\n")

## -----------------------------------------------------------------------------
lapply1<-function(FUN,...,FUN.VALUE){
  inputs<-list(...) 
  Map(FUN, ...)|>vapply(identity,FUN.VALUE=FUN.VALUE)
}
x<-1:6
y<-5:10
result<-lapply1(function(a,b) a+b,x,y,FUN.VALUE=numeric(1))
result_matrix<-lapply1(function(a,b) c(sum=a+b,product=a*b),x,y,FUN.VALUE=numeric(2))

## ----echo=FALSE---------------------------------------------------------------
print(result)
print(result_matrix)

## ----warning=FALSE------------------------------------------------------------
fast_chisq1<-function(x, y){
  con_table<-table(x,y)
  row<-rowSums(con_table)
  col<-colSums(con_table)
  grand<-sum(con_table)
  expected<-outer(row,col)/grand
  observed<-as.numeric(con_table)
  expected<-as.numeric(expected)
  chisq_stat<-sum((observed-expected)^2/expected)
  return(chisq_stat)
}
fast_chisq2<-function(x,y){
  con_table<-table(x,y)
  E<-outer(rowSums(con_table),colSums(con_table))/sum(con_table)
  O<-con_table
  chisq_stat<-sum((O-E)^2/E)
  return(chisq_stat)
}
x<-c(1,2,2,3,1,3,2,1)
y<-c(2,2,3,1,1,3,2,3)
original<-chisq.test(table(x,y))$statistic
fast1<-fast_chisq1(x,y)
fast2<-fast_chisq2(x,y)

## ----echo=FALSE---------------------------------------------------------------
cat("原始函数结果:", original, "\n")
cat("简化版本结果:", fast1, "\n")
cat("数学定义结果:", fast2, "\n")

## ----warning=FALSE------------------------------------------------------------
fast_table<-function(x, y){
  x1<-sort(unique(x))
  y1<-sort(unique(y))
  result<-matrix(0L,nrow=length(x1),ncol=length(y1),dimnames=list(x1,y1))
  for(i in seq_along(x)){
    result[as.character(x[i]),as.character(y[i])]<-result[as.character(x[i]),as.character(y[i])]+1
  }
  return(result)
}
fast_chisq<-function(x,y){
  con_table<-fast_table(x, y)
  row<-rowSums(con_table)
  col<-colSums(con_table)
  grand<-sum(con_table)
  expected<-outer(row,col)/grand
  observed<-as.numeric(con_table)
  expected<-as.numeric(expected)
  chisq_stat<-sum((observed-expected)^2/expected)
  return(chisq_stat)
}
x<-c(1,2,2,3,1,3,2,1)
y<-c(2,2,3,1,1,3,2,3)
table_fast<-fast_table(x,y)
chisq_original<-chisq.test(table(x, y))$statistic
chisq_fast<-fast_chisq(x,y)

## ----echo=FALSE---------------------------------------------------------------
cat("自定义函数生成的列联表:")
print(table_fast)
cat("\n")
cat("内置函数计算的卡方统计量:", chisq_original, "\n")
cat("自定义函数计算的卡方统计量:", chisq_fast, "\n")

## -----------------------------------------------------------------------------
Rcpp::cppFunction('NumericVector mh_sampler(int n_iter, NumericVector y, double sigma) {
  // 将原log_posterior函数定义为lambda表达式
  auto log_posterior = [y](double theta) -> double {
    if (theta < 0 || theta > 1) return -INFINITY;
    NumericVector p(4);
    p[0] = 0.5 + theta / 4.0;
    p[1] = (1 - theta) / 4.0;
    p[2] = (1 - theta) / 4.0;
    p[3] = theta / 4.0;
    double log_lik = 0.0;
    for (int i = 0; i < 4; ++i) {
      log_lik += y[i] * log(p[i]);
    }
    return log_lik; // 去掉了log_prior部分
  };

  NumericVector theta_samples(n_iter);
  double theta_current = 0.5;
  int accept_count = 0;
  
  for (int t = 0; t < n_iter; ++t) {
    double theta_proposal = R::rnorm(theta_current, sigma);
    // 直接使用lambda表达式计算对数后验概率
    double log_alpha = log_posterior(theta_proposal) - log_posterior(theta_current);
    double alpha = (log_alpha > 0) ? 1.0 : exp(log_alpha);
    double u = R::runif(0, 1);
    if (u < alpha) {
      theta_current = theta_proposal;
      accept_count++;
    }
    theta_samples[t] = theta_current;
  }
  
  Rcpp::Rcout << "Acceptance rate: " << (double)accept_count / n_iter << std::endl;
  return theta_samples;
}')
y <- c(125, 18, 20, 34)
set.seed(123)
posterior_samples <- mh_sampler(n_iter = 10000, y = y, sigma = 0.05)
head(posterior_samples)

# 1. 绘制轨迹图（检查收敛性）
plot(posterior_samples, type = "l", main = "Trace plot of theta")

# 2. 绘制后验密度图
hist(posterior_samples, breaks=30, prob=TRUE, main="Posterior Distribution of theta")
lines(density(posterior_samples), col="blue", lwd=2)

# 3. 计算后验统计量（如均值、中位数、95%可信区间）
post_mean <- mean(posterior_samples)
post_median <- median(posterior_samples)
post_ci <- quantile(posterior_samples, c(0.025, 0.975))

cat("Posterior Mean:", post_mean, "\n")
cat("Posterior Median:", post_median, "\n")
cat("95% Credible Interval:", post_ci, "\n")

