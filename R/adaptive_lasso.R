# R/adaptive_lasso.R
#' Adaptive Lasso Regression with Coordinate Descent
#' 
#' @description Implements adaptive Lasso regression using coordinate descent algorithm.
#' Adaptive weights are derived from initial ridge regression estimates.
#' 
#' @param X Design matrix (n x p)
#' @param y Response vector (n x 1)  
#' @param lambda Regularization parameter
#' @param weights Optional adaptive weights (if NULL, computed from ridge regression)
#' @param max_iter Maximum number of iterations
#' @param tol Convergence tolerance
#' 
#' @return List containing estimated coefficients and optimization details
#' 
#' @examples
#' \dontrun{
#' # Compare with glmnet
#' library(glmnet)
#' set.seed(123)
#' X <- matrix(rnorm(100 * 10), 100, 10)
#' beta <- c(1, 2, rep(0, 8))
#' y <- X %*% beta + rnorm(100)
#' 
#' # Our implementation
#' our_fit <- adaptive_lasso(X, y, lambda = 0.1)
#' 
#' # glmnet implementation
#' glmnet_fit <- glmnet(X, y, alpha = 1, lambda = 0.1)
#' 
#' # Compare coefficients
#' cbind(our_fit$beta, as.numeric(coef(glmnet_fit))[-1])
#' }
#' 
#' @export
adaptive_lasso <- function(X, y, lambda, weights = NULL, max_iter = 1000, tol = 1e-6) {
  # 输入验证
  if (!is.matrix(X)) stop("X must be a matrix")
  if (!is.vector(y)) stop("y must be a vector") 
  if (nrow(X) != length(y)) stop("X and y dimensions don't match")
  
  n <- nrow(X); p <- ncol(X)
  
  # 标准化数据
  X_std <- scale(X)
  y_std <- scale(y, scale = FALSE)
  
  # 计算自适应权重（如果未提供）
  if (is.null(weights)) {
    # 使用岭回归获得初始估计
    ridge_fit <- .ridge_regression(X_std, y_std, lambda = 0.01)
    weights <- 1 / abs(ridge_fit$beta)
    weights[weights == Inf] <- 1e6  # 处理除零情况
  }
  
  # 坐标下降算法
  beta <- rep(0, p)
  for (iter in 1:max_iter) {
    beta_old <- beta
    
    for (j in 1:p) {
      # 计算偏残差
      r <- y_std - X_std[, -j, drop = FALSE] %*% beta[-j]
      
      # 软阈值更新
      xj <- X_std[, j]
      numerator <- sum(xj * r)
      denominator <- sum(xj^2)
      
      beta_j_unpenalized <- numerator / denominator
      threshold <- lambda * weights[j] / denominator
      
      beta[j] <- sign(beta_j_unpenalized) * max(0, abs(beta_j_unpenalized) - threshold)
    }
    
    # 检查收敛
    if (sqrt(sum((beta - beta_old)^2)) < tol) break
  }
  
  # 重建原始尺度下的系数
  X_sd <- apply(X, 2, sd)
  X_mean <- apply(X, 2, mean)
  y_mean <- mean(y)
  
  beta_original <- beta / X_sd
  intercept <- y_mean - sum(beta_original * X_mean)
  
  return(list(
    beta = c(intercept, beta_original),
    weights = weights,
    iterations = iter,
    converged = iter < max_iter
  ))
}

# 辅助函数：岭回归
.ridge_regression <- function(X, y, lambda) {
  p <- ncol(X)
  beta <- solve(crossprod(X) + lambda * diag(p), crossprod(X, y))
  return(list(beta = as.numeric(beta)))
}