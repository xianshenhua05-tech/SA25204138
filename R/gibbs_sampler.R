# R/gibbs_sampler.R
#' Bayesian Linear Regression using Gibbs Sampling
#' 
#' @description Implements Gibbs sampling for Bayesian linear regression model
#' using Rcpp for improved computational efficiency.
#' 
#' @param X Design matrix (n x p)
#' @param y Response vector (n x 1)
#' @param n_iter Number of MCMC iterations
#' @param a0 Prior shape parameter for inverse gamma prior on sigma2
#' @param b0 Prior scale parameter for inverse gamma prior on sigma2
#' @param mu0 Prior mean for beta (p x 1)
#' @param Sigma0 Prior covariance matrix for beta (p x p)
#' 
#' @return List containing:
#' \item{beta_samples}{Matrix of beta samples (n_iter x p)}
#' \item{sigma2_samples}{Vector of sigma2 samples (n_iter x 1)}
#' 
#' @examples
#' \dontrun{
#' # Generate sample data
#' set.seed(123)
#' n <- 100; p <- 3
#' X <- cbind(1, matrix(rnorm(n*(p-1)), n, p-1))
#' beta_true <- c(1, 2, -1)
#' y <- X %*% beta_true + rnorm(n)
#' 
#' # Run Gibbs sampler
#' result <- bayes_lm_gibbs(X, y, n_iter = 1000)
#' 
#' # Check posterior means
#' colMeans(result$beta_samples)
#' mean(result$sigma2_samples)
#' }
#' 
#' @export
bayes_lm_gibbs <- function(X, y, n_iter, a0 = 0.001, b0 = 0.001, 
                           mu0 = NULL, Sigma0 = NULL) {
  # 输入验证
  if (!is.matrix(X)) stop("X must be a matrix")
  if (!is.vector(y)) stop("y must be a vector")
  if (nrow(X) != length(y)) stop("X and y must have compatible dimensions")
  
  # 调用Rcpp函数
  result <- bayes_lm_gibbs_arma(X, y, n_iter, a0, b0, mu0, Sigma0)
  return(result)
}
