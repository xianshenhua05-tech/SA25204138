// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
Rcpp::List bayes_lm_gibbs_arma(const arma::mat& X, const arma::vec& y, int n_iter, 
                               double a0 = 0.001, double b0 = 0.001,
                               Rcpp::Nullable<Rcpp::NumericVector> mu0 = R_NilValue, 
                               Rcpp::Nullable<Rcpp::NumericMatrix> Sigma0 = R_NilValue) {
  
  int n = X.n_rows;
  int p = X.n_cols;
  
  // 处理默认先验参数
  arma::vec mu0_vec(p);
  arma::mat Sigma0_mat(p, p);
  
  if (mu0.isNull()) {
    mu0_vec.zeros();
  } else {
    mu0_vec = Rcpp::as<arma::vec>(mu0);
  }
  
  if (Sigma0.isNull()) {
    Sigma0_mat = 100.0 * eye<mat>(p, p);
  } else {
    Sigma0_mat = Rcpp::as<arma::mat>(Sigma0);
  }
  
  // 预计算不变矩阵
  arma::mat XtX = X.t() * X;
  arma::vec Xty = X.t() * y;
  arma::mat Sigma0_inv = inv_sympd(Sigma0_mat);
  arma::vec Sigma0_inv_mu0 = Sigma0_inv * mu0_vec;
  
  // 初始化参数
  arma::vec beta = solve(XtX, Xty);
  arma::vec resid = y - X * beta;
  double sigma2 = as_scalar(resid.t() * resid) / (n - p);
  
  // 存储结果
  arma::mat beta_samples(n_iter, p);
  arma::vec sigma2_samples(n_iter);
  
  // Gibbs采样循环
  for (int i = 0; i < n_iter; ++i) {
    // 采样beta | sigma2, y
    arma::mat V = inv_sympd(Sigma0_inv + XtX / sigma2);
    arma::vec m = V * (Sigma0_inv_mu0 + Xty / sigma2);
    
    // 使用Cholesky分解进行多元正态采样
    arma::mat L = chol(V, "lower");
    beta = m + L * randn<vec>(p);
    
    // 采样sigma2 | beta, y
    resid = y - X * beta;
    double a1 = a0 + n / 2.0;
    double b1 = b0 + as_scalar(resid.t() * resid) / 2.0;
    
    // 使用Armadillo的Gamma分布采样（参数为形状和尺度）
    sigma2 = 1.0 / randg<double>(distr_param(a1, 1.0/b1));
    
    // 存储样本
    beta_samples.row(i) = beta.t();
    sigma2_samples(i) = sigma2;
  }
  
  return Rcpp::List::create(
    Rcpp::Named("beta_samples") = beta_samples,
    Rcpp::Named("sigma2_samples") = sigma2_samples
  );
}