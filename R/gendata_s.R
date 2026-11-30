#' Generate Synthetic Data for Multi-Study Elliptical Factor Regression
#'
#' @description
#' Generate multi-study high-dimensional response matrices \code{XList} and
#' confounded covariate matrices \code{ZList} under the multi-study elliptical
#' factor regression model with heavy-tailed noise.
#'
#' @param seed Integer random seed for generating sample-level realizations; default is 1.
#' @param nvec Integer vector of length S specifying sample sizes across studies;
#'   default is \code{c(150, 200, 180)}.
#' @param p Positive integer specifying the number of response variables; default is 500.
#' @param d_cov Positive integer specifying the number of covariates; default is 3.
#' @param q Positive integer specifying the number of study-shared factors; default is 3.
#' @param qs_vec Integer vector of length S specifying the number of study-specific factors;
#'   default is \code{c(2, 2, 2)}.
#' @param rho Numeric vector of length 2 specifying the signal strengths for shared and
#'   study-specific loading matrices; default is \code{c(0.5, 0.5)}.
#' @param sigma2_eps Numeric scalar or length-S vector of idiosyncratic noise variance
#'   parameters; default is \code{c(0.4, 0.6, 0.5)}.
#' @param nu Positive numeric degrees of freedom for the multivariate t-distributed
#'   idiosyncratic errors; default is 2.
#' @param struct_seed Integer random seed for generating the fixed structural parameters
#'   (\code{A_true}, \code{B_true_list}, \code{Beta_true}, and confounding mappings);
#'   default is 1.
#'
#' @return A list containing:
#' \describe{
#'   \item{XList}{A length-S list of study-centered response matrices (\code{n_s x p}).}
#'   \item{ZList}{A length-S list of study-centered covariate matrices (\code{n_s x d_cov}).}
#'   \item{Beta_true}{The true regression coefficient matrix (\code{d_cov x p}).}
#'   \item{A_true}{The true study-shared factor loading matrix (\code{p x q}).}
#'   \item{B_true_list}{A length-S list of true study-specific loading matrices (\code{p x q_s}).}
#'   \item{F_true_list}{A length-S list of true study-shared factor score matrices (\code{n_s x q}).}
#'   \item{H_true_list}{A length-S list of true study-specific factor score matrices (\code{n_s x q_s}).}
#' }
#' @export
generate_sim_data <- function(seed = 1, 
                              nvec = c(150, 200, 180), 
                              p = 500, 
                              d_cov = 3, 
                              q = 3, 
                              qs_vec = c(2, 2, 2), 
                              rho = c(0.5, 0.5), 
                              sigma2_eps = c(0.4, 0.6, 0.5), 
                              nu = 2,
                              struct_seed = 1) { 
  S <- length(nvec)
  if (length(sigma2_eps) == 1) sigma2_eps <- rep(sigma2_eps, S)
  
  set.seed(struct_seed)
  
  Ztmp_A <- matrix(stats::rnorm(p * q), p, q)
  Q_A <- qr.Q(qr(Ztmp_A))
  Q_A <- Q_A %*% Diag(sign(Q_A[1, ]))
  A_true <- Q_A * rho[1] * sqrt(p)
  
  B_true_list <- list()
  P_A <- Q_A %*% t(Q_A)
  I_minus_PA <- diag(p) - P_A
  
  for (s in 1:S) {
    qs <- qs_vec[s]
    Ztmp_B <- matrix(stats::rnorm(p * qs), p, qs)
    Ztmp_B_ortho <- I_minus_PA %*% Ztmp_B
    Q_Bs <- qr.Q(qr(Ztmp_B_ortho))
    Q_Bs <- Q_Bs %*% Diag(sign(Q_Bs[1, ]))
    B_true_list[[s]] <- Q_Bs * rho[2] * sqrt(p)
  }
  
  W_combined <- A_true
  for (s in 1:S) W_combined <- cbind(W_combined, B_true_list[[s]])
  svd_W <- svd(W_combined)
  rank_W <- sum(svd_W$d > 1e-8)
  U_W <- svd_W$u[, 1:rank_W, drop = FALSE]
  I_minus_PW <- diag(p) - tcrossprod(U_W)
  
  Beta_raw <- matrix(stats::runif(d_cov * p, -0.6, 0.6), nrow = d_cov, ncol = p)
  Beta_true <- Beta_raw %*% I_minus_PW
  
  Gamma_f_list <- list()
  Gamma_h_list <- list()
  for (s in 1:S) {
    qs <- qs_vec[s]
    Gf <- matrix(stats::runif(d_cov * q, -1, 1), nrow = d_cov, ncol = q)
    Gf <- sweep(Gf, 1, sqrt(rowSums(Gf^2)), "/") * (0.4 + 0.05 * (s - 1))
    
    Gh <- matrix(stats::runif(d_cov * qs, -1, 1), nrow = d_cov, ncol = qs)
    Gh <- sweep(Gh, 1, sqrt(rowSums(Gh^2)), "/") * (0.4 - 0.05 * (s - 1))
    
    Gamma_f_list[[s]] <- Gf
    Gamma_h_list[[s]] <- Gh
  }
  
  set.seed(seed)
  XList <- list(); ZList <- list(); F_true_list <- list(); H_true_list <- list()
  
  for (s in 1:S) {
    ns <- nvec[s]
    qs <- qs_vec[s]
    
    Zs_raw <- matrix(stats::rnorm(ns * d_cov), nrow = ns, ncol = d_cov)
    
    w_scale <- sqrt(stats::rchisq(ns, df = nu) / nu)
    F_tilde <- matrix(stats::rnorm(ns * q),  nrow = ns, ncol = q) 
    H_tilde <- matrix(stats::rnorm(ns * qs), nrow = ns, ncol = qs)
    Es      <- matrix(stats::rnorm(ns * p, sd = sqrt(sigma2_eps[s])), nrow = ns, ncol = p) / w_scale
    
    Fs <- Zs_raw %*% Gamma_f_list[[s]] + F_tilde
    Hs <- Zs_raw %*% Gamma_h_list[[s]] + H_tilde
    
    Xs_raw <- Zs_raw %*% Beta_true + Fs %*% t(A_true) + Hs %*% t(B_true_list[[s]]) + Es
    
    XList[[s]] <- scale(Xs_raw, center = TRUE, scale = FALSE)
    ZList[[s]] <- scale(Zs_raw, center = TRUE, scale = FALSE)
    F_true_list[[s]] <- scale(Fs, center = TRUE, scale = FALSE)
    H_true_list[[s]] <- scale(Hs, center = TRUE, scale = FALSE)
  }
  
  return(list(XList = XList, ZList = ZList, Beta_true = Beta_true,
              A_true = A_true, B_true_list = B_true_list,
              F_true_list = F_true_list, H_true_list = H_true_list))
}