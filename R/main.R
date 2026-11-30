#' @useDynLib MultiEFR, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# -------------------------------------------------------------------------
# Helper Functions (Internal)
# -------------------------------------------------------------------------
#' @noRd
Diag <- function(vec) {
  q <- length(vec)
  if (q > 1) {
    y <- diag(vec)
  } else {
    y <- matrix(vec, 1, 1)
  }
  return(y)
}

#' @noRd
mat2list <- function(z_int, nvec) {
  zList_int <- list()
  istart <- 1
  for (i in seq_along(nvec)) {
    zList_int[[i]] <- z_int[istart:sum(nvec[1:i]), , drop = FALSE]
    istart <- istart + nvec[i]
  }
  return(zList_int)
}

#' @noRd
add_identifiability_fast <- function(H, B) {
  n <- nrow(H)
  q <- ncol(H)
  svdH <- svd(H, nu = q, nv = q)
  tB <- B %*% Diag(svdH$d[1:q]) %*% t(svdH$v) / sqrt(n)
  e_max <- apply(tB, 2, function(v) v[which.max(abs(v))])
  signB1 <- sign(e_max)
  signB1[signB1 == 0] <- 1
  tH <- sqrt(n) * svdH$u %*% Diag(signB1)
  tB <- tB %*% Diag(signB1)
  
  return(list(H = tH, B = tB))
}

# -------------------------------------------------------------------------
# Main Exported Function 1: Fit the Elliptical Factor Regression Model
# -------------------------------------------------------------------------
#' Fit the Elliptical Factor Regression Model
#'
#' @description
#' Fit the high-dimensional multi-study elliptical factor regression model using
#' full-sample two-stage projection-based regression and robust latent subspace extraction.
#'
#' @param XList A length-S list of numeric response matrices (n_s x p).
#' @param ZList A length-S list of numeric covariate matrices (n_s x d).
#' @param q Positive integer specifying the number of study-shared factors.
#' @param qs_vec Integer vector of length S specifying the number of study-specific factors.
#' @param lambda_val Non-negative ridge regularization parameter; default is 1e-6.
#' @param loads_method Method for shared loading aggregation: \code{"OP"} (default) or \code{"SP"}.
#' @param beta_est_method Method for regression coefficient estimation: \code{"Huber"} (default) or \code{"LS"}.
#' @param n_threads Positive integer specifying the number of OpenMP threads; default is 4.
#' @param sample_pairs Integer specifying the number of random pairs for Kendall's tau (0 uses subsampling); default is 0.
#' @param subsample_rate Numeric subsampling rate in (0, 1]; default is 1.
#' @param epsObj Positive convergence tolerance; default is 1e-6.
#' @param maxIter Positive integer specifying maximum iterations; default is 20.
#' @param verbose Logical indicating whether to print progress messages; default is TRUE.
#' @param seed Integer random seed for reproducibility; default is 1.
#'
#' @return A list containing estimated parameters \code{beta}, \code{beta_init}, \code{P_perp},
#'   \code{A}, \code{F}, \code{B}, \code{H}, \code{time_use}, and \code{Obj}.
#' @export
fit_EFR <- function(XList, ZList, q, qs_vec, lambda_val = 1e-6,
                    loads_method = c("OP", "SP"),
                    beta_est_method = c("Huber", "LS"), 
                    n_threads = 4, sample_pairs = 0, subsample_rate = 1,
                    epsObj = 1e-6, maxIter = 20, verbose = TRUE, seed = 1) {
  
  ## --- Input Validation --- ##
  if (!is.list(XList) || !is.list(ZList))
    stop("XList and ZList must be lists of numeric matrices.")
  
  S <- length(XList)
  if (S == 0) stop("XList must contain at least one matrix.")
  if (length(ZList) != S) stop("ZList must have the same length as XList.")
  if (length(qs_vec) != S) stop("qs_vec must have the same length as XList.")
  
  for (i in seq_len(S)) {
    Xi <- XList[[i]]
    Zi <- ZList[[i]]
    
    if (!is.matrix(Xi) || !is.matrix(Zi)) stop(sprintf("Both XList[[%d]] and ZList[[%d]] must be matrices.", i, i))
    if (!is.numeric(Xi) || !is.numeric(Zi)) stop(sprintf("Matrices at index %d must be numeric.", i))
    if (anyNA(Xi) || anyNA(Zi)) stop(sprintf("Matrices at index %d contain NA.", i))
    
    if (nrow(Xi) < 2) stop(sprintf("XList[[%d]] must have at least 2 rows.", i))
    if (nrow(Xi) != nrow(Zi)) stop(sprintf("Row dimensions mismatch at index %d.", i))
    if (i > 1 && ncol(Xi) != ncol(XList[[1]])) stop("All matrices in XList must have the same number of columns.")
    if (i > 1 && ncol(Zi) != ncol(ZList[[1]])) stop("All matrices in ZList must have the same number of columns.")
  }
  
  p     <- ncol(XList[[1]])
  d_cov <- ncol(ZList[[1]])
  
  if (length(q) != 1 || !is.numeric(q) || q <= 0 || q != round(q)) stop("q must be a positive integer.")
  if (q >= p) stop("q must be strictly smaller than p.")
  if (any(qs_vec <= 0) || any(qs_vec != round(qs_vec))) stop("All entries in qs_vec must be positive integers.")
  if (any(qs_vec + q >= p)) stop("For each study, q + q_s must be strictly smaller than p.")
  if (length(lambda_val) != 1 || !is.numeric(lambda_val) || lambda_val < 0) stop("lambda_val must be non-negative.")
  
  if (length(n_threads) != 1 || n_threads <= 0 || n_threads != round(n_threads)) stop("n_threads must be a positive integer.")
  if (length(epsObj) != 1 || epsObj <= 0) stop("epsObj must be a positive number.")
  if (length(maxIter) != 1 || maxIter <= 0 || maxIter != round(maxIter)) stop("maxIter must be a positive integer.")
  if (!is.logical(verbose) || length(verbose) != 1) stop("verbose must be TRUE or FALSE.")
  if (length(seed) != 1 || seed != round(seed)) stop("seed must be an integer.")
  
  shared_A_method    <- match.arg(loads_method)
  chosen_beta_method <- match.arg(beta_est_method)
  use_huber_flag     <- (chosen_beta_method == "Huber")
  
  nvec  <- sapply(XList, nrow)
  n_min <- min(nvec)
  
  if (sample_pairs == 0) {
    sample_method <- "subsample"
  } else {
    sample_method <- "sample_pairs"
    max_pairs     <- n_min * (n_min - 1) / 2
    
    if (length(sample_pairs) != 1 || !is.numeric(sample_pairs) || !is.finite(sample_pairs) ||
        sample_pairs != round(sample_pairs) || sample_pairs < 0) {
      stop("sample_pairs must be a single finite integer >= 0.")
    }
    if (sample_pairs > max_pairs) stop(paste0("sample_pairs must be <= ", max_pairs, "."))
    subsample_rate <- 1.0
  }
  
  cpp_sample_method <- switch(sample_method, subsample = 1L, sample_pairs = 2L)
  
  set.seed(seed)
  
  XList_centered <- lapply(XList, scale, scale = FALSE)
  ZList_centered <- lapply(ZList, scale, scale = FALSE)
  
  # Stage 1
  if (verbose) {
    cat(sprintf("[EFR] Full-sample factor-adjusted estimation via [%s] (Study-Specific Pilot)...\n",
                chosen_beta_method))
  }
  
  tic <- proc.time()
  
  beta_res <- EFR_estimate_beta_full_cpp(
    XList_centered  = XList_centered,
    ZList_centered  = ZList_centered,
    q               = as.integer(q),
    qs_vec          = as.integer(qs_vec),
    lambda_val      = lambda_val,
    use_huber       = use_huber_flag,
    subsample_rate  = subsample_rate,
    n_threads       = as.integer(n_threads),
    sampling_method = cpp_sample_method,
    sample_pairs    = as.integer(sample_pairs),
    verbose         = verbose
  )
  
  beta_final     <- beta_res$beta
  beta_init_list <- beta_res$beta_init
  P_perp_list    <- beta_res$P_perp
  
  # Stage 2 & Stage 3
  XList_residuals <- vector("list", S)
  for (s in seq_len(S)) {
    XList_residuals[[s]] <- XList_centered[[s]] - ZList_centered[[s]] %*% beta_final
  }
  
  if (verbose) {
    cat("[EFR] Extraction phase: Recovering latent spaces and Huber factor scores...\n")
  }
  
  if (shared_A_method == "OP") {
    space_raw <- EFR_extract_space_OP_cpp(
      XList_residuals = XList_residuals,
      q               = as.integer(q),
      qs_vec          = as.integer(qs_vec),
      subsample_rate  = subsample_rate,
      n_threads       = as.integer(n_threads),
      sampling_method = cpp_sample_method,
      sample_pairs    = as.integer(sample_pairs),
      epsObj          = epsObj,
      maxIter         = as.integer(maxIter),
      verbose         = verbose
    )
  } else {
    space_raw <- EFR_extract_space_SP_cpp(
      XList_residuals = XList_residuals,
      q               = as.integer(q),
      qs_vec          = as.integer(qs_vec),
      subsample_rate  = subsample_rate,
      n_threads       = as.integer(n_threads),
      sampling_method = cpp_sample_method,
      sample_pairs    = as.integer(sample_pairs),
      epsObj          = epsObj,
      maxIter         = as.integer(maxIter),
      verbose         = verbose
    )
  }
  
  if (is.null(space_raw$Obj)) space_raw$Obj <- 0
  
  toc <- proc.time()
  time_use <- toc[3] - tic[3]
  
  if (verbose) cat("[EFR] Performing identifiability alignment...\n")
  
  AFList      <- add_identifiability_fast(do.call(rbind, space_raw$F), space_raw$A)
  space_raw$A <- AFList$B
  space_raw$F <- mat2list(AFList$H, nvec = nvec)
  rm(AFList)
  
  for (s in seq_len(S)) {
    BHList           <- add_identifiability_fast(space_raw$H[[s]], space_raw$B[[s]])
    space_raw$B[[s]] <- BHList$B
    space_raw$H[[s]] <- BHList$H
  }
  rm(BHList)
  
  model_output <- list(
    beta      = beta_final,
    beta_init = beta_init_list,
    P_perp    = P_perp_list,
    A         = space_raw$A,
    F         = space_raw$F,
    B         = space_raw$B,
    H         = space_raw$H,
    time_use  = time_use,
    Obj       = space_raw$Obj
  )
  return(model_output)
}

# -------------------------------------------------------------------------
# Main Exported Function 2: Select Number of Factors
# -------------------------------------------------------------------------
#' Select the Number of Shared and Study-Specific Factors for EFR
#'
#' @description
#' Automatically estimate the number of study-shared factors and study-specific factors
#' via regularized eigenvalue ratio and aggregated pilot projector thresholding.
#'
#' @param XList A length-S list of numeric response matrices.
#' @param ZList A length-S list of numeric covariate matrices.
#' @param q_max Maximum number of total factors to probe per study; default is 10.
#' @param lambda_val Non-negative ridge regularization parameter; default is 1e-6.
#' @param beta_est_method Pilot regression method: \code{"Huber"} (default) or \code{"LS"}.
#' @param C_c Positive constant for the eigenvalue ratio regularization sequence; default is 0.002.
#' @param C_eta Positive constant for the projector eigenvalue threshold; default is 1.0.
#' @param c_reg Optional user-specified regularization constant; default is NULL.
#' @param eta_threshold Optional user-specified threshold in (0, 1); default is NULL.
#' @param min_specific_one Logical indicating whether to enforce at least 1 specific factor per study; default is FALSE.
#' @param n_threads Positive integer specifying OpenMP threads; default is 2.
#' @param sample_pairs Integer specifying random pairs for Kendall's tau (0 uses subsampling); default is 0.
#' @param subsample_rate Numeric subsampling rate in (0, 1]; default is 1.
#' @param verbose Logical indicating whether to print diagnostic messages; default is TRUE.
#' @param seed Optional integer random seed; default is NULL.
#'
#' @return A list containing \code{hq}, \code{hqs_vec}, \code{hqs_raw_vec}, \code{hq_total_vec},
#'   \code{beta_init}, \code{K0_list}, \code{eigvals_Pbar}, \code{eta_Np}, \code{c_sNp_vec}, and \code{eig_ratio_K}.
#' @export
selectFac.EFR <- function(XList, ZList, 
                          q_max = 10, 
                          lambda_val = 1e-6, 
                          beta_est_method = c("Huber", "LS"), 
                          C_c = 0.002,
                          C_eta = 1.0,
                          c_reg = NULL,
                          eta_threshold = NULL,
                          min_specific_one = FALSE,
                          n_threads = 2, sample_pairs = 0, subsample_rate = 1, 
                          verbose = TRUE, seed = NULL) {
  
  if (q_max < 1) stop("[selectFac.EFR] Error: q_max must be at least 1!")
  if (!is.list(XList) || !is.list(ZList)) stop("[selectFac.EFR] Error: XList and ZList must be lists of matrices.")
  if (length(XList) != length(ZList)) stop("[selectFac.EFR] Error: XList and ZList must have the same length S.")
  if (C_c <= 0 || C_eta <= 0) stop("[selectFac.EFR] Error: C_c and C_eta must be positive constants.")
  if (!is.logical(min_specific_one) || length(min_specific_one) != 1 || is.na(min_specific_one)) {
    stop("[selectFac.EFR] Error: min_specific_one must be a single logical value (TRUE or FALSE).")
  }
  
  chosen_beta_method <- match.arg(beta_est_method)
  
  if (!is.null(seed)) {
    if (length(seed) != 1 || !is.numeric(seed) || seed != round(seed)) {
      stop("seed must be an integer or NULL.")
    }
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      oldseed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", oldseed, envir = .GlobalEnv), add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
  }
  
  S     <- length(XList)
  nvec  <- sapply(XList, nrow)
  p     <- ncol(XList[[1]])
  d_cov <- ncol(ZList[[1]])
  N_tot <- sum(nvec)
  
  qd_probe <- min(p - 1, q_max)
  if (qd_probe < 1) stop("[selectFac.EFR] Error: p is too small for factor selection.")
  
  XList_centered <- lapply(XList, scale, scale = FALSE)
  ZList_centered <- lapply(ZList, scale, scale = FALSE)
  
  compute_kendall_mat <- function(Resid_mat) {
    if (sample_pairs == 0) {
      return(SK_subsample_fast_cpp_parallel(Resid_mat, rate = subsample_rate, n_threads = as.integer(n_threads)))
    } else {
      m_pairs <- if (sample_pairs == 1) as.integer(nrow(Resid_mat) * log(nrow(Resid_mat))) else as.integer(sample_pairs)
      return(SK_pair_MC_cpp_parallel(Resid_mat, m = m_pairs, n_threads = as.integer(n_threads)))
    }
  }
  
  # Stage 1
  if (verbose) {
    message("[EFR-Select] Stage 1: Full-sample pilot residuals & regularized ER selection for total dimensions...")
  }
  
  beta_init_list <- vector("list", S)
  K0_list        <- vector("list", S)
  eig0_list      <- vector("list", S)
  hq_total_vec   <- rep(NA_integer_, S)
  c_sNp_vec      <- rep(NA_real_, S)
  er_ratio_list  <- vector("list", S)
  
  for (s in seq_len(S)) {
    if (chosen_beta_method == "Huber") {
      beta_init_list[[s]] <- solve_multivariate_huber_ridge_cpp(
        list(ZList_centered[[s]]), list(XList_centered[[s]]), lambda_val
      )
    } else {
      reg_s <- (nvec[s] * lambda_val + 1e-10) * diag(d_cov)
      beta_init_list[[s]] <- solve(crossprod(ZList_centered[[s]]) + reg_s,
                                   crossprod(ZList_centered[[s]], XList_centered[[s]]))
    }
    
    Resid_s <- XList_centered[[s]] - ZList_centered[[s]] %*% beta_init_list[[s]]
    K0_s    <- compute_kendall_mat(Resid_s)
    K0_list[[s]] <- K0_s
    
    eig_res <- eigen(0.5 * (K0_s + t(K0_s)), symmetric = TRUE)
    eig0_list[[s]] <- eig_res
    
    m_s   <- min(nvec[s], p)
    c_sNp <- if (is.null(c_reg)) C_c * log(1 + m_s) / sqrt(m_s) else c_reg
    c_sNp_vec[s] <- c_sNp
    
    vals_s <- pmax(eig_res$values[1:(qd_probe + 1)], 0)
    er_s   <- (vals_s[1:qd_probe] + c_sNp) / (vals_s[2:(qd_probe + 1)] + c_sNp)
    er_ratio_list[[s]] <- er_s
    hq_total_vec[s]    <- which.max(er_s)
    
    if (verbose) {
      message(sprintf("   - Study %d: selected total hat_q_%d = %d (c_sNp = %.4f)",
                      s, s, hq_total_vec[s], c_sNp))
    }
  }
  
  # Stage 2
  if (verbose) {
    message("[EFR-Select] Stage 2: Constructing aggregated pilot projector and splitting (r, r_s)...")
  }
  
  P_breve <- matrix(0, p, p)
  for (s in seq_len(S)) {
    qs_hat  <- hq_total_vec[s]
    U_s     <- eig0_list[[s]]$vectors[, 1:qs_hat, drop = FALSE]
    P_s     <- tcrossprod(U_s)
    w_s     <- nvec[s] / N_tot
    P_breve <- P_breve + w_s * P_s
  }
  
  m_min  <- min(pmin(nvec, p))
  h_Np   <- log(1 + m_min) / sqrt(m_min)
  eta_Np <- if (is.null(eta_threshold)) min(0.5, C_eta * sqrt(h_Np)) else eta_threshold
  
  q_min        <- min(hq_total_vec)
  eigvals_Pbar <- eigen(0.5 * (P_breve + t(P_breve)), symmetric = TRUE, only.values = TRUE)$values[1:q_min]
  
  hr          <- sum(eigvals_Pbar > (1 - eta_Np))
  hrs_raw_vec <- hq_total_vec - hr
  
  if (min_specific_one) {
    hrs_vec <- pmax(1L, as.integer(hrs_raw_vec))
    if (verbose && any(hrs_raw_vec < 1)) {
      message(sprintf("   - [min_specific_one = TRUE] Clipped raw specific factors (%s) -> (%s)",
                      paste(hrs_raw_vec, collapse = ", "), paste(hrs_vec, collapse = ", ")))
    }
  } else {
    hrs_vec <- hrs_raw_vec
  }
  
  if (verbose) {
    message(sprintf("   - Shared factor dimension hat_r = %d (threshold > %.3f, eta_Np = %.3f, q_min = %d)", 
                    hr, 1 - eta_Np, eta_Np, q_min))
    message(sprintf("   - Specific factor dimensions hat_r_s = (%s)", paste(hrs_vec, collapse = ", ")))
  }
  
  return(list(
    hq           = hr,
    hqs_vec      = hrs_vec,
    hqs_raw_vec  = hrs_raw_vec,
    hq_total_vec = hq_total_vec,
    beta_init    = beta_init_list,
    K0_list      = K0_list,
    eigvals_Pbar = eigvals_Pbar,
    eta_Np       = eta_Np,
    c_sNp_vec    = c_sNp_vec,
    eig_ratio_K  = er_ratio_list
  ))
}