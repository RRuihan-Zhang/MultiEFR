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


# =========================================================================
# EFR Factor Number Selection
# =========================================================================
#' Select Factor Dimensions Using EFR
#'
#' @description
#' Select the total, shared, and study-specific factor dimensions
#' using the EFR factor selection procedure.
#'
#' @param XList A list of length S containing the response matrices. Each matrix has dimension \eqn{n_s \times p}, where \eqn{n_s} is the sample size of study s and \eqn{p} is the number of features.
#' @param ZList A list of length S containing the covariate matrices. Each matrix has dimension \eqn{n_s \times d}, where \eqn{d} is the number of observed covariates.
#' @param q_max Maximum candidate total factor dimension considered in the regularized eigenvalue ratio criterion. Default is 10.
#' @param lambda_val Ridge regularization parameter used in the study-specific pilot regression. Default is 1e-6.
#' @param beta_est_method Method used to estimate the pilot regression coefficients. Options are \code{"Huber"} (default), which uses robust Huber regression, and \code{"LS"}, which uses least squares.
#' @param C_c Positive regularization constant in the eigenvalue ratio criterion. It determines the magnitude of the additive regularization term \eqn{c_{s,N,p}}. Default is 0.1.
#' @param C_eta Positive constant controlling the threshold for identifying the shared factor dimension. It determines the threshold through the theoretical sequence \eqn{\eta_{N,p}}. Default is 1.0.
#' @param min_specific_one Logical indicator of whether to impose a minimum of one study-specific factor per study. If TRUE, estimated study-specific dimensions smaller than one are replaced by one. If FALSE, zero study-specific factors are allowed. Default is FALSE.
#' @param n_threads Number of OpenMP threads used in the C++ computations. Default is 4.
#' @param sample_pairs Number of randomly sampled observation pairs used to approximate the Kendall scatter matrix. If zero, the subsampling-based procedure is used instead. Default is 0.
#' @param subsample_rate Proportion of observations used in the subsampling-based Kendall scatter computation when \code{sample_pairs = 0}. Must belong to (0, 1]. Default is 1.
#' @param verbose Logical indicator of whether to print the selected factor dimensions. Default is FALSE.
#' @param seed Optional random seed for reproducibility. Default is NULL.
#'
#' @return A list containing:
#' \describe{
#'   \item{hq}{Estimated shared factor dimension, \eqn{\hat{r}}.}
#'   \item{hqs_vec}{Estimated study-specific factor dimensions, \eqn{\hat{r}_s}.}
#'   \item{hq_total_vec}{Estimated total factor dimensions, \eqn{\hat{q}_s}.}
#'   \item{eigvals_Pbar}{Leading eigenvalues of the aggregated
#'     projection matrix.}
#'   \item{eta_Np}{Threshold parameter used for shared factor selection.}
#'   \item{c_sNp_vec}{Study-specific regularization constants
#'     used in the eigenvalue ratio criterion.}
#'   \item{eig_ratio_K}{Eigenvalue ratios calculated for each study.}
#' }
#'
#' @details
#' The estimated dimensions satisfy
#' \deqn{\hat{r}_s = \hat{q}_s - \hat{r}}
#' when \code{min_specific_one = FALSE}.
#' The default procedure allows zero study-specific factors.
#'
#' @export
selectFac.EFR <- function(
    XList,
    ZList,
    q_max = 10,
    lambda_val = 1e-6,
    beta_est_method = c("Huber", "LS"),
    C_c = 0.1,
    C_eta = 1.0,
    min_specific_one = FALSE,
    n_threads = 4,
    sample_pairs = 0,
    subsample_rate = 1,
    verbose = FALSE,
    seed = NULL
) {
  
  # -----------------------------------------------------------------------
  # 1. Input preparation
  # -----------------------------------------------------------------------
  
  if (!is.list(XList) || !is.list(ZList))
    stop("XList and ZList must be lists.")
  
  S <- length(XList)
  
  if (S == 0 || length(ZList) != S)
    stop("XList and ZList must have the same positive length.")
  
  XList <- lapply(XList, function(x) {
    x <- as.matrix(x)
    storage.mode(x) <- "double"
    x
  })
  
  ZList <- lapply(ZList, function(z) {
    z <- as.matrix(z)
    storage.mode(z) <- "double"
    z
  })
  
  p <- ncol(XList[[1]])
  d <- ncol(ZList[[1]])
  
  for (s in seq_len(S)) {
    if (nrow(XList[[s]]) != nrow(ZList[[s]]))
      stop("XList and ZList have incompatible sample sizes.")
    
    if (ncol(XList[[s]]) != p || ncol(ZList[[s]]) != d)
      stop("All studies must have the same feature and covariate dimensions.")
    
    if (nrow(XList[[s]]) < 2 ||
        any(!is.finite(XList[[s]])) ||
        any(!is.finite(ZList[[s]])))
      stop("Input matrices must contain at least two observations and no non-finite values.")
  }
  
  # Center each study separately
  XList <- lapply(XList, scale, center = TRUE, scale = FALSE)
  ZList <- lapply(ZList, scale, center = TRUE, scale = FALSE)
  
  # -----------------------------------------------------------------------
  # 2. Parameter preparation
  # -----------------------------------------------------------------------
  
  if (q_max < 1 || q_max != as.integer(q_max))
    stop("q_max must be a positive integer.")
  
  if (lambda_val < 0 || C_c <= 0 || C_eta <= 0)
    stop("lambda_val must be non-negative; C_c and C_eta must be positive.")
  
  if (n_threads < 1 || n_threads != as.integer(n_threads))
    stop("n_threads must be a positive integer.")
  
  if (sample_pairs < 0 ||
      sample_pairs != as.integer(sample_pairs))
    stop("sample_pairs must be a non-negative integer.")
  
  if (subsample_rate <= 0 || subsample_rate > 1)
    stop("subsample_rate must belong to (0, 1].")
  
  if (!is.logical(min_specific_one) || length(min_specific_one) != 1 ||
      is.na(min_specific_one))
    stop("min_specific_one must be TRUE or FALSE.")
  
  beta_est_method <- match.arg(beta_est_method)
  
  if (!is.null(seed)) {
    if (length(seed) != 1 || !is.finite(seed) ||
        seed != as.integer(seed))
      stop("seed must be an integer or NULL.")
    set.seed(seed)
  }
  
  if (sample_pairs > 0)
    subsample_rate <- 1.0
  
  sampling_method <- if (sample_pairs == 0) 1L else 2L
  
  # -----------------------------------------------------------------------
  # 3. Call C++ factor selection engine
  # -----------------------------------------------------------------------
  
  fit <- EFR_select_fac_profiled(
    XList           = XList,
    ZList           = ZList,
    q_max           = as.integer(q_max),
    lambda_val      = as.numeric(lambda_val),
    use_huber       = (beta_est_method == "Huber"),
    C_c             = as.numeric(C_c),
    C_eta           = as.numeric(C_eta),
    min_specific_one = min_specific_one,
    subsample_rate  = as.numeric(subsample_rate),
    sampling_method = sampling_method,
    sample_pairs    = as.integer(sample_pairs),
    n_threads       = as.integer(n_threads),
    verbose         = FALSE
  )
  
  # -----------------------------------------------------------------------
  # 4. Print results
  # -----------------------------------------------------------------------
  
  if (verbose) {
    cat("\n============================================\n")
    cat("MultiEFR Factor Number Selection\n")
    cat("============================================\n")
    
    cat("Shared factor dimension:\n")
    cat("  r_hat =", fit$hq, "\n")
    
    cat("Study-specific factor dimensions:\n")
    cat("  r_s_hat =",
        paste(fit$hqs_vec, collapse = ", "), "\n")
    
    cat("Total factor dimensions:\n")
    cat("  q_s_hat =",
        paste(fit$hq_total_vec, collapse = ", "), "\n")
    
    cat("Threshold eta_Np =", fit$eta_Np, "\n")
    cat("============================================\n")
  }
  
  return(fit)
}


