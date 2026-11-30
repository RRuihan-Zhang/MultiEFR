# =========================================================================
# helpfunction 
# =========================================================================
library(MultiEFR)
library(stats)
library(irlba)


# =========================================================================
# 0. MultiEFR 
# =========================================================================
#' @export
compute_method_MultiEFR <- function(sim_data, q_true, qs_true_vec, current_seed = 1, 
                                    beta_est_method = "Huber", sample_pairs = 0) {
  fit <- fit_EFR(
    XList = sim_data$XList, 
    ZList = sim_data$ZList, 
    q = q_true, 
    qs_vec = qs_true_vec, 
    lambda_val = 1e-6, 
    loads_method = "OP", 
    beta_est_method = beta_est_method,
    sample_pairs = sample_pairs,
    subsample_rate = 1,
    seed = current_seed, 
    verbose = FALSE
  )
  return(fit$beta)
}

# =========================================================================
# 1. Naive-Huber
# =========================================================================
#' @export
compute_method_Naive_Huber <- function(sim_data, d_cov_dim, beta_est_method = "Huber") {
  if (beta_est_method == "Huber") {
    beta_naive <- MultiEFR:::solve_multivariate_huber_ridge_cpp(sim_data$ZList, sim_data$XList, 1e-6)
  } else {
    Z_stacked <- do.call(rbind, sim_data$ZList)
    X_raw_stacked <- do.call(rbind, sim_data$XList)
    beta_naive <- solve(crossprod(Z_stacked) + 1e-6 * diag(d_cov_dim), crossprod(Z_stacked, X_raw_stacked))
  }
  return(beta_naive)
}

# =========================================================================
# 2. Oracle-Huber 
# =========================================================================
#' @export
compute_method_Oracle_Huber <- function(sim_data, d_cov_dim, beta_est_method = "Huber") {
  S_stud <- length(sim_data$XList)
  XList_oracle_cleaned <- list()
  for (s in 1:S_stud) {
    XList_oracle_cleaned[[s]] <- sim_data$XList[[s]] - 
      sim_data$F_true_list[[s]] %*% t(sim_data$A_true) - 
      sim_data$H_true_list[[s]] %*% t(sim_data$B_true_list[[s]])
  }
  
  if (beta_est_method == "Huber") {
    beta_oracle <- MultiEFR:::solve_multivariate_huber_ridge_cpp(sim_data$ZList, XList_oracle_cleaned, 1e-6)
  } else {
    X_oracle_stacked <- do.call(rbind, XList_oracle_cleaned)
    Z_stacked <- do.call(rbind, sim_data$ZList)
    beta_oracle <- solve(crossprod(Z_stacked) + 1e-6 * diag(d_cov_dim), crossprod(Z_stacked, X_oracle_stacked))
  }
  return(beta_oracle)
}

# =========================================================================
# 3. Multi-Cov
# =========================================================================
#' @export
compute_method_Multi_Cov <- function(sim_data, q_true, qs_true_vec, d_cov_dim, p_dim, 
                                     current_seed = NULL, beta_est_method = "Huber") {
  S_stud <- length(sim_data$XList)
  XList_centered <- lapply(sim_data$XList, scale, scale = FALSE)
  ZList_centered <- lapply(sim_data$ZList, scale, scale = FALSE)
  
 
  beta_init_list <- list()
  for (s in 1:S_stud) {
    if (beta_est_method == "Huber") {
      beta_init_list[[s]] <- MultiEFR:::solve_multivariate_huber_ridge_cpp(
        list(ZList_centered[[s]]), list(XList_centered[[s]]), 1e-6
      )
    } else {
      beta_init_list[[s]] <- solve(
        crossprod(ZList_centered[[s]]) + 1e-6 * diag(d_cov_dim),
        crossprod(ZList_centered[[s]], XList_centered[[s]])
      )
    }
  }
  
 
  XList_filtered <- list()
  for (s in 1:S_stud) {
    r_tot_s <- min(p_dim - 1, q_true + qs_true_vec[s])
    Resid_s <- XList_centered[[s]] - ZList_centered[[s]] %*% beta_init_list[[s]]
    Cov_s   <- crossprod(Resid_s) / nrow(Resid_s) + diag(1e-8, p_dim)
    U_s     <- svd(Cov_s, nu = r_tot_s, nv = 0)$u
    
  
    XList_filtered[[s]] <- XList_centered[[s]] - (XList_centered[[s]] %*% U_s) %*% t(U_s)
  }
  
 
  if (beta_est_method == "Huber") {
    beta_far_cov <- MultiEFR:::solve_multivariate_huber_ridge_cpp(ZList_centered, XList_filtered, 1e-6)
  } else {
    Z_stack   <- do.call(rbind, ZList_centered)
    X_p_stack <- do.call(rbind, XList_filtered)
    beta_far_cov <- solve(
      crossprod(Z_stack) + 1e-6 * diag(d_cov_dim),
      crossprod(Z_stack, X_p_stack)
    )
  }
  return(beta_far_cov)
}

# ---- MSFR ----
#' @export
compute_method_MSFR <- function(sim_data, q_true, qs_true_vec, d_cov_dim) {
  p_dim <- ncol(sim_data$XList[[1]])
  if (!exists("fa")) assign("fa", psych::fa, envir = .GlobalEnv)
  
  X_msfr_list <- lapply(sim_data$XList, scale, scale = FALSE)
  Z_msfr_list <- lapply(sim_data$ZList, scale, scale = FALSE)
  
  tryCatch({
    start_vals <- start_msfa(
      X_s = X_msfr_list, B_s = Z_msfr_list, 
      p_b = d_cov_dim, k = q_true, j_s = qs_true_vec, 
      constraint = "block_lower2", method = "adhoc"
    )
    
    fit <- ecm_msfa(
      X_s = X_msfr_list, B_s = Z_msfr_list, start = start_vals, 
      nIt = 200, tol = 1e-4, trace = FALSE
    )
    
    return(t(as.matrix(fit$beta)))
  }, error = function(e) {
    message("[MSFR Error]: ", conditionMessage(e))
    matrix(NA_real_, nrow = d_cov_dim, ncol = p_dim)
  })
}


# =========================================================================
# helpfunction-part2 (Latent Subspace & Score Evaluation Benchmarks)
# =========================================================================

library(stats)
library(irlba)

# -------------------------------------------------------------------------
# Trace estimation
# -------------------------------------------------------------------------
#' @export
compute_trace_statistic <- function(Est_Mat, True_Mat) {
  if (is.null(Est_Mat) || is.null(True_Mat)) return(NA)
  Est_Mat  <- as.matrix(Est_Mat)
  True_Mat <- as.matrix(True_Mat)
  
  if (nrow(Est_Mat) == ncol(True_Mat) && ncol(Est_Mat) == nrow(True_Mat)) {
    Est_Mat <- t(Est_Mat)
  }
  if (nrow(Est_Mat) != nrow(True_Mat) || ncol(Est_Mat) != ncol(True_Mat)) return(NA)
  if (all(is.na(Est_Mat)) || all(Est_Mat == 0)) return(0)
  
  tryCatch({
    num <- sum(diag(t(True_Mat) %*% Est_Mat %*% qr.solve(t(Est_Mat) %*% Est_Mat) %*% t(Est_Mat) %*% True_Mat))
    den <- sum(diag(t(True_Mat) %*% True_Mat))
    val <- num / den
    return(max(0, min(1, val)))
  }, error = function(e) return(NA))
}

estimat.facs <- function(XList, hA, hB) {
  FList <- list(); HList <- list()
  S <- length(XList)
  for (s in 1:S) {
    Xs <- XList[[s]]
    # F_s
    Fs <- Xs %*% hA %*% qr.solve(t(hA) %*% hA)
    # H_s
    Hs <- (Xs - Fs %*% t(hA)) %*% hB[[s]] %*% qr.solve(t(hB[[s]]) %*% hB[[s]])
    FList[[s]] <- Fs
    HList[[s]] <- Hs
  }
  return(list(F = FList, H = HList))
}

# -------------------------------------------------------------------------
# 2: VIMSFA - CAVI
# -------------------------------------------------------------------------
#' @export
compute_method_VIMSFA_CAVI_latent <- function(X_input_list, q, qs_vec) {
  fit <- tryCatch({
    VIMSFA::cavi_msfa(X_s = X_input_list, K = q, J_s = qs_vec, scale = FALSE)
  }, error = function(e) NULL)
  
  if (is.null(fit)) return(NULL)
  
  A_est <- if (!is.null(fit$mean_phi)) fit$mean_phi else fit$phi
  B_est_list <- if (!is.null(fit$mean_lambda_s)) fit$mean_lambda_s else fit$lambda_s
  
  facs <- estimat.facs(X_input_list, A_est, B_est_list)
  
  return(list(A_est = A_est, B_est_list = B_est_list, F_est_list = facs$F, H_est_list = facs$H))
}

# -------------------------------------------------------------------------
# 3: VIMSFA - SVI
# -------------------------------------------------------------------------
#' @export
compute_method_VIMSFA_SVI_latent <- function(X_input_list, q, qs_vec) {
  fit <- tryCatch({
    VIMSFA::svi_msfa(X_s = X_input_list, K = q, J_s = qs_vec, scale = FALSE)
  }, error = function(e) NULL)
  
  if (is.null(fit)) return(NULL)
  
  A_est <- if (!is.null(fit$mean_phi)) fit$mean_phi else fit$phi
  B_est_list <- if (!is.null(fit$mean_lambda_s)) fit$mean_lambda_s else fit$lambda_s
  
  facs <- estimat.facs(X_input_list, A_est, B_est_list)
  
  return(list(A_est = A_est, B_est_list = B_est_list, F_est_list = facs$F, H_est_list = facs$H))
}

# -------------------------------------------------------------------------
# 4: MultiRFM
# -------------------------------------------------------------------------
#' @export
compute_method_MultiRFM_latent <- function(X_input_list, q, qs_vec) {
  fit <- tryCatch({
    MultiRFM::MultiRFM(
      XList   = X_input_list, 
      q       = q, 
      qs      = qs_vec, 
      maxIter = 30, 
      verbose = FALSE, 
      seed    = 1
    )
  }, error = function(e) NULL)
  
  if (is.null(fit)) return(NULL)
  
  return(list(A_est = fit$A, B_est_list = fit$B, F_est_list = fit$F, H_est_list = fit$H))
}

# -------------------------------------------------------------------------
# 5: MSFR 
# -------------------------------------------------------------------------
#' @export
compute_method_MSFR_latent <- function(XList, ZList, q, qs_vec, d_cov) {
  S <- length(XList)
  nvec <- sapply(XList, nrow)
  
  start_func <- if (exists("start_msfa1", envir = .GlobalEnv)) get("start_msfa1", envir = .GlobalEnv) else NULL
  ecm_func   <- if (exists("ecm_msfa1", envir = .GlobalEnv)) get("ecm_msfa1", envir = .GlobalEnv) else NULL
  
  if (is.null(start_func) || is.null(ecm_func)) {
    start_func <- get("start_msfa", envir = .GlobalEnv)
    ecm_func   <- get("ecm_msfa", envir = .GlobalEnv)
  }
  
  fit <- tryCatch({
    sink_file <- tempfile()
    sink(sink_file)
    on.exit({
      if (sink.number() > 0) sink()
      if (file.exists(sink_file)) file.remove(sink_file)
    }, add = TRUE)
    
    test <- start_func(XList, ZList, d_cov, k = q, j_s = qs_vec, constraint = "block_lower2", method = "adhoc")
    EM_res <- ecm_func(XList, ZList, start = test, trace = FALSE, nIt = 200, tol = 1e-5)
    EM_res
  }, error = function(e) NULL)
  
  if (is.null(fit) || is.null(fit$Phi) || is.null(fit$Lambda_s)) {
    return(NULL)
  }
  
  A_est      <- fit$Phi
  B_est_list <- fit$Lambda_s
  
  F_est_list <- list()
  H_est_list <- list()
  
  for (s in 1:S) {
    if (!is.null(fit$E_f[[s]])) {
      F_est_list[[s]] <- t(fit$E_f[[s]])
    } else {
      F_est_list[[s]] <- matrix(0, nvec[s], q)
    }
    
    if (!is.null(fit$E_l[[s]])) {
      H_est_list[[s]] <- t(fit$E_l[[s]])
    } else {
      H_est_list[[s]] <- matrix(0, nvec[s], qs_vec[s])
    }
  }
  
  return(list(
    A_est      = A_est, 
    B_est_list = B_est_list, 
    F_est_list = F_est_list, 
    H_est_list = H_est_list
  ))
}

# -------------------------------------------------------------------------
# 6: BLAST 
# -------------------------------------------------------------------------
#' @export
compute_method_BLAST_latent <- function(X_input_list, q, qs_vec) {
  S <- length(X_input_list)
  p <- ncol(X_input_list[[1]])
  
  fit <- tryCatch({
    suppressWarnings({
      fit_blast(
        Y = X_input_list, 
        k = q, 
        q_s = qs_vec, 
        n_MC = 50, 
        sample_outer_product = FALSE, 
        subsample_index = 1:p,
        svd_cpp = TRUE
      )
    })
  }, error = function(e) { 
    return(NULL) 
  })
  
  if (is.null(fit) || is.null(fit$Lambda_mean)) {
    return(list(A_est = NULL, B_est_list = NULL, F_est_list = NULL, H_est_list = NULL))
  }
  
  raw_A <- fit$Lambda_mean
  A_est <- matrix(as.numeric(raw_A), nrow = p, ncol = q)
  A_est[is.na(A_est) | is.infinite(A_est)] <- 0
  
  B_est_list <- list()
  for (s in 1:S) {
    qs <- qs_vec[s]
    raw_b <- fit$Gammas_mean[, 1:qs, s]
    b_mat <- matrix(as.numeric(raw_b), nrow = p, ncol = qs)
    b_mat[is.na(b_mat) | is.infinite(b_mat)] <- 0
    B_est_list[[s]] <- b_mat
  }
  
  F_est_list <- fit$Ms  
  H_est_list <- fit$Fs  
  
  if (is.null(F_est_list)) F_est_list <- replicate(S, matrix(0, nrow = 1, ncol = q), simplify = FALSE)
  if (is.null(H_est_list)) H_est_list <- lapply(1:S, function(s) matrix(0, nrow = 1, ncol = qs_vec[s]))
  
  return(list(
    A_est = A_est, 
    B_est_list = B_est_list, 
    F_est_list = F_est_list, 
    H_est_list = H_est_list
  ))
}