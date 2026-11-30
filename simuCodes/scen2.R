# =========================================================================
# MultiEFR Scenario 2 : Latent Subspace & Factor Score Recovery (A, B, F, H)
# =========================================================================

rm(list = ls())
gc()
options(error = NULL)

library(MultiEFR)
library(mvtnorm)
library(mnormt)
library(irlba)
library(Rcpp)
library(RcppArmadillo)
library(psych)
library(statmod)
library(pracma)

fa <- psych::fa
assign("fa", psych::fa, envir = .GlobalEnv)

# -------------------------------------------------------------------------
# 1.  (MSFR / VIMSFA / BLAST / MultiRFM)
# -------------------------------------------------------------------------
for (helper_file in c("competitor_wrappers.R", "helpfunction3.R")) {
  if (file.exists(helper_file)) {
    source(helper_file)
   
    break
  }
}

for (msfr_file in c("MSFR_main_R_MSFR_V2.R", "MSFR_main_R_MSFR_V1.R")) {
  if (file.exists(msfr_file)) {
    source(msfr_file)
   
    break
  }
}


if (!exists("compute_trace_statistic")) {
  compute_trace_statistic <- function(D_hat, D_true) {
    if (is.null(D_hat) || is.null(D_true)) return(NA_real_)
    D_hat  <- as.matrix(D_hat)
    D_true <- as.matrix(D_true)
    if (nrow(D_hat) == ncol(D_true) && ncol(D_hat) == nrow(D_true)) D_hat <- t(D_hat)
    if (nrow(D_hat) != nrow(D_true) || ncol(D_hat) != ncol(D_true)) return(NA_real_)
    if (all(is.na(D_hat)) || all(D_hat == 0)) return(0)
    tryCatch({
      num <- sum(diag(t(D_true) %*% D_hat %*%
                        solve(t(D_hat) %*% D_hat + diag(1e-8, ncol(D_hat))) %*%
                        t(D_hat) %*% D_true))
      den <- sum(diag(t(D_true) %*% D_true))
      max(0, min(1, num / den))
    }, error = function(e) NA_real_)
  }
}


huber_pilot_fn <- if (exists("solve_multivariate_huber_ridge_cpp")) {
  solve_multivariate_huber_ridge_cpp
} else {
  MultiEFR:::solve_multivariate_huber_ridge_cpp
}

# -------------------------------------------------------------------------
# 2. 
# -------------------------------------------------------------------------
n_reps         <- 100                 
S_stud         <- 3                   
nvec_true      <- c(150, 200, 180)    
p_dim          <- 500                
d_cov_dim      <- 3                   
q_true         <- 3                 
qs_true_vec    <- c(2, 2, 2)         
rho_vec        <- c(0.5, 0.5)         
sigma2_eps_vec <- c(0.4, 0.6, 0.5)    
nu_grid        <- c(2, 3, 30)         
n_threads_use  <- 8                   

methods_vec <- c(
  "MultiEFR",
  "MSFR",
  "VIMSFA_CAVI_RawX",
  "VIMSFA_CAVI_Residual_Huber",
  "VIMSFA_SVI_RawX",
  "VIMSFA_SVI_Residual_Huber",
  "BLAST_RawX",
  "BLAST_Residual_Huber",
  "MultiRFM_RawX",
  "MultiRFM_Residual_Huber"
)

# -------------------------------------------------------------------------
# 3. (A, B, F, H)
# -------------------------------------------------------------------------
trace_A_history <- list()
trace_B_history <- list()
trace_F_history <- list()
trace_H_history <- list()

for (nu_val in nu_grid) {
  env_name <- paste0("nu_", nu_val)
  trace_A_history[[env_name]] <- list()
  trace_B_history[[env_name]] <- list()
  trace_F_history[[env_name]] <- list()
  trace_H_history[[env_name]] <- list()
  
  for (m in methods_vec) {
    trace_A_history[[env_name]][[m]] <- rep(NA_real_, n_reps)
    trace_B_history[[env_name]][[m]] <- rep(NA_real_, n_reps)
    trace_F_history[[env_name]][[m]] <- rep(NA_real_, n_reps)
    trace_H_history[[env_name]][[m]] <- rep(NA_real_, n_reps)
  }
}


record_latent_metrics <- function(est_obj, sim_data, env_key, m_name, rep_idx) {
  if (is.null(est_obj) || is.null(est_obj$A_est) || is.null(est_obj$B_est_list)) return(invisible(NULL))
  S <- length(sim_data$XList)
  
  tr_A <- compute_trace_statistic(est_obj$A_est, sim_data$A_true)
  tr_B <- mean(sapply(seq_len(S), function(s) {
    compute_trace_statistic(est_obj$B_est_list[[s]], sim_data$B_true_list[[s]])
  }))
  tr_F <- mean(sapply(seq_len(S), function(s) {
    compute_trace_statistic(est_obj$F_est_list[[s]], sim_data$F_true_list[[s]])
  }))
  tr_H <- mean(sapply(seq_len(S), function(s) {
    compute_trace_statistic(est_obj$H_est_list[[s]], sim_data$H_true_list[[s]])
  }))
  
  trace_A_history[[env_key]][[m_name]][rep_idx] <<- tr_A
  trace_B_history[[env_key]][[m_name]][rep_idx] <<- tr_B
  trace_F_history[[env_key]][[m_name]][rep_idx] <<- tr_F
  trace_H_history[[env_key]][[m_name]][rep_idx] <<- tr_H
}

# -------------------------------------------------------------------------
# 4. 
# -------------------------------------------------------------------------

start_time_all <- proc.time()

for (nu_idx in seq_along(nu_grid)) {
  current_nu <- nu_grid[nu_idx]
  env_key    <- paste0("nu_", current_nu)

  
  for (rep in 1:n_reps) {
    if (rep %% 10 == 0 || rep == 1) {
      cat(sprintf("   -> [Env nu=%2d | Rep %3d / %3d] ...\n",
                  current_nu, rep, n_reps))
    }
    
    current_seed <- 2000 + rep + (nu_idx * 1000)
    set.seed(current_seed)
    
    sim_data <- generate_sim_data(
      seed       = current_seed,
      nvec       = nvec_true,
      p          = p_dim,
      d_cov      = d_cov_dim,
      q          = q_true,
      qs_vec     = qs_true_vec,
      rho        = rho_vec,
      sigma2_eps = sigma2_eps_vec,
      nu         = current_nu
    )
    
    # ---------------------------------------------------------------------
    # (1)  MultiEFR
    # ---------------------------------------------------------------------
    if ("MultiEFR" %in% methods_vec) {
      efr_obj <- tryCatch({
        fit <- fit_EFR(
          XList           = sim_data$XList,
          ZList           = sim_data$ZList,
          q               = q_true,
          qs_vec          = qs_true_vec,
          lambda_val      = 1e-6,
          loads_method    = "OP",
          beta_est_method = "Huber",
          n_threads       = n_threads_use,
          sample_pairs    = 0,
          subsample_rate  = 1,
          epsObj          = 1e-6,
          maxIter         = 20,
          verbose         = FALSE,
          seed            = current_seed
        )
        list(A_est = fit$A, B_est_list = fit$B, F_est_list = fit$F, H_est_list = fit$H)
      }, error = function(e) {
        message(sprintf("[MultiEFR Error at nu=%d, rep=%d]: %s", current_nu, rep, conditionMessage(e)))
        NULL
      })
      record_latent_metrics(efr_obj, sim_data, env_key, "MultiEFR", rep)
    }
    
    # ---------------------------------------------------------------------
    # (2)  MSFR 
    # ---------------------------------------------------------------------
    if ("MSFR" %in% methods_vec) {
      msfr_obj <- tryCatch({
        compute_method_MSFR_latent(sim_data$XList, sim_data$ZList, q_true, qs_true_vec, d_cov_dim)
      }, error = function(e) NULL)
      record_latent_metrics(msfr_obj, sim_data, env_key, "MSFR", rep)
    }
    
    # ---------------------------------------------------------------------
    # (3) 
    # ---------------------------------------------------------------------
    X_raw_list <- sim_data$XList
    X_res_list <- vector("list", S_stud)
    for (s in seq_len(S_stud)) {
      beta_huber_s <- huber_pilot_fn(
        list(sim_data$ZList[[s]]), list(sim_data$XList[[s]]), 1e-6
      )
      X_res_list[[s]] <- scale(sim_data$XList[[s]] - sim_data$ZList[[s]] %*% beta_huber_s,
                               center = TRUE, scale = FALSE)
    }
    
    # ---------------------------------------------------------------------
    # (4) VIMSFA (CAVI / SVI) & BLAST & MultiRFM
    # ---------------------------------------------------------------------
    if ("VIMSFA_CAVI_RawX" %in% methods_vec) {
      res <- compute_method_VIMSFA_CAVI_latent(X_raw_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "VIMSFA_CAVI_RawX", rep)
    }
    if ("VIMSFA_CAVI_Residual_Huber" %in% methods_vec) {
      res <- compute_method_VIMSFA_CAVI_latent(X_res_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "VIMSFA_CAVI_Residual_Huber", rep)
    }
    
    if ("VIMSFA_SVI_RawX" %in% methods_vec) {
      res <- compute_method_VIMSFA_SVI_latent(X_raw_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "VIMSFA_SVI_RawX", rep)
    }
    if ("VIMSFA_SVI_Residual_Huber" %in% methods_vec) {
      res <- compute_method_VIMSFA_SVI_latent(X_res_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "VIMSFA_SVI_Residual_Huber", rep)
    }
    
    if ("BLAST_RawX" %in% methods_vec) {
      res <- compute_method_BLAST_latent(X_raw_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "BLAST_RawX", rep)
    }
    if ("BLAST_Residual_Huber" %in% methods_vec) {
      res <- compute_method_BLAST_latent(X_res_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "BLAST_Residual_Huber", rep)
    }
    
    if ("MultiRFM_RawX" %in% methods_vec) {
      res <- compute_method_MultiRFM_latent(X_raw_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "MultiRFM_RawX", rep)
    }
    if ("MultiRFM_Residual_Huber" %in% methods_vec) {
      res <- compute_method_MultiRFM_latent(X_res_list, q_true, qs_true_vec)
      record_latent_metrics(res, sim_data, env_key, "MultiRFM_Residual_Huber", rep)
    }
  }
}

total_elapsed <- (proc.time() - start_time_all)[3]

# -------------------------------------------------------------------------
# 5.  (RDS)
# -------------------------------------------------------------------------


for (nu_val in nu_grid) {
  env_key <- paste0("nu_", nu_val)
  active_methods <- Filter(function(m) !all(is.na(trace_A_history[[env_key]][[m]])), methods_vec)
  if (length(active_methods) == 0) next
  

  cat("-----------------------------------------------------------------------------------\n")
  
  summary_df <- do.call(rbind, lapply(active_methods, function(m) {
    vA <- trace_A_history[[env_key]][[m]]
    vB <- trace_B_history[[env_key]][[m]]
    vF <- trace_F_history[[env_key]][[m]]
    vH <- trace_H_history[[env_key]][[m]]
    data.frame(
      Method     = m,
      Valid_Reps = sum(!is.na(vA)),
      A_Tr       = round(mean(vA, na.rm = TRUE), 4), A_SD = round(sd(vA, na.rm = TRUE), 4),
      B_Tr       = round(mean(vB, na.rm = TRUE), 4), B_SD = round(sd(vB, na.rm = TRUE), 4),
      F_Tr       = round(mean(vF, na.rm = TRUE), 4), F_SD = round(sd(vF, na.rm = TRUE), 4),
      H_Tr       = round(mean(vH, na.rm = TRUE), 4), H_SD = round(sd(vH, na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  }))
  print(summary_df, row.names = FALSE)
  cat("-----------------------------------------------------------------------------------\n")
}

output_dir <- "scenario2res"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

first_env_name       <- paste0("nu_", nu_grid[1])
active_runners       <- Filter(function(m) !all(is.na(trace_A_history[[first_env_name]][[m]])), methods_vec)
method_remark_string <- if (length(active_runners) > 0) paste(active_runners, collapse = "+") else "None"
current_time_stamp   <- format(Sys.time(), "%Y%m%d_%H%M%S")

raw_save_bundle <- list(
  trace_A_history = trace_A_history,
  trace_B_history = trace_B_history,
  trace_F_history = trace_F_history,
  trace_H_history = trace_H_history,
  methods_vec     = methods_vec,
  nu_grid         = nu_grid,
  p_dim           = p_dim,
  d_cov_dim       = d_cov_dim,
  q_true          = q_true,
  qs_true_vec     = qs_true_vec,
  rho_vec         = rho_vec,
  sigma2_eps_vec  = sigma2_eps_vec,
  nvec_true       = nvec_true,
  n_reps          = n_reps,
  elapsed_sec     = total_elapsed,
  generated_at    = current_time_stamp
)

file_name_final <- sprintf(
  "%s/Scenario2Raw_nsum%d_p%d_q%d_FullSample_reps%d_%s.rds",
  output_dir, sum(nvec_true), p_dim, q_true, n_reps, current_time_stamp
)

saveRDS(raw_save_bundle, file = file_name_final)

