# =========================================================================
# MultiEFR Scenario 1: Estimation Accuracy of Regression Coefficient Beta
# =========================================================================

rm(list = ls())
gc()

library(MultiEFR)
library(irlba)
library(stats)

# Load evaluation metrics & competing method wrappers
source("helpfunction.R")

# Optional: load MSFR baseline script if present in simuCodes/
if (file.exists("MSFR_main_R_MSFR_V2.R")) {
  if (requireNamespace("psych", quietly = TRUE)) assign("fa", psych::fa, envir = .GlobalEnv)
  source("MSFR_main_R_MSFR_V2.R")
} else if (file.exists("MSFR_main_R_MSFR_V1.R")) {
  if (requireNamespace("psych", quietly = TRUE)) assign("fa", psych::fa, envir = .GlobalEnv)
  source("MSFR_main_R_MSFR_V1.R")
}

# -------------------------------------------------------------------------
# 1. Simulation Parameters
# -------------------------------------------------------------------------
n_reps         <- 100                  # Set to 10 for quick test, 100 for paper
S_stud         <- 3
nvec_true      <- c(150, 200, 180)
p_dim          <- 500
d_cov_dim      <- 3
q_true         <- 3
qs_true_vec    <- c(2, 2, 2)
sigma2_eps_vec <- c(0.4, 0.6, 0.5)
rho_vec        <- c(0.5, 0.5)

nu_grid <- c(2, 3, 30)

# Comment out any method below to skip it in the simulation loop
methods_vec <- c(
  "MultiEFR",
  "MultiEFR_Cov",
  "Oracle",
  "MSFR",
  "Naive"
)

# -------------------------------------------------------------------------
# 2. Pre-allocate Result Containers
# -------------------------------------------------------------------------
beta_history_env <- list()
beta_true_env    <- list()

for (nu_val in nu_grid) {
  env_name <- paste0("nu_", nu_val)
  beta_history_env[[env_name]] <- list()
  beta_true_env[[env_name]]    <- array(NA_real_, dim = c(d_cov_dim, p_dim, n_reps))
  
  for (m in methods_vec) {
    beta_history_env[[env_name]][[m]] <- array(NA_real_, dim = c(d_cov_dim, p_dim, n_reps))
  }
}

# -------------------------------------------------------------------------
# 3. Monte Carlo Simulation Loop
# -------------------------------------------------------------------------
cat("=========================================================================\n")
cat(sprintf(" Scenario 1 | p=%d | d=%d | Reps=%d\n", p_dim, d_cov_dim, n_reps))
cat("=========================================================================\n")

start_time_all <- proc.time()

for (nu_idx in seq_along(nu_grid)) {
  current_nu <- nu_grid[nu_idx]
  env_key    <- paste0("nu_", current_nu)
  
  for (rep in seq_len(n_reps)) {
    if (rep %% 10 == 0 || rep == 1) {
      cat(sprintf("   -> [nu = %2d | Rep %3d / %3d] ...\n", current_nu, rep, n_reps))
    }
    
    current_seed <- 2000 + rep + (nu_idx * 1000)
    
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
    
    beta_true_env[[env_key]][, , rep] <- sim_data$Beta_true
    
    # ---- 1: MultiEFR ----
    if ("MultiEFR" %in% methods_vec) {
      beta_history_env[[env_key]][["MultiEFR"]][, , rep] <- compute_method_MultiEFR(
        sim_data, q_true, qs_true_vec, current_seed = current_seed, beta_est_method = "Huber"
      )
    }
    
    # ---- 2: MultiEFR-Cov ----
    if ("MultiEFR_Cov" %in% methods_vec) {
      beta_history_env[[env_key]][["MultiEFR_Cov"]][, , rep] <- compute_method_Multi_Cov(
        sim_data, q_true, qs_true_vec, d_cov_dim, p_dim, beta_est_method = "Huber"
      )
    }
    
    # ---- 3: Oracle ----
    if ("Oracle" %in% methods_vec) {
      beta_history_env[[env_key]][["Oracle"]][, , rep] <- compute_method_Oracle_Huber(
        sim_data, d_cov_dim, beta_est_method = "Huber"
      )
    }
    
    # ---- 4: MSFR ----
    if ("MSFR" %in% methods_vec) {
      beta_history_env[[env_key]][["MSFR"]][, , rep] <- compute_method_MSFR(
        sim_data, q_true, qs_true_vec, d_cov_dim
      )
    }
    
    # ---- 5: Naive ----
    if ("Naive" %in% methods_vec) {
      beta_history_env[[env_key]][["Naive"]][, , rep] <- compute_method_Naive_Huber(
        sim_data, d_cov_dim, beta_est_method = "Huber"
      )
    }
  }
}

total_elapsed <- (proc.time() - start_time_all)[3]

# -------------------------------------------------------------------------
# 4. Summary Metrics (Bias / SD / RMSE)
# -------------------------------------------------------------------------
total_elements <- d_cov_dim * p_dim

for (nu_val in nu_grid) {
  env_name <- paste0("nu_", nu_val)
  
  active_methods <- Filter(function(m) !all(is.na(beta_history_env[[env_name]][[m]])), methods_vec)
  if (length(active_methods) == 0) next
  
  n_act <- length(active_methods)
  summary_df <- data.frame(
    Method     = character(n_act),
    Est_Method = character(n_act),
    Valid_Reps = integer(n_act),
    Bias_Abs   = numeric(n_act), SD_Abs   = numeric(n_act), RMSE_Abs   = numeric(n_act),
    Bias_Std   = numeric(n_act), SD_Std   = numeric(n_act), RMSE_Std   = numeric(n_act),
    stringsAsFactors = FALSE
  )
  
  beta_true_cube <- beta_true_env[[env_name]]
  beta_true_bar  <- apply(beta_true_cube, c(1, 2), mean)
  
  for (i in seq_along(active_methods)) {
    m_name <- active_methods[i]
    cube   <- beta_history_env[[env_name]][[m_name]]
    
    valid_idx  <- which(apply(cube, 3, function(mat) !anyNA(mat)))
    valid_reps <- length(valid_idx)
    cube_valid <- cube[, , valid_idx, drop = FALSE]
    
    beta_bar <- apply(cube_valid, c(1, 2), mean)
    bias_abs <- sqrt(sum((beta_bar - beta_true_bar)^2))
    sd_abs   <- sqrt(sum(apply(cube_valid, 3, function(mat) sum((mat - beta_bar)^2))) / valid_reps)
    rmse_abs <- sqrt(bias_abs^2 + sd_abs^2)
    
    bias_std <- bias_abs / sqrt(total_elements)
    sd_std   <- sd_abs   / sqrt(total_elements)
    rmse_std <- rmse_abs / sqrt(total_elements)
    
    summary_df[i, ] <- list(
      Method     = gsub("_", "-", m_name),
      Est_Method = ifelse(m_name == "MSFR", "Gaussian-ECM", "Huber"),
      Valid_Reps = valid_reps,
      Bias_Abs   = round(bias_abs, 6),
      SD_Abs     = round(sd_abs, 6),
      RMSE_Abs   = round(rmse_abs, 6),
      Bias_Std   = round(bias_std, 6),
      SD_Std     = round(sd_std, 6),
      RMSE_Std   = round(rmse_std, 6)
    )
  }
  
  cat(sprintf("\n================ [nu = %d] ================\n", nu_val))
  print(summary_df, row.names = FALSE)
  cat("-----------------------------------------------------------------------------------------\n")
}

# -------------------------------------------------------------------------
# 5. Save Raw Results (RDS)
# -------------------------------------------------------------------------
output_dir <- "scenerio1res"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

first_env_name       <- paste0("nu_", nu_grid[1])
active_runners       <- Filter(function(m) !all(is.na(beta_history_env[[first_env_name]][[m]])), methods_vec)
method_remark_string <- if (length(active_runners) > 0) paste(gsub("_", "-", active_runners), collapse = "+") else "None"
current_time_stamp   <- format(Sys.time(), "%Y%m%d_%H%M%S")

raw_save_bundle <- list(
  beta_history_env = beta_history_env,
  beta_true_env    = beta_true_env,
  methods_vec      = methods_vec,
  nu_grid          = nu_grid,
  p_dim            = p_dim,
  d_cov_dim        = d_cov_dim,
  q_true           = q_true,
  qs_true_vec      = qs_true_vec,
  rho_vec          = rho_vec,
  sigma2_eps_vec   = sigma2_eps_vec,
  nvec_true        = nvec_true,
  n_reps           = n_reps,
  beta_method      = "FullSample_AllHuber",
  elapsed_sec      = total_elapsed,
  generated_at     = current_time_stamp
)

file_name_final <- sprintf(
  "%s/Scenario1Raw_FullSample_nsum%d_p%d_q%d_Active_[%s]_reps%d_%s.rds",
  output_dir, sum(nvec_true), p_dim, q_true,
  method_remark_string, n_reps, current_time_stamp
)

saveRDS(raw_save_bundle, file = file_name_final)
cat(sprintf("\nSaved raw results to: %s (Elapsed: %.2f s)\n", file_name_final, total_elapsed))