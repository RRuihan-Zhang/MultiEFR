# =========================================================================
# MultiEFR Scenario 3: Selection Accuracy of Factor Dimensions (r, r_s)
# =========================================================================

rm(list = ls())
gc()
options(error = NULL)

library(MultiEFR)
library(irlba)
library(stats)

# Load helper wrappers
source("helpfunc.R")

# Optional: load external BLAST / MSFR wrappers if present in simuCodes/
if (file.exists("blast_wrapper.R")) source("blast_wrapper.R")
for (msfr_file in c("MSFR_main_R_MSFR_V2.R", "MSFR_main_R_MSFR_V1.R")) {
  if (file.exists(msfr_file)) {
    if (requireNamespace("psych", quietly = TRUE)) assign("fa", psych::fa, envir = .GlobalEnv)
    source(msfr_file)
    break
  }
}

# -------------------------------------------------------------------------
# 1. Dimension Parsers for Competing Methods
# -------------------------------------------------------------------------
extract_rfm_dims <- function(res_rfm, S_stud) {
  if (is.null(res_rfm) || !is.list(res_rfm)) return(NULL)
  hat_r <- NULL; hat_rs <- NULL
  
  for (nm in c("hq", "hq_shared", "q_shared", "hr", "hat_r", "q", "r")) {
    if (!is.null(res_rfm[[nm]]) && length(res_rfm[[nm]]) == 1 && !is.na(res_rfm[[nm]])) {
      hat_r <- as.integer(res_rfm[[nm]]); break
    }
  }
  for (nm in c("hqs_vec", "qs_vec", "hrs_vec", "hqs", "qs", "r_s")) {
    if (!is.null(res_rfm[[nm]]) && length(res_rfm[[nm]]) == S_stud && !any(is.na(res_rfm[[nm]]))) {
      hat_rs <- as.integer(res_rfm[[nm]]); break
    }
  }
  if (is.null(hat_r) || is.null(hat_rs)) return(NULL)
  return(list(r = hat_r, rs = hat_rs))
}

parse_blast_dims <- function(fit_obj, S_stud) {
  if (is.null(fit_obj) || is.null(fit_obj$Lambda_mean)) return(NULL)
  A_mat <- fit_obj$Lambda_mean
  if (is.null(A_mat) || length(A_mat) == 0) return(NULL)
  
  col_energies_A <- colSums(A_mat^2, na.rm = TRUE)
  total_energy_A <- sum(col_energies_A)
  hat_r <- if (total_energy_A < 1e-8) 0L else as.integer(sum((col_energies_A / total_energy_A) > 0.08))
  
  hat_rs <- integer(S_stud)
  for (s in seq_len(S_stud)) {
    B_s <- fit_obj$Gammas_mean[, , s, drop = FALSE]
    if (length(dim(B_s)) == 3) B_s <- B_s[, , 1]
    col_energies_B <- colSums(B_s^2, na.rm = TRUE)
    total_energy_B <- sum(col_energies_B)
    hat_rs[s] <- if (total_energy_B < 1e-8) 0L else as.integer(sum((col_energies_B / total_energy_B) > 0.08))
  }
  return(list(r = hat_r, rs = hat_rs))
}

# -------------------------------------------------------------------------
# 2. Simulation Grid Parameters
# -------------------------------------------------------------------------
n_reps         <- 100                 # Set to 10 for quick test, 100 for paper
S_stud         <- 3
nvec_true      <- c(150, 200, 180)
p_dim          <- 500
d_cov_dim      <- 3
q_true         <- 3
qs_true_vec    <- c(2, 2, 2)
sigma2_eps_vec <- c(0.4, 0.6, 0.5)
n_threads_use  <- 8

signal_grid <- list(
  "S1_(0.2,0.2)" = c(0.2, 0.2),
  "S2_(0.8,0.8)" = c(0.8, 0.8)
)

nu_grid       <- c(2, 3, 30)
q_max_search  <- 8
qs_max_search <- 8

runners_select <- c(
  "MultiEFR",
  "MultiRFM_RawX",
  "MultiRFM_Residual_Huber",
  "BLAST_RawX",
  "BLAST_Residual_Huber"
)

plotting_raw_records <- list()
rec_counter <- 0L

# -------------------------------------------------------------------------
# 3. Monte Carlo Simulation Loop
# -------------------------------------------------------------------------
cat("=========================================================================\n")
cat(sprintf(" Scenario 3: Factor Selection | r=%d, r_s=(%s) | p=%d | Reps=%d\n",
            q_true, paste(qs_true_vec, collapse = ","), p_dim, n_reps))
cat("=========================================================================\n")

start_time_all <- proc.time()

for (sig_key in names(signal_grid)) {
  rho_vec_current <- signal_grid[[sig_key]]
  
  for (nu_val in nu_grid) {
    cat(sprintf("\n>>> %s (rho_A=%.1f, rho_B=%.1f) | nu = %d <<<\n",
                sig_key, rho_vec_current[1], rho_vec_current[2], nu_val))
    
    for (rep in seq_len(n_reps)) {
      if (rep %% 20 == 0 || rep == 1) {
        cat(sprintf("   -> [Rep %3d / %3d] ...\n", rep, n_reps))
      }
      
      current_seed <- 9000 + rep + nu_val * 100 + round(rho_vec_current[1] * 10)
      set.seed(current_seed)
      
      sim_data <- generate_sim_data(
        seed       = current_seed,
        nvec       = nvec_true,
        p          = p_dim,
        d_cov      = d_cov_dim,
        q          = q_true,
        qs_vec     = qs_true_vec,
        rho        = rho_vec_current,
        sigma2_eps = sigma2_eps_vec,
        nu         = nu_val
      )
      
      X_raw_list <- sim_data$XList
      X_residual_huber_list <- vector("list", S_stud)
      for (s in seq_len(S_stud)) {
        beta_huber_s <- MultiEFR:::solve_multivariate_huber_ridge_cpp(
          list(sim_data$ZList[[s]]), list(sim_data$XList[[s]]), 1e-6
        )
        X_residual_huber_list[[s]] <- scale(
          sim_data$XList[[s]] - sim_data$ZList[[s]] %*% beta_huber_s,
          center = TRUE, scale = FALSE
        )
      }
      
      rep_res <- list()
      
      # 1. MultiEFR
      if ("MultiEFR" %in% runners_select) {
        res_EFR <- tryCatch({
          selectFac.EFR(
            XList            = sim_data$XList,
            ZList            = sim_data$ZList,
            q_max            = q_max_search,
            lambda_val       = 1e-6,
            beta_est_method  = "Huber",
            C_c              = 0.002,
            C_eta            = 1.0,
            min_specific_one = FALSE,
            n_threads        = n_threads_use,
            sample_pairs     = 0,
            subsample_rate   = 1,
            verbose          = FALSE,
            seed             = current_seed
          )
        }, error = function(e) {
          message(sprintf("[MultiEFR Select Error at %s, nu=%d, rep=%d]: %s",
                          sig_key, nu_val, rep, conditionMessage(e)))
          NULL
        })
        
        if (!is.null(res_EFR) && length(res_EFR$hq) == 1 && !is.na(res_EFR$hq)) {
          rep_res[["MultiEFR"]] <- list(
            r  = as.integer(res_EFR$hq),
            rs = as.integer(res_EFR$hqs_vec)
          )
        }
      }
      
      # 2. MultiRFM (RawX & Residual_Huber)
      if ("MultiRFM_RawX" %in% runners_select && requireNamespace("MultiRFM", quietly = TRUE)) {
        res_rfm_raw <- tryCatch({
          invisible(capture.output({
            out <- MultiRFM::selectFac.MultiRFM(
              XList = X_raw_list, q_max = q_max_search, qs_max = qs_max_search, verbose = FALSE
            )
          }))
          out
        }, error = function(e) NULL)
        parsed <- extract_rfm_dims(res_rfm_raw, S_stud)
        if (!is.null(parsed)) rep_res[["MultiRFM_RawX"]] <- parsed
      }
      
      if ("MultiRFM_Residual_Huber" %in% runners_select && requireNamespace("MultiRFM", quietly = TRUE)) {
        res_rfm_res <- tryCatch({
          invisible(capture.output({
            out <- MultiRFM::selectFac.MultiRFM(
              XList = X_residual_huber_list, q_max = q_max_search, qs_max = qs_max_search, verbose = FALSE
            )
          }))
          out
        }, error = function(e) NULL)
        parsed <- extract_rfm_dims(res_rfm_res, S_stud)
        if (!is.null(parsed)) rep_res[["MultiRFM_Residual_Huber"]] <- parsed
      }
      
      # 3. BLAST (RawX & Residual_Huber)
      if ("BLAST_RawX" %in% runners_select && exists("fit_blast")) {
        res_blast_raw <- tryCatch({
          invisible(capture.output({
            out <- suppressWarnings(fit_blast(
              Y = X_raw_list, k = q_max_search, q_s = rep(qs_max_search, S_stud),
              n_MC = 50, sample_outer_product = FALSE, subsample_index = seq_len(p_dim), svd_cpp = TRUE
            ))
          }))
          out
        }, error = function(e) NULL)
        parsed <- parse_blast_dims(res_blast_raw, S_stud)
        if (!is.null(parsed)) rep_res[["BLAST_RawX"]] <- parsed
      }
      
      if ("BLAST_Residual_Huber" %in% runners_select && exists("fit_blast")) {
        res_blast_res <- tryCatch({
          invisible(capture.output({
            out <- suppressWarnings(fit_blast(
              Y = X_residual_huber_list, k = q_max_search, q_s = rep(qs_max_search, S_stud),
              n_MC = 50, sample_outer_product = FALSE, subsample_index = seq_len(p_dim), svd_cpp = TRUE
            ))
          }))
          out
        }, error = function(e) NULL)
        parsed <- parse_blast_dims(res_blast_res, S_stud)
        if (!is.null(parsed)) rep_res[["BLAST_Residual_Huber"]] <- parsed
      }
      
      for (m in names(rep_res)) {
        item <- rep_res[[m]]
        
        rec_counter <- rec_counter + 1L
        plotting_raw_records[[rec_counter]] <- data.frame(
          Signal_Level  = sig_key,
          Nu_Level      = paste0("nu = ", nu_val),
          Replication   = rep,
          Method        = m,
          Factor_Type   = "Shared (q)",
          Estimated_Val = item$r,
          True_Val      = q_true,
          stringsAsFactors = FALSE
        )
        
        for (s in seq_len(S_stud)) {
          rec_counter <- rec_counter + 1L
          plotting_raw_records[[rec_counter]] <- data.frame(
            Signal_Level  = sig_key,
            Nu_Level      = paste0("nu = ", nu_val),
            Replication   = rep,
            Method        = m,
            Factor_Type   = paste0("Specific (q", s, ")"),
            Estimated_Val = item$rs[s],
            True_Val      = qs_true_vec[s],
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

total_elapsed <- (proc.time() - start_time_all)[3]

# -------------------------------------------------------------------------
# 4. Summary Table & Save RDS
# -------------------------------------------------------------------------
full_plotting_df <- do.call(rbind, plotting_raw_records)

if (!is.null(full_plotting_df) && nrow(full_plotting_df) > 0) {
  for (sig_key in names(signal_grid)) {
    for (nu_val in nu_grid) {
      nu_lbl <- paste0("nu = ", nu_val)
      sub_df <- subset(full_plotting_df, Signal_Level == sig_key & Nu_Level == nu_lbl)
      if (nrow(sub_df) == 0) next
      
      cat(sprintf("\n================ [%s | %s] ================\n", sig_key, nu_lbl))
      act_m <- unique(sub_df$Method)
      acc_table <- do.call(rbind, lapply(act_m, function(m) {
        mdf <- subset(sub_df, Method == m)
        
        acc_r  <- mean(subset(mdf, Factor_Type == "Shared (q)")$Estimated_Val == q_true)
        acc_q1 <- mean(subset(mdf, Factor_Type == "Specific (q1)")$Estimated_Val == qs_true_vec[1])
        acc_q2 <- mean(subset(mdf, Factor_Type == "Specific (q2)")$Estimated_Val == qs_true_vec[2])
        acc_q3 <- mean(subset(mdf, Factor_Type == "Specific (q3)")$Estimated_Val == qs_true_vec[3])
        
        reps_m <- unique(mdf$Replication)
        joint_hits <- sapply(reps_m, function(rp) {
          r_df <- subset(mdf, Replication == rp)
          all(r_df$Estimated_Val == r_df$True_Val)
        })
        
        data.frame(
          Method      = m,
          Valid_Reps  = length(reps_m),
          Acc_r       = round(acc_r, 3),
          Acc_r1      = round(acc_q1, 3),
          Acc_r2      = round(acc_q2, 3),
          Acc_r3      = round(acc_q3, 3),
          Joint_Exact = round(mean(joint_hits), 3),
          stringsAsFactors = FALSE
        )
      }))
      print(acc_table, row.names = FALSE)
      cat("-----------------------------------------------------------------------------------\n")
    }
  }
}

output_dir <- "./scenario3res"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

current_time_stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
file_name_final    <- sprintf("%s/Plotting_Data_v3_FullSample_Reps%d_%s.rds",
                              output_dir, n_reps, current_time_stamp)

saveRDS(list(
  full_plotting_df = full_plotting_df,
  signal_grid      = signal_grid,
  nu_grid          = nu_grid,
  q_true           = q_true,
  qs_true_vec      = qs_true_vec,
  n_reps           = n_reps,
  saved_at         = current_time_stamp
), file = file_name_final)

cat(sprintf("\nSaved Scenario 3 results to: %s (Elapsed: %.2f s)\n", file_name_final, total_elapsed))