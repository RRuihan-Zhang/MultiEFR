#include <RcppArmadillo.h>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace arma;
using namespace Rcpp;
using namespace std;

// =========================================================================
// 1. 高精度计时器 (内部支撑)
// =========================================================================
struct StepTimer {
  std::chrono::high_resolution_clock::time_point start;
  StepTimer() { start = std::chrono::high_resolution_clock::now(); }
  double elapsed_ms() {
    auto end = std::chrono::high_resolution_clock::now();
    return std::chrono::duration<double, std::milli>(end - start).count();
  }
  void reset() { start = std::chrono::high_resolution_clock::now(); }
};

// =========================================================================
// 2. 截断 SVD 分解核 (基于 R 扩展包 irlba)
// =========================================================================
List irlbaCpp_robust(const mat& X, const int& nv) {
  int max_k = std::min(X.n_rows, X.n_cols) - 1;
  int k = (nv > max_k) ? max_k : nv;
  if (k < 1) k = 1;
  
  int min_dim = std::min(X.n_rows, X.n_cols);
  int work_val = std::min(min_dim, std::max(20, 2 * k + 1));
  
  mat X_safe = X;
  if (X_safe.is_empty() || norm(X_safe, "fro") < 1e-10) {
    X_safe.diag() += 1e-6;
  }
  
  Environment irlba_env = Environment::namespace_env("irlba");
  Function f_irlba = irlba_env["irlba"];
  
  List res = f_irlba(
    Named("A") = X_safe,
    Named("nv") = k,
    Named("work") = work_val,
    Named("maxit") = 1000
  );
  
  mat U_mat = as<mat>(res["u"]);
  vec d_vec = as<vec>(res["d"]);
  mat V_mat = as<mat>(res["v"]);
  
  uword real_k = std::min({ static_cast<uword>(k), 
                          d_vec.n_elem, 
                          static_cast<uword>(U_mat.n_cols), 
                          static_cast<uword>(V_mat.n_cols) });
  if (real_k < 1) real_k = 1;
  
  return List::create(
    Named("u") = U_mat.cols(0, real_k - 1),
    Named("d") = d_vec.head(real_k),
    Named("v") = V_mat.cols(0, real_k - 1)
  );
}

// =========================================================================
// 3. 稳健 Kendall's Tau 散度矩阵求解器 (OpenMP 加速与 BLAS GEMM 优化)
// =========================================================================
// [[Rcpp::export]]
arma::mat SK_pair_MC_cpp_fast(const arma::mat& X, int m, int n_threads = 0) {
  int n = X.n_rows;
  int p = X.n_cols;
  if (n < 2) return arma::eye<arma::mat>(p, p) * 1e-6;
  
  arma::uvec i_idx = arma::randi<arma::uvec>(m, arma::distr_param(0, n - 1));
  arma::uvec j_idx = arma::randi<arma::uvec>(m, arma::distr_param(0, n - 1));
  for (int k = 0; k < m; k++) {
    while (j_idx(k) == i_idx(k)) {
      j_idx(k) = arma::randi<arma::uvec>(1, arma::distr_param(0, n - 1))(0);
    }
  }
  
  arma::mat D(m, p, arma::fill::zeros);
  
#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#pragma omp parallel for schedule(static)
  for (int k = 0; k < m; k++) {
    arma::rowvec d = X.row(i_idx(k)) - X.row(j_idx(k));
    double dot_val = arma::dot(d, d);
    if (dot_val > 1e-12) {
      D.row(k) = d / std::sqrt(dot_val);
    }
  }
#else
  for (int k = 0; k < m; k++) {
    arma::rowvec d = X.row(i_idx(k)) - X.row(j_idx(k));
    double dot_val = arma::dot(d, d);
    if (dot_val > 1e-12) {
      D.row(k) = d / std::sqrt(dot_val);
    }
  }
#endif
  
  arma::mat TK = (D.t() * D) / double(m);
  return TK;
}

// [[Rcpp::export]]
arma::mat SK_pair_MC_cpp_parallel(const arma::mat& X, int m, int n_threads = 0) {
  return SK_pair_MC_cpp_fast(X, m, n_threads);
}

// [[Rcpp::export]]
arma::mat SK_subsample_fast_cpp_parallel(const arma::mat& X, double rate = 1.0, int n_threads = 0) {
  int n = X.n_rows;
  int p = X.n_cols;
  if (n < 2) return arma::eye<arma::mat>(p, p) * 1e-6;
  
  // 当 rate >= 1.0 时，精确计算全量 n*(n-1)/2 对样本，严格对齐论文公式
  if (rate >= 1.0) {
    long long total_pairs = static_cast<long long>(n) * (n - 1) / 2;
    arma::mat D(total_pairs, p, arma::fill::zeros);
    
#ifdef _OPENMP
    if (n_threads > 0) omp_set_num_threads(n_threads);
#pragma omp parallel for schedule(dynamic)
#endif
    for (int i = 0; i < n - 1; ++i) {
      long long base_idx = static_cast<long long>(i) * n - static_cast<long long>(i) * (i + 1) / 2;
      for (int j = i + 1; j < n; ++j) {
        arma::rowvec d = X.row(i) - X.row(j);
        double dot_val = arma::dot(d, d);
        if (dot_val > 1e-12) {
          D.row(base_idx + (j - i - 1)) = d / std::sqrt(dot_val);
        }
      }
    }
    return (D.t() * D) / static_cast<double>(total_pairs);
  }
  
  int m = std::max(100, static_cast<int>(std::round(n * (n - 1) * 0.5 * rate)));
  return SK_pair_MC_cpp_fast(X, m, n_threads);
}

// 内部辅助：根据 sampling_method 统一调度散度矩阵计算
static arma::mat compute_scatter_dispatch(const arma::mat& X,
                                          int sampling_method,
                                          double subsample_rate,
                                          int sample_pairs,
                                          int n_threads) {
  if (sampling_method == 1) {
    return SK_subsample_fast_cpp_parallel(X, subsample_rate, n_threads);
  } else {
    int ns = X.n_rows;
    int m_pairs = (sample_pairs <= 1)
      ? std::max(2, static_cast<int>(std::round(ns * std::log(static_cast<double>(ns)))))
        : sample_pairs;
    return SK_pair_MC_cpp_fast(X, m_pairs, n_threads);
  }
}

// =========================================================================
// 4. 多元 Huber-Ridge 回归优化器
// =========================================================================
// [[Rcpp::export]]
arma::mat solve_multivariate_huber_ridge_cpp(const std::vector<arma::mat>& Z_list, const std::vector<arma::mat>& X_list, 
                                       double lambda, int max_iter = 3, double tol = 1e-3) {
  int S = Z_list.size();
  int k_cov = Z_list[0].n_cols;
  int p = X_list[0].n_cols;
  
  mat Sum_ZTZ = zeros<mat>(k_cov, k_cov);
  mat Sum_ZTX = zeros<mat>(k_cov, p);
  for (int s = 0; s < S; ++s) {
    Sum_ZTZ += Z_list[s].t() * Z_list[s];
    Sum_ZTX += Z_list[s].t() * X_list[s];
  }
  mat beta = solve(Sum_ZTZ + lambda * eye<mat>(k_cov, k_cov), Sum_ZTX);
  
  for (int iter = 0; iter < max_iter; ++iter) {
    int total_rows = 0;
    for (int s = 0; s < S; ++s) total_rows += Z_list[s].n_rows;
    vec all_row_norms(total_rows);
    
    int row_counter = 0;
    for (int s = 0; s < S; ++s) {
      mat E_s = X_list[s] - Z_list[s] * beta;
      vec row_norms = sqrt(sum(square(E_s), 1)) / std::sqrt(p);
      all_row_norms.subvec(row_counter, row_counter + Z_list[s].n_rows - 1) = row_norms;
      row_counter += Z_list[s].n_rows;
    }
    
    double med_norm = median(all_row_norms);
    double tau = 1.345 * (med_norm / 0.6745 + 1e-5); 
    
    mat Sum_ZTZ_weighted = zeros<mat>(k_cov, k_cov);
    mat Sum_ZTX_weighted = zeros<mat>(k_cov, p);
    
    for (int s = 0; s < S; ++s) {
      int ns = Z_list[s].n_rows;
      mat E_s = X_list[s] - Z_list[s] * beta;
      vec row_norms = sqrt(sum(square(E_s), 1)) / std::sqrt(p);
      
      vec w_s(ns);
      for (int i = 0; i < ns; ++i) {
        if (row_norms(i) <= tau) w_s(i) = 1.0;
        else w_s(i) = tau / (row_norms(i) + 1e-12); 
      }
      
      Sum_ZTZ_weighted += Z_list[s].t() * (Z_list[s].each_col() % w_s);
      Sum_ZTX_weighted += Z_list[s].t() * (X_list[s].each_col() % w_s);
    }
    
    mat beta_new = solve(Sum_ZTZ_weighted + lambda * eye<mat>(k_cov, k_cov), Sum_ZTX_weighted);
    double diff = norm(beta_new - beta, "fro") / (norm(beta, "fro") + 1e-6);
    beta = beta_new;
    if (diff < tol) break;
  }
  
  return beta;
}

// 供 C++ 内部调用的同名映射
mat solve_multivariate_huber_ridge_fast(const std::vector<mat>& Z_list, const std::vector<mat>& X_list, 
                                        double lambda, int max_iter = 3, double tol = 1e-3) {
  return solve_multivariate_huber_ridge_cpp(Z_list, X_list, lambda, max_iter, tol);
}

// =========================================================================
// 5. 单中心 Huber-IRLS 因子得分更新核 (精确联合加权最小二乘，对齐 Eq. 4)
// =========================================================================
void update_FH_huber_cpp(const mat& Xs, const mat& A, const mat& B, mat& Fs, mat& Hs,
                         const double c1 = 1.345, const double c2 = 0.6745,
                         const int maxIter = 10, const double tol = 1e-4, const bool verbose = false) {
  int ns = Xs.n_rows;
  int p  = Xs.n_cols;
  int r  = A.n_cols;
  int rs = B.n_cols;
  int q_tot = r + rs;
  uword total_elems = static_cast<uword>(ns) * static_cast<uword>(p);
  
  // 拼接联合载荷矩阵 L = [A, B] (p x (r + r_s))
  mat L = join_rows(A, B);
  mat U_joint = join_rows(Fs, Hs); // (ns x (r + r_s))
  
  mat W = ones<mat>(ns, p);
  mat R(ns, p);
  vec obj = zeros<vec>(maxIter);
  
  for (int it = 0; it < maxIter; it++) {
    R = Xs - U_joint * L.t();
    
    int sample_size = std::min(static_cast<uword>(200000), total_elems);
    vec sample_absR(sample_size);
    for (int idx = 0; idx < sample_size; ++idx) {
      int rand_row = randi<int>(distr_param(0, ns - 1));
      int rand_col = randi<int>(distr_param(0, p - 1));
      sample_absR(idx) = std::abs(R(rand_row, rand_col));
    }
    
    double medAbsR = median(sample_absR);
    double tau = c1 * (medAbsR / c2 + 1e-6);
    
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (uword k = 0; k < total_elems; k++) {
      double ar = std::abs(R(k));
      W(k) = (ar <= tau) ? 1.0 : (tau / ar);
    }
    
    // 按样本 i 精确求解 (L^T diag(w_i) L) u_i = L^T (w_i % x_i)
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ns; ++i) {
      vec wi = W.row(i).t();
      vec xi = Xs.row(i).t();
      mat Lw = L.each_col() % wi;
      mat Gram = L.t() * Lw + 1e-8 * eye<mat>(q_tot, q_tot);
      vec rhs  = Lw.t() * xi;
      vec ui   = solve(Gram, rhs, solve_opts::fast);
      U_joint.row(i) = ui.t();
    }
    
    R = Xs - U_joint * L.t();
    double loss = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:loss) schedule(static)
#endif
    for (uword k = 0; k < total_elems; k++) {
      double ar = std::abs(R(k));
      if (ar <= tau) loss += 0.5 * ar * ar;
      else loss += tau * ar - 0.5 * tau * tau;
    }
    obj(it) = loss;
    
    if (verbose) Rprintf("iter %d obj = %.6f\n", it + 1, loss);
    if (it > 0 && std::abs(obj(it) - obj(it - 1)) / (obj(it - 1) + 1e-12) < tol) break;
  }
  
  Fs = U_joint.cols(0, r - 1);
  Hs = U_joint.cols(r, q_tot - 1);
}

// =========================================================================
// 6. 统一标准的 C++ 端 Full-Sample 两阶段投影去混杂回归求解器
//    (删除交叉拟合，直接基于全样本运行并保留完整高精度计时)
// =========================================================================
// [[Rcpp::export]]
List EFR_estimate_beta_full_cpp(List XList_centered,
                                List ZList_centered,
                                int q,
                                arma::vec qs_vec,
                                double lambda_val = 1e-6,
                                bool use_huber = true,
                                double subsample_rate = 1.0,
                                int n_threads = 4,
                                int sampling_method = 1,
                                int sample_pairs = 0,
                                bool verbose = false) {
#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#endif
  
  StepTimer total_timer;
  int S = XList_centered.size();
  int p = as<mat>(XList_centered[0]).n_cols;
  int k_cov = as<mat>(ZList_centered[0]).n_cols;
  
  std::vector<mat> X_full(S), Z_full(S);
  for (int s = 0; s < S; ++s) {
    X_full[s] = as<mat>(XList_centered[s]);
    Z_full[s] = as<mat>(ZList_centered[s]);
  }
  
  // Step 1: Study-Specific 初始代理回归 (全样本单中心独立求解)
  StepTimer timer_step;
  std::vector<mat> beta_init_vec(S);
  Rcpp::List beta_init_list(S);
  
  for (int s = 0; s < S; ++s) {
    if (use_huber) {
      std::vector<mat> Z_s = { Z_full[s] };
      std::vector<mat> X_s = { X_full[s] };
      beta_init_vec[s] = solve_multivariate_huber_ridge_fast(Z_s, X_s, lambda_val, 8, 1e-3);
    } else {
      beta_init_vec[s] = solve(Z_full[s].t() * Z_full[s] + lambda_val * eye<mat>(k_cov, k_cov),
                               Z_full[s].t() * X_full[s]);
    }
    beta_init_list[s] = beta_init_vec[s];
  }
  double t_init = timer_step.elapsed_ms();
  
  // Step 2: 提取全样本潜空间正交补投影算子基底
  timer_step.reset();
  std::vector<mat> U_full(S);
  for (int s = 0; s < S; ++s) {
    int r_tot_s = std::min(p - 1, q + static_cast<int>(qs_vec(s)));
    mat Resid_s = X_full[s] - Z_full[s] * beta_init_vec[s];
    mat K_s = compute_scatter_dispatch(Resid_s, sampling_method, subsample_rate, sample_pairs, n_threads);
    List svd_s = irlbaCpp_robust(K_s, r_tot_s);
    U_full[s] = as<mat>(svd_s["v"]);
  }
  double t_proj_scatter = timer_step.elapsed_ms();
  
  // Step 3: 全样本低秩正交补投影清洗与联合回归
  timer_step.reset();
  std::vector<mat> X_proj_full(S);
  Rcpp::List P_perp_list(S);
  
  for (int s = 0; s < S; ++s) {
    mat Us = U_full[s];
    // 代数恒等式变换: X * (I - U * U^T) ==> X - (X * U) * U^T
    X_proj_full[s] = X_full[s] - (X_full[s] * Us) * Us.t();
    P_perp_list[s] = eye<mat>(p, p) - Us * Us.t();
  }
  
  mat beta_final;
  if (use_huber) {
    beta_final = solve_multivariate_huber_ridge_fast(Z_full, X_proj_full, lambda_val, 8, 1e-3);
  } else {
    mat Sum_ZTZ = zeros<mat>(k_cov, k_cov);
    mat Sum_ZTX = zeros<mat>(k_cov, p);
    for (int s = 0; s < S; ++s) {
      Sum_ZTZ += Z_full[s].t() * Z_full[s];
      Sum_ZTX += Z_full[s].t() * X_proj_full[s];
    }
    beta_final = solve(Sum_ZTZ + lambda_val * eye<mat>(k_cov, k_cov), Sum_ZTX);
  }
  double t_final = timer_step.elapsed_ms();
  
  double total_ms = total_timer.elapsed_ms();
  if (verbose) {
    Rprintf("\n================ [EFR C++ Full-Sample Engine] ================\n");
    Rprintf("1. Study-Specific Pilot Beta : %.2f ms (%.1f%%)\n", t_init, 100.0 * t_init / total_ms);
    Rprintf("2. Ks & Latent Projectors    : %.2f ms (%.1f%%)\n", t_proj_scatter, 100.0 * t_proj_scatter / total_ms);
    Rprintf("3. Full-Sample Regression    : %.2f ms (%.1f%%)\n", t_final, 100.0 * t_final / total_ms);
    Rprintf("--------------------------------------------------------------\n");
    Rprintf("Full-Sample Stage 1 Total    : %.2f ms (%.2f s)\n", total_ms, total_ms / 1000.0);
    Rprintf("==============================================================\n\n");
  }
  
  return List::create(
    Named("beta")      = beta_final,
    Named("beta_init") = beta_init_list,
    Named("P_perp")    = P_perp_list,
    Named("timing_ms") = NumericVector::create(
      Named("pilot_beta")    = t_init,
      Named("proj_scatter")  = t_proj_scatter,
      Named("stage2_reg")    = t_final,
      Named("total_ms")      = total_ms
    )
  );
}

// =========================================================================
// 7. 潜因子个数选择引擎 (严格对齐论文 Section 4.1 & 4.2 公式)
//    - 直接基于试点残差特征向量 \widetilde{U}_s(\hat{q}_s) 构造 \breve{P}
//    - 正则化特征值比定 \hat{q}_s + 阈值计数定 \hat{r} 与 \hat{r}_s
// =========================================================================
// [[Rcpp::export]]
List EFR_select_fac_profiled(List XList, List ZList, 
                             int q_max = 10, 
                             double lambda_val = 1e-6,
                             bool use_huber = true,
                             double C_c = 0.002,
                             double C_eta = 1.0,
                             bool min_specific_one = false,
                             double subsample_rate = 1.0,
                             int sampling_method = 1,
                             int sample_pairs = 0, 
                             int n_threads = 4,
                             bool verbose = true) {
#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#endif
  
  StepTimer total_timer;
  int S = XList.size();
  int p = as<mat>(XList[0]).n_cols;
  int k_cov = as<mat>(ZList[0]).n_cols;
  
  // 1. 各中心独立求解初始代理回归系数 \hat{\beta}_\dagger^{(s)}
  StepTimer timer_step;
  std::vector<mat> beta_init_list(S);
  for (int s = 0; s < S; ++s) {
    mat Xs = as<mat>(XList[s]);
    mat Zs = as<mat>(ZList[s]);
    if (use_huber) {
      std::vector<mat> Z_s = { Zs };
      std::vector<mat> X_s = { Xs };
      beta_init_list[s] = solve_multivariate_huber_ridge_fast(Z_s, X_s, lambda_val, 8, 1e-3);
    } else {
      beta_init_list[s] = solve(Zs.t() * Zs + lambda_val * eye<mat>(k_cov, k_cov), Zs.t() * Xs);
    }
  }
  double t_beta_init = timer_step.elapsed_ms();
  
  // 2. 正则化特征值比 (Eq. 5) 确定各中心总因子数 \hat{q}_s = r + r_s
  timer_step.reset();
  int qd_probe = std::min(p - 1, q_max);
  vec hq_total_vec(S, fill::zeros);
  vec c_sNp_vec(S, fill::zeros);
  field<mat> U_total_list(S);
  List er_ratio_list(S);
  
  int n_total = 0;
  int m_min = p;
  for (int s = 0; s < S; ++s) {
    int ns = as<mat>(XList[s]).n_rows;
    n_total += ns;
    m_min = std::min(m_min, std::min(ns, p));
  }
  
  for (int s = 0; s < S; ++s) {
    mat Xs = as<mat>(XList[s]);
    mat Zs = as<mat>(ZList[s]);
    int ns = Xs.n_rows;
    mat Resid_s = Xs - Zs * beta_init_list[s];
    
    mat K_s = compute_scatter_dispatch(Resid_s, sampling_method, subsample_rate, sample_pairs, n_threads);
    List svd_Bs = irlbaCpp_robust(K_s, qd_probe + 1);
    vec eig_B = arma::clamp(as<vec>(svd_Bs["d"]), 0.0, arma::datum::inf);
    mat U_Bs = as<mat>(svd_Bs["v"]);
    U_total_list(s) = U_Bs;
    
    double m_s = static_cast<double>(std::min(ns, p));
    double c_sNp = C_c * std::log(1.0 + m_s) / std::sqrt(m_s);
    c_sNp_vec(s) = c_sNp;
    
    int search_q = std::min(qd_probe, static_cast<int>(eig_B.n_elem) - 1);
    vec ratio_B(search_q, fill::zeros);
    for (int k = 0; k < search_q; ++k) {
      ratio_B(k) = (eig_B(k) + c_sNp) / (eig_B(k + 1) + c_sNp);
    }
    hq_total_vec(s) = ratio_B.index_max() + 1;
    er_ratio_list[s] = ratio_B;
  }
  double t_kendall_scatter = timer_step.elapsed_ms();
  
  // 3. 基于试点特征向量构造 \breve{P} 并用阈值计数法 (Eq. 6-7) 定 \hat{r} 与 \hat{r}_s
  timer_step.reset();
  mat P_bar = zeros<mat>(p, p);
  for (int s = 0; s < S; ++s) {
    mat Xs = as<mat>(XList[s]);
    int qs_s = static_cast<int>(hq_total_vec(s));
    mat U_s = U_total_list(s).cols(0, qs_s - 1);
    mat P_s = U_s * U_s.t();
    double w = static_cast<double>(Xs.n_rows) / static_cast<double>(n_total);
    P_bar += w * P_s;
  }
  
  int q_min = static_cast<int>(hq_total_vec.min());
  List svd_bar = irlbaCpp_robust(P_bar, q_min);
  vec eig_P = as<vec>(svd_bar["d"]).head(q_min);
  
  double h_Np = std::log(1.0 + static_cast<double>(m_min)) / std::sqrt(static_cast<double>(m_min));
  double eta_Np = std::min(0.5, C_eta * std::sqrt(h_Np));
  
  int r_hat = 0;
  for (int j = 0; j < q_min; ++j) {
    if (eig_P(j) > (1.0 - eta_Np)) r_hat++;
  }
  
  vec rs_hat_vec = hq_total_vec - static_cast<double>(r_hat);
  if (min_specific_one) {
    for (int s = 0; s < S; ++s) {
      if (rs_hat_vec(s) < 1.0) rs_hat_vec(s) = 1.0;
    }
  }
  double t_svd_ratios = timer_step.elapsed_ms();
  
  double total_ms = total_timer.elapsed_ms();
  if (verbose) {
    Rprintf("\n================ [EFR C++ Factor Selection Engine] ================\n");
    Rprintf("1. Study-Specific Pilot Beta : %.2f ms (%.1f%%)\n", t_beta_init, 100.0 * t_beta_init / total_ms);
    Rprintf("2. Ks & hat_q_s (Reg-ER)     : %.2f ms (%.1f%%)\n", t_kendall_scatter, 100.0 * t_kendall_scatter / total_ms);
    Rprintf("3. P_breve & hat_r (Thresh)  : %.2f ms (%.1f%%)\n", t_svd_ratios, 100.0 * t_svd_ratios / total_ms);
    Rprintf("-------------------------------------------------------------------\n");
    Rprintf("Factor Selection Total Time  : %.2f ms (%.2f s) | hat_r = %d (eta_Np = %.3f)\n", 
            total_ms, total_ms / 1000.0, r_hat, eta_Np);
    Rprintf("===================================================================\n\n");
  }
  
  return List::create(
    Named("hq")           = r_hat,
    Named("hqs_vec")      = rs_hat_vec,
    Named("hq_total_vec") = hq_total_vec,
    Named("eigvals_Pbar") = eig_P,
    Named("eta_Np")       = eta_Np,
    Named("c_sNp_vec")    = c_sNp_vec,
    Named("eig_ratio_K")  = er_ratio_list
  );
}

// =========================================================================
// 8. OP 路径潜空间与因子得分提取 (保留计时)
// =========================================================================
// [[Rcpp::export]]
List EFR_extract_space_OP_cpp(List XList_residuals, int q, arma::vec qs_vec, 
                              double subsample_rate, int n_threads,
                              int sampling_method, int sample_pairs, 
                              double epsObj, int maxIter, bool verbose) {
#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#endif
  
  StepTimer total_timer;
  int S = XList_residuals.size();
  int p = as<mat>(XList_residuals[0]).n_cols;
  double sqrt_p = std::sqrt(static_cast<double>(p));
  
  field<mat> Xsf(S), hBf(S), hFf(S), hHf(S);
  int n_total = 0;
  for (int s = 0; s < S; ++s) {
    mat Xtmp = as<mat>(XList_residuals[s]);
    Xsf(s) = Xtmp;
    n_total += Xtmp.n_rows;
  }
  
  // 1. 构造加权投影矩阵 P_bar
  StepTimer timer_step;
  mat P_bar = zeros<mat>(p, p); 
  
  for (int s = 0; s < S; ++s) {
    mat K_tmp = compute_scatter_dispatch(Xsf(s), sampling_method, subsample_rate, sample_pairs, n_threads);
    int r_tot_s = std::min(p - 1, q + static_cast<int>(qs_vec(s)));
    List svd_s = irlbaCpp_robust(K_tmp, r_tot_s);
    mat U_leading = as<mat>(svd_s["v"]);
    mat P_s = U_leading * U_leading.t();
    double w = double(Xsf(s).n_rows) / double(n_total);
    P_bar += w * P_s; 
  }
  
  // 2. 估计共有因子载荷 A = sqrt(p) * Gamma_hat
  List svd_bar = irlbaCpp_robust(P_bar, q);
  mat hA = sqrt_p * as<mat>(svd_bar["v"]);
  double t_shared_A = timer_step.elapsed_ms();
  
  // 3. 正交补空间剥离特异载荷 B_s (注意 P_A = hA * hA^T / p)
  timer_step.reset();
  for (int s = 0; s < S; ++s) {
    mat XA = Xsf(s) * hA;
    mat R = Xsf(s) - (XA * hA.t()) / static_cast<double>(p); 
    mat K_tmp = compute_scatter_dispatch(R, sampling_method, subsample_rate, sample_pairs, n_threads);
    int qs_s = std::min(p - 1, static_cast<int>(qs_vec(s)));
    List svd_r = irlbaCpp_robust(K_tmp, qs_s);
    hBf(s) = sqrt_p * as<mat>(svd_r["v"]);
  }
  double t_spec_B = timer_step.elapsed_ms();
  
  // 4. Huber-IRLS 迭代更新因子得分
  timer_step.reset();
  for (int s = 0; s < S; ++s) {
    hFf(s) = (Xsf(s) * hA) / static_cast<double>(p);
    hHf(s) = (Xsf(s) * hBf(s)) / static_cast<double>(p);
  }
  
  vec Obj = zeros<vec>(maxIter);
  Obj(0) = -1e2;
  for (int iter = 1; iter < maxIter; ++iter) {
    for (int s = 0; s < S; ++s) {
      update_FH_huber_cpp(Xsf(s), hA, hBf(s), hFf(s), hHf(s), 1.345, 0.6745, 2, 1e-3, false);
    }
    double obj_now = 0.0;
    for (int s = 0; s < S; ++s) {
      mat R = Xsf(s) - hFf(s) * hA.t() - hHf(s) * hBf(s).t();
      obj_now += accu(square(R));
    }
    Obj(iter) = obj_now;
    if (std::abs((Obj(iter) - Obj(iter - 1)) / Obj(iter - 1)) < epsObj) {
      Obj = Obj.head(iter + 1);
      break;
    }
  }
  double t_scores_FH = timer_step.elapsed_ms();
  double total_ms = total_timer.elapsed_ms();
  
  if (verbose) {
    Rprintf("[EFR OP Extraction] A: %.2f ms | B: %.2f ms | F&H: %.2f ms | Total: %.2f ms\n",
            t_shared_A, t_spec_B, t_scores_FH, total_ms);
  }
  
  List F_out(S), H_out(S), B_out(S);
  for (int s = 0; s < S; ++s) {
    F_out[s] = hFf(s); H_out[s] = hHf(s); B_out[s] = hBf(s);
  }
  
  return List::create(
    Named("F")         = F_out,
    Named("H")         = H_out,
    Named("A")         = hA,
    Named("B")         = B_out,
    Named("Obj")       = Obj,
    Named("timing_ms") = NumericVector::create(
      Named("shared_A")  = t_shared_A,
      Named("spec_B")    = t_spec_B,
      Named("scores_FH") = t_scores_FH,
      Named("total_ms")  = total_ms
    )
  );
}

// =========================================================================
// 9. SP 路径潜空间与因子得分提取 (保留计时)
// =========================================================================
// [[Rcpp::export]]
List EFR_extract_space_SP_cpp(List XList_residuals, int q, arma::vec qs_vec, 
                              double subsample_rate, int n_threads, 
                              int sampling_method, int sample_pairs, 
                              double epsObj, int maxIter, bool verbose) {
#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#endif
  
  StepTimer total_timer;
  int S = XList_residuals.size();
  int p = as<mat>(XList_residuals[0]).n_cols;
  double sqrt_p = std::sqrt(static_cast<double>(p));
  
  field<mat> Xsf(S), hBf(S), hFf(S), hHf(S);
  int n_total = 0;
  for (int s = 0; s < S; ++s) {
    mat Xtmp = as<mat>(XList_residuals[s]);
    Xsf(s) = Xtmp;
    n_total += Xtmp.n_rows;
  }
  
  StepTimer timer_step;
  mat hK_pool = zeros<mat>(p, p);
  for (int s = 0; s < S; ++s) {
    mat K_tmp = compute_scatter_dispatch(Xsf(s), sampling_method, subsample_rate, sample_pairs, n_threads);
    double w = double(Xsf(s).n_rows) / double(n_total);
    hK_pool += w * K_tmp;
  }
  
  List svd_pool = irlbaCpp_robust(hK_pool, q);
  mat hA = sqrt_p * as<mat>(svd_pool["v"]); 
  vec eigvals_A = as<vec>(svd_pool["d"]);
  double t_shared_A = timer_step.elapsed_ms();
  
  timer_step.reset();
  List eigvals_B_list(S); 
  for (int s = 0; s < S; ++s) {
    mat XA = Xsf(s) * hA;
    mat R = Xsf(s) - (XA * hA.t()) / static_cast<double>(p); 
    mat K_tmp = compute_scatter_dispatch(R, sampling_method, subsample_rate, sample_pairs, n_threads);
    int qs_s = std::min(p - 1, static_cast<int>(qs_vec(s)));
    List svd_r = irlbaCpp_robust(K_tmp, qs_s);
    hBf(s) = sqrt_p * as<mat>(svd_r["v"]);
    eigvals_B_list[s] = as<vec>(svd_r["d"]); 
  }
  double t_spec_B = timer_step.elapsed_ms();
  
  timer_step.reset();
  for (int s = 0; s < S; ++s) {
    hFf(s) = (Xsf(s) * hA) / static_cast<double>(p);
    hHf(s) = (Xsf(s) * hBf(s)) / static_cast<double>(p);
  }
  
  vec Obj = zeros<vec>(maxIter);
  Obj(0) = -1e2;
  for (int iter = 1; iter < maxIter; ++iter) {
    for (int s = 0; s < S; ++s) {
      update_FH_huber_cpp(Xsf(s), hA, hBf(s), hFf(s), hHf(s), 1.345, 0.6745, 2, 1e-3, false);
    }
    double obj_now = 0.0;
    for (int s = 0; s < S; ++s) {
      mat R = Xsf(s) - hFf(s) * hA.t() - hHf(s) * hBf(s).t();
      obj_now += accu(square(R));
    }
    Obj(iter) = obj_now;
    if (std::abs((Obj(iter) - Obj(iter - 1)) / Obj(iter - 1)) < epsObj) {
      Obj = Obj.head(iter + 1);
      break;
    }
  }
  double total_ms = total_timer.elapsed_ms();
  double t_scores_FH = timer_step.elapsed_ms();
  if (verbose) {
    Rprintf("[EFR SP Extraction] A: %.2f ms | B: %.2f ms | F&H: %.2f ms | Total: %.2f ms\n",
            t_shared_A, t_spec_B, t_scores_FH, total_ms);
  }
  
  List F_out(S), H_out(S), B_out(S);
  for (int s = 0; s < S; ++s) {
    F_out[s] = hFf(s); H_out[s] = hHf(s); B_out[s] = hBf(s);
  }
  
  return List::create(
    Named("F")         = F_out,
    Named("H")         = H_out,
    Named("A")         = hA,
    Named("B")         = B_out,
    Named("eigvals_A") = eigvals_A,
    Named("eigvals_B") = eigvals_B_list, 
    Named("Obj")       = Obj,
    Named("timing_ms") = NumericVector::create(
      Named("shared_A")  = t_shared_A,
      Named("spec_B")    = t_spec_B,
      Named("scores_FH") = t_scores_FH,
      Named("total_ms")  = total_ms
    )
  );
}