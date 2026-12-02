MultiEFR
========

High-dimensional multi-study elliptical factor regression
=========================================================================

To robustly estimate covariate effects and extract study-shared and study-specific latent features from heavy-tailed data derived from multiple heterogeneous sources under covariate-factor confounding, we introduce a high-dimensional multi-study elliptical factor regression model, called MultiEFR, which jointly adjusts for latent confounding and accounts for source heterogeneity without requiring finite second moments.

"MultiEFR" depends on the 'Rcpp' and 'RcppArmadillo' packages, which requires appropriate setup of your computer. For users who have set up their system properly for compiling C++ files, the following installation command will work.

### Install from GitHub
```R
if (!require("remotes", quietly = TRUE))
    install.packages("remotes")
remotes::install_github("RRuihan-Zhang/MultiEFR", build_vignettes = TRUE)
```

### Quick Start
Quick Start
-----------

```R
library(MultiEFR)

# 1. Generate high-dimensional multi-study confounded data with heavy-tailed t_2 errors
dat <- generate_sim_data(
  seed       = 1,
  nvec       = c(80, 100),
  p          = 300,
  d_cov      = 3,
  q          = 3,
  qs_vec     = c(2, 2),
  rho        = c(0.5, 0.5),
  sigma2_eps = c(0.4, 0.6),
  nu         = 2
)

# 2. Select the number of shared and study-specific factors
sel <- selectFac.EFR(
  dat$XList, dat$ZList,
  q_max   = 10,
  C_eta   = 0.3,
  verbose = FALSE
)

# 3. Fit the MultiEFR model
fit <- fit_EFR(dat$XList, dat$ZList, q = sel$hq, qs_vec = sel$hqs_vec, verbose = FALSE)

# 4. Inspect estimated factor numbers and model outputs
print(sel$hq)               # Estimated shared factors (3)
print(sel$hqs_vec)          # Estimated study-specific factors (2, 2)
print(fit$beta[, 1:5])      # Estimated regression coefficients (first 5 responses)
print(dim(fit$A))           # Dimensions of shared loading matrix A (300 x 3)
print(lapply(fit$B, dim))   # Dimensions of study-specific loading matrices B_s
```

### Usage
For usage examples and guided walkthroughs, check the `vignettes` directory of the repo or our [official website](https://rruihan-zhang.github.io/MultiEFR/).

- [Getting Started with MultiEFR](https://rruihan-zhang.github.io/MultiEFR/articles/MultiEFR_tutorial.html)

### Simulated codes
For the codes in the simulation study, check the [simuCodes](https://github.com/RRuihan-Zhang/MultiEFR/tree/main/simuCodes) directory of the repo.

### News
MultiEFR version 0.1.0 released! (2026-11-30)

### Authors
Ruihan Zhang (Maintainer)
Wei Liu
