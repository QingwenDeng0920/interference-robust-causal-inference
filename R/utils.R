# utils.R
# Shared helper functions for interference-robust causal inference project
# Author: Qingwen Deng
# Date: 2026-04-11

library(tidyverse)
library(sandwich)


# ── 1. Exposure Mapping ───────────────────────────────────────────────────────

#' Compute exposure condition for each unit
#'
#' @param D Numeric vector of treatment indicators (0/1), length n
#' @param adj Adjacency matrix (n x n), symmetric, 0/1
#' @return Character vector of exposure conditions
exposure_condition <- function(D, adj) {
  stopifnot(length(D) == nrow(adj))
  nbr_treated <- as.numeric(adj %*% D > 0)
  dplyr::case_when(
    D == 1 & nbr_treated == 1 ~ "direct_spillover",
    D == 1 & nbr_treated == 0 ~ "direct_only",
    D == 0 & nbr_treated == 1 ~ "indirect_only",
    TRUE                       ~ "pure_control"
  )
}

#' Compute IPW weights for an exposure mapping
#'
#' @param exposure Character vector from exposure_condition()
#' @param X Covariate matrix for propensity estimation
#' @param target_exposure Which exposure to target (default: "direct_spillover")
#' @return Numeric vector of IPW weights (trimmed at [0.05, 0.95])
ipw_weights <- function(exposure, X, target_exposure = "direct_spillover") {
  y_bin <- as.integer(exposure == target_exposure)
  ps_m  <- glm(y_bin ~ X, family = binomial())
  ps    <- fitted(ps_m)
  ps    <- pmin(pmax(ps, 0.05), 0.95)
  ifelse(y_bin == 1, 1 / ps, 1 / (1 - ps))
}


# ── 2. Network HAC Variance ───────────────────────────────────────────────────

#' Network HAC variance estimator (Leung 2022)
#'
#' @param scores Numeric vector of influence function values (n)
#' @param dmat Distance matrix (n x n)
#' @param h Bandwidth; defaults to n^(1/4) * median(non-zero distances)
#' @param kernel One of "bartlett" (default) or "uniform"
#' @return Scalar variance estimate
network_hac <- function(scores, dmat, h = NULL, kernel = "bartlett") {
  n <- length(scores)
  if (is.null(h)) {
    d_nonzero <- dmat[lower.tri(dmat)]
    h <- n^(1/4) * median(d_nonzero[d_nonzero > 0])
  }
  K_mat <- switch(kernel,
    bartlett = pmax(1 - dmat / h, 0),
    uniform  = (dmat <= h) * 1.0,
    stop("Unknown kernel")
  )
  sum(K_mat * outer(scores, scores)) / n^2
}

#' Network HAC standard error for an OLS estimator
#'
#' @param fit lm() object
#' @param dmat Distance matrix (n x n) matching row order of fit$model
#' @param h Bandwidth (NULL = auto)
#' @return Named numeric: coefficient, HAC SE, t-stat, p-value
ols_hac_se <- function(fit, dmat, h = NULL) {
  X_mat <- model.matrix(fit)
  resid <- residuals(fit)
  bread <- solve(crossprod(X_mat))
  n     <- nrow(X_mat)
  # Meat
  scores_mat <- X_mat * resid
  if (is.null(h)) {
    d_nonzero <- dmat[lower.tri(dmat)]
    h <- n^(1/4) * median(d_nonzero[d_nonzero > 0])
  }
  K_mat <- pmax(1 - dmat / h, 0)
  meat  <- crossprod(scores_mat, K_mat %*% scores_mat)
  V_hac <- bread %*% meat %*% bread / n
  se    <- sqrt(diag(V_hac))
  coefs <- coef(fit)
  t_stat <- coefs / se
  p_val  <- 2 * pt(-abs(t_stat), df = n - ncol(X_mat))
  data.frame(coef = coefs, hac_se = se, t_stat = t_stat, p_value = p_val)
}


# ── 3. DML Helpers ────────────────────────────────────────────────────────────

#' K-fold cross-fitting: partial out nuisance via LASSO
#'
#' @param Y Outcome vector (n)
#' @param D Treatment vector (n, binary or continuous)
#' @param X Covariate matrix (n x p)
#' @param K Number of folds (default 5)
#' @param binary_D Logical: use logistic regression for D nuisance?
#' @return List: tau (estimate), D_tilde, Y_tilde, scores
dml_crossfit <- function(Y, D, X, K = 5, binary_D = TRUE) {
  n     <- length(Y)
  folds <- sample(rep(seq_len(K), length.out = n))
  D_tilde <- numeric(n)
  Y_tilde <- numeric(n)

  for (k in seq_len(K)) {
    tr  <- folds != k
    te  <- folds == k

    # Propensity / conditional mean of D
    if (binary_D) {
      cv_m <- glmnet::cv.glmnet(X[tr, ], D[tr], alpha = 1,
                                family = "binomial", nfolds = 5)
      D_hat <- predict(cv_m, newx = X[te, ], s = "lambda.min",
                       type = "response")[, 1]
      D_hat <- pmin(pmax(D_hat, 0.02), 0.98)
    } else {
      cv_m  <- glmnet::cv.glmnet(X[tr, ], D[tr], alpha = 1, nfolds = 5)
      D_hat <- predict(cv_m, newx = X[te, ], s = "lambda.min")[, 1]
    }

    # Conditional mean of Y
    cv_g  <- glmnet::cv.glmnet(X[tr, ], Y[tr], alpha = 1, nfolds = 5)
    Y_hat <- predict(cv_g, newx = X[te, ], s = "lambda.min")[, 1]

    D_tilde[te] <- D[te] - D_hat
    Y_tilde[te] <- Y[te] - Y_hat
  }

  tau   <- sum(D_tilde * Y_tilde) / sum(D_tilde^2)
  eps   <- Y_tilde - tau * D_tilde
  scores <- D_tilde * eps

  list(tau = tau, D_tilde = D_tilde, Y_tilde = Y_tilde,
       eps = eps, scores = scores)
}


# ── 4. Near/Far DiD Helpers ───────────────────────────────────────────────────

#' Classify units by distance to treatment boundary
#'
#' @param coords Matrix (n x 2) of unit coordinates
#' @param treated_coords Matrix (k x 2) of treated unit coordinates
#' @param near_threshold Distance threshold for "near" classification
#' @return Factor with levels: "treated", "near_control", "far_control"
classify_boundary <- function(coords, treated_coords, near_threshold) {
  d_to_treated <- apply(coords, 1, function(xi) {
    min(sqrt(rowSums(sweep(treated_coords, 2, xi)^2)))
  })
  dplyr::case_when(
    d_to_treated == 0          ~ "treated",
    d_to_treated <= near_threshold ~ "near_control",
    TRUE                       ~ "far_control"
  )
}

#' Estimate near/far DiD with optional network HAC SE
#'
#' Fits: Y ~ alpha_i + gamma_t + delta1*(treated*post) + delta2*(near*post)
#'
#' @param df Data frame with columns: y, unit_id, period, treated, near, post
#' @param dmat Distance matrix (n_units x n_units); if NULL, use cluster SE by unit
#' @return Tidy tibble of estimates
nearfar_did <- function(df, dmat = NULL) {
  m <- fixest::feols(y ~ treated:post + near:post | unit_id + period,
                     data = df, cluster = ~unit_id)
  res <- broom::tidy(m, conf.int = TRUE) %>%
    dplyr::filter(stringr::str_detect(term, "post"))
  res
}


# ── 5. Placebo / Sensitivity ──────────────────────────────────────────────────

#' Temporal placebo test: re-run DiD in pre-period only
#'
#' @param df Panel data frame; must include pre-period observations
#' @param pre_periods Integer vector of period values to use as "pre"
#' @param placebo_cutoff Which period to call the "fake treatment"
#' @return Coefficient on the placebo interaction
placebo_did <- function(df, pre_periods, placebo_cutoff) {
  df_pre <- df %>%
    dplyr::filter(period %in% pre_periods) %>%
    dplyr::mutate(placebo_post = as.integer(period >= placebo_cutoff))
  m <- fixest::feols(y ~ treated:placebo_post | unit_id + period,
                     data = df_pre, cluster = ~unit_id)
  coef(m)["treated:placebo_post"]
}

#' Rosenbaum sensitivity bound (binary treatment, matched pairs)
#'
#' Reports the minimum Gamma at which the null hypothesis cannot be rejected
#' at the 5% level, using Wilcoxon signed-rank test.
#'
#' @param Y1 Outcome vector for treated matched pairs
#' @param Y0 Outcome vector for control matched pairs
#' @param gamma_seq Sequence of Gamma values to test
#' @return Named list: gamma_threshold, p_values
rosenbaum_sensitivity <- function(Y1, Y0, gamma_seq = seq(1, 3, by = 0.1)) {
  diffs <- Y1 - Y0
  p_vals <- sapply(gamma_seq, function(Gamma) {
    # Upper bound on p-value under hidden bias Gamma
    n  <- length(diffs)
    r  <- rank(abs(diffs))
    w  <- sum(r[diffs > 0])  # Wilcoxon W+
    # Worst-case p under Gamma
    p_upper <- Gamma / (1 + Gamma)
    e_w  <- sum(r * p_upper)
    sd_w <- sqrt(sum(r^2 * p_upper * (1 - p_upper)))
    pnorm((w - e_w) / sd_w, lower.tail = FALSE)
  })
  threshold <- gamma_seq[min(which(p_vals > 0.05), length(gamma_seq))]
  list(gamma_threshold = threshold, gamma_seq = gamma_seq, p_values = p_vals)
}
