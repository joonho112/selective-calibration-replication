# =============================================================================
# der_workflow.R: the estimand-level DER analysis module
# =============================================================================
#
# Purpose : The thin analysis layer that sits on top of bayesRVE 0.7.0 and
#           implements the selective workflow of the paper. Four exported
#           pieces, plus the per-estimand degrees-of-freedom helper they share:
#
#             der_table()          Section 5, Steps 2-3. Per-estimand DER table
#                                  (coefficients and registered contrasts) with
#                                  the target label, the standard-error factor
#                                  sqrt(DER), the action tier T0-T4 (Table 4),
#                                  per-estimand Satterthwaite df, and the four
#                                  numerical fragility flags (Supplement S-C.2).
#             ccc_selective()      Section 5, Step 4. Block-Cholesky calibration
#                                  restricted to the flagged set F; unflagged
#                                  coordinates are returned bitwise untouched.
#                                  Reduces to the package's blanket transform
#                                  when F is the full coefficient set, which is
#                                  an acceptance test (code/tests/).
#             conservation_signed() Corollary 1. The signed conservation display
#                                  with the Cov(B_j, DEFF_j) decomposition and
#                                  the balanced finite-J deficit.
#             rescale_contrast()   Equation (2.1). The one-dimensional estimand
#                                  rescale: exact center preservation and exact
#                                  target matching in one dimension. This is the
#                                  ONLY correct route for a registered contrast
#                                  -- never project block-transformed draws.
#             sat_df_contrast()    Supplement S-C.1. The Bell-McCaffrey / two-
#                                  moment Satterthwaite df evaluated at an
#                                  estimand's own projection vectors, which at
#                                  c = e_k reproduces the per-coefficient value.
#
#           Conventions match bayesRVE v0.7.0 ccc.R (lower-Cholesky,
#           center-preserving).
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
# Reads   : nothing (pure functions)
# Writes  : nothing
# Run     : sourced by code/00_setup.R; not run directly
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

## ---- action tiers (Table 4) ------------------------------------------------
der_tier <- function(der) {
  cut(der, breaks = c(-Inf, 0.95, 1.05, 2, 4, Inf),
      labels = c("T0 over-dispersed", "T1 calibrated", "T2 mild",
                 "T3 moderate", "T4 severe"), right = TRUE)
}

## ---- per-estimand Satterthwaite df -----------------------------------------
# Generalizes the per-coefficient df to any contrast c:
#   g_j(c) = A_j' W_j X_j Q c   (n_j-vectors);  df(c) = (sum_j g_j'V_j g_j)^2 /
#            sum over pairs of (g_i' V_i g_i)(...)  — we use the standard
#   Satterthwaite form df = [tr(P)]^2 / tr(P^2) with P_{ij} = g_i' V_j-cross...
# Practical implementation follows clubSandwich's coef_test logic:
#   df(c) = (sum_j q_j)^2 / sum_j q_j^2 with q_j = (g_j' g_j)-type study
#   contributions is a *simplification*; here we implement the exact
#   two-moment form used by bayesRVE for e_k, applied to general c, given the
#   per-study projection vectors from the sandwich object internals.
# Exact transcription of bayesRVE:::.satterthwaite_df's two-moment P-matrix,
# generalized from c = e_k to arbitrary c (g_j = A_j'W_jX_jQ c). Parity with
# sw$df_satt at c = e_k is an acceptance test.
sat_df_contrast <- function(sw, c_) {
  Q <- sw$Q_bread; A_list <- sw$A_list
  W_list <- sw$W_list_cr2; X_list <- sw$X_list_cr2
  J <- length(X_list)
  g_list <- lapply(seq_len(J), function(j)
    drop(t(A_list[[j]]) %*% W_list[[j]] %*% X_list[[j]] %*% Q %*% c_))
  Xtg <- lapply(seq_len(J), function(j) crossprod(X_list[[j]], g_list[[j]]))
  P <- matrix(0, J, J)
  for (i in seq_len(J)) {
    g_i <- g_list[[i]]
    P[i, i] <- sum(g_i * solve(W_list[[i]], g_i)) -
      sum(g_i * (X_list[[i]] %*% (Q %*% (t(X_list[[i]]) %*% g_i))))
  }
  if (J > 1L) for (i in seq_len(J - 1L)) for (jj in (i + 1L):J) {
    val <- -drop(crossprod(Xtg[[i]], Q %*% Xtg[[jj]]))
    P[i, jj] <- val; P[jj, i] <- val
  }
  sum(diag(P))^2 / sum(P * P)
}

## ---- fragility checks (T-4) ------------------------------------------------
fragility_flags <- function(c_, Sigma, V, S_eff = NULL,
                            eps_denom = 1e-8, tol_rank = 1e-8) {
  K <- length(c_)
  den <- drop(t(c_) %*% Sigma %*% c_)
  num <- drop(t(c_) %*% V %*% c_)
  f1 <- {  # estimability: c in col(Sigma) via relative reconstruction residual
    sp <- svd(Sigma); r <- sum(sp$d > tol_rank * sp$d[1])
    Pc <- sp$u[, seq_len(r), drop = FALSE] %*% crossprod(sp$u[, seq_len(r), drop = FALSE], c_)
    sqrt(sum((c_ - Pc)^2)) / sqrt(sum(c_^2)) > 1e-6
  }
  f2 <- num < 0
  f3 <- den < eps_denom * sum(diag(Sigma)) / K
  f4 <- if (is.null(S_eff)) FALSE else sqrt(2 / S_eff) > 0.05
  c(rank = f1, psd = f2, denom = f3, mc_error = f4)
}

## ---- 1. der_table -----------------------------------------------------------
# Sigma: posterior covariance (KxK); V: target covariance (KxK);
# contrasts: named list of K-vectors (coefficients e_k added automatically);
# sw_internal: optional internals for per-estimand df; S_eff: effective draws.
der_table <- function(Sigma, V, coef_names = NULL, contrasts = list(),
                      target_label = "CR2-marginal", sw_internal = NULL,
                      S_eff = NULL, c0 = 1.2) {
  K <- ncol(Sigma)
  if (is.null(coef_names)) coef_names <- paste0("beta", seq_len(K) - 1)
  ests <- c(setNames(lapply(seq_len(K), function(k) { e <- rep(0, K); e[k] <- 1; e }),
                     coef_names),
            contrasts)
  rows <- lapply(names(ests), function(nm) {
    c_ <- ests[[nm]]
    den <- drop(t(c_) %*% Sigma %*% c_); num <- drop(t(c_) %*% V %*% c_)
    der <- num / den
    fl <- fragility_flags(c_, Sigma, V, S_eff)
    df_c <- if (!is.null(sw_internal))
      tryCatch(sat_df_contrast(sw_internal, c_), error = function(e) NA_real_)
      else NA_real_
    data.frame(estimand = nm, target = target_label,
               is_contrast = !(nm %in% coef_names),
               DER = der, se_factor = sqrt(pmax(der, 0)),
               tier = as.character(der_tier(der)),
               flagged = is.finite(der) && der > c0,
               df_satt = df_c,
               flag_rank = fl["rank"], flag_psd = fl["psd"],
               flag_denom = fl["denom"], flag_mc = fl["mc_error"])
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

## ---- 2. ccc_selective --------------------------------------------------------
# Block-Cholesky CCC restricted to the flagged set F (indices). Unflagged
# coordinates returned untouched. Matches bayesRVE ccc.R conventions:
#   L1 = t(chol(Sigma[F,F])), L2 = t(chol(V[F,F])), A = L2 %*% L1^{-1},
#   draws*[,F] = center_F + (draws[,F] - center_F) %*% t(A).
ccc_selective <- function(draws, center, Sigma, V, F_idx) {
  K <- ncol(draws); stopifnot(length(center) == K)
  draws_star <- draws
  method <- if (length(F_idx) == 0) "raw"
            else if (length(F_idx) == K) "ccc_blanket_equivalent"
            else "ccc_selective"
  A_F <- NULL
  if (length(F_idx) > 0) {
    SF <- Sigma[F_idx, F_idx, drop = FALSE]
    VF <- V[F_idx, F_idx, drop = FALSE]
    L1 <- t(chol((SF + t(SF)) / 2))
    L2 <- t(chol((VF + t(VF)) / 2))
    A_F <- L2 %*% forwardsolve(L1, diag(length(F_idx)))
    ctr <- center[F_idx]
    dc <- sweep(draws[, F_idx, drop = FALSE], 2L, ctr)
    draws_star[, F_idx] <- sweep(dc %*% t(A_F), 2L, -ctr)
  }
  ## verification (adapted V1-V3)
  ver <- list(
    center_dev = max(abs(colMeans(draws_star) - colMeans(draws))),
    flagged_cov_dev = if (length(F_idx) > 0) {
      Cs <- cov(draws_star[, F_idx, drop = FALSE])
      max(abs(Cs - V[F_idx, F_idx])) / max(abs(V[F_idx, F_idx]))
    } else 0,
    complement_dev = if (length(F_idx) < K) {
      comp <- setdiff(seq_len(K), F_idx)
      max(abs(draws_star[, comp, drop = FALSE] - draws[, comp, drop = FALSE]))
    } else 0)
  list(draws_star = draws_star, F = F_idx, A_F = A_F, method = method,
       verification = ver)
}

## ---- 3. conservation_signed ---------------------------------------------------
# Signed conservation display + Jensen/finite-J decomposition (theory ch08/T-1c).
conservation_signed <- function(n_j, sbar2_j, tau2, rho, DER_mu_emp = NULL, J = length(n_j)) {
  DEFF_j <- 1 + (n_j - 1) * rho
  B_j    <- tau2 / (tau2 + sbar2_j / n_j)
  DEFF_bar <- mean(DEFF_j); B_bar <- mean(B_j)
  DER_mu_thm <- DEFF_bar * (1 - B_bar)
  DER_theta_bar <- mean(B_j * DEFF_j)
  lhs <- (if (is.null(DER_mu_emp)) DER_mu_thm else DER_mu_emp) + DER_theta_bar
  signed_gap <- lhs - DEFF_bar
  jensen <- mean(B_j * DEFF_j) - B_bar * DEFF_bar        # Cov(B_j, DEFF_j)
  kappa  <- 1 - 1 / (J * (1 - B_bar) + B_bar)
  deficit_balanced <- DEFF_bar * B_bar / (J * (1 - B_bar) + B_bar)
  data.frame(rho = rho, DEFF_bar = DEFF_bar, B_bar = B_bar,
             DER_mu_used = if (is.null(DER_mu_emp)) DER_mu_thm else DER_mu_emp,
             DER_theta_bar = DER_theta_bar,
             conservation_LHS = lhs, conservation_RHS = DEFF_bar,
             signed_gap = signed_gap, signed_gap_pct = 100 * signed_gap / DEFF_bar,
             jensen_cov = jensen, finite_J_deficit_balanced = deficit_balanced,
             kappa_bar = kappa)
}

## ---- (r) rescale_contrast ------------------------------------------------------
# The manuscript's 1-D estimand rescale: exact center preservation and target
# matching in one dimension; interval via t(df) if df supplied, else quantiles.
rescale_contrast <- function(draws, c_, Sigma, V, df = NULL, level = 0.95) {
  z  <- drop(draws %*% c_)
  ctr <- mean(z)
  der <- drop(t(c_) %*% V %*% c_) / drop(t(c_) %*% Sigma %*% c_)
  zs <- ctr + sqrt(der) * (z - ctr)
  a <- (1 - level) / 2
  ci <- if (is.null(df) || !is.finite(df)) quantile(zs, c(a, 1 - a))
        else ctr + qt(c(a, 1 - a), df) * sd(zs)
  list(center = ctr, DER = der, draws_star = zs,
       ci_lower = ci[1], ci_upper = ci[2], df = df)
}
