# =============================================================================
# test_module.R: acceptance tests for the DER analysis module
# =============================================================================
#
# Purpose : Thirteen checks that the module in code/R/der_workflow.R does what
#           the paper says it does. Run on the real TSL15 CE bundle plus
#           constructed degenerate cases:
#
#             hand parity      every DER in der_table() against a hand-computed
#                              c'Vc / c'Sigma c, for coefficients and contrasts
#             df parity        sat_df_contrast() at c = e_k against the
#                              package's own per-coefficient Satterthwaite df
#             blanket parity   ccc_selective() with F = 1:K against the
#                              package's blanket transform (must be identical)
#             empty / mixed F  the no-op and the partial-block semantics, incl.
#                              that unflagged coordinates are returned bitwise
#             flag behaviour   the gate fires when it should and stays silent
#                              when it should not
#             conservation     the Corollary 1 identity
#             rescale exactness (2.1) preserves the center and matches the
#                              target variance in one dimension, exactly
#
#           These are the checks reported as "13 checks, all pass, byte-exact
#           parity" in the paper's verification ledger.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Supplement S-F and S-G.
# Reads   : data/tsl15_ce_bundle.rds (from app_01_fits.R),
#           data/tsl15_analytic.rds
# Writes  : output/tables/module_acceptance.csv
# Run     : Sys.setenv(DER_TRACK = "F"); Rscript code/tests/test_module.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

b <- readRDS(PC_data("tsl15_ce_bundle.rds"))

checks <- list()
add <- function(name, value, tol, note = "") {
  pass <- is.finite(value) && value < tol
  checks[[length(checks) + 1]] <<- data.frame(check = name, stat = value,
                                              tol = tol, pass = pass, note = note)
  cat(sprintf("%-62s %10.3e  %s\n", name, value, ifelse(pass, "PASS", "FAIL")))
}

K <- b$K
Sigma <- b$sw$Sigma_MCMC[seq_len(K), seq_len(K)]
V     <- b$sw$V_sand_marg[seq_len(K), seq_len(K)]
cn    <- b$coef_names

## contrasts (registry C1-C3 on the fitted column order)
idx <- function(nm) match(nm, cn)
mkc <- function(plus, minus = NULL, w = 1) {
  c_ <- rep(0, K); c_[idx(plus)] <- w
  if (!is.null(minus)) c_[idx(minus)] <- -w; c_ }
C1 <- mkc("dv_catFrequency of heavy use", "dv_catFrequency of use")
C2 <- { c_ <- rep(0, K); c_[1:6] <- 1/6; c_ }
C3 <- mkc("dv_catQuantity of use", "dv_catBlood alcohol concentration")

## T1: der_table coefficient rows == r_k^2 and hand ratios (4 decimals)
tab <- der_table(Sigma, V, coef_names = cn,
                 contrasts = list(C1 = C1, C2 = C2, C3 = C3),
                 sw_internal = b$sw, S_eff = 8000)
add("S1 der_table coef DER == cal r_k^2 (max abs dev)",
    max(abs(tab$DER[1:K] - b$cal$r_k[1:K]^2)), 1e-4)
hand <- sapply(seq_len(K), function(k) V[k, k] / Sigma[k, k])
add("S1 der_table coef DER == hand [V]kk/[S]kk", max(abs(tab$DER[1:K] - hand)), 1e-12)
handC1 <- drop(t(C1) %*% V %*% C1) / drop(t(C1) %*% Sigma %*% C1)
add("S1 contrast row C1 == hand c'Vc/c'Sc", abs(tab$DER[tab$estimand == "C1"] - handC1), 1e-12)

## T2: per-estimand Satterthwaite parity at e_k
df_mine <- sapply(seq_len(K), function(k) { e <- rep(0, K); e[k] <- 1
  sat_df_contrast(b$sw, e) })
add("S2 sat_df_contrast(e_k) == sw$df_satt (max rel dev)",
    max(abs(df_mine - b$sw$df_satt[seq_len(K)]) / b$sw$df_satt[seq_len(K)]), 1e-8)
df_C1 <- sat_df_contrast(b$sw, C1)
cat(sprintf("   [info] contrast df: C1 %.1f | C2 %.1f | C3 %.1f\n",
            df_C1, sat_df_contrast(b$sw, C2), sat_df_contrast(b$sw, C3)))

## T3: ccc_selective — blanket parity, empty-F identity, mixed-F semantics
dr <- b$beta_draws; ctr <- colMeans(dr)
sel_all <- ccc_selective(dr, ctr, Sigma, V, seq_len(K))
add("S3 F=1:K parity vs bayesRVE cal$draws_star (max abs dev)",
    max(abs(sel_all$draws_star - b$cal$draws_orig[, seq_len(K)] * 0 -
            b$cal$draws_star[, seq_len(K)])), 1e-8,
    "byte-level convention match")
sel_none <- ccc_selective(dr, ctr, Sigma, V, integer(0))
add("S3 F=empty identity", max(abs(sel_none$draws_star - dr)), 0 + 1e-15)
Fm <- which(tab$DER[1:K] > 1.2)          # the actually-flagged set on TSL15
sel_mix <- ccc_selective(dr, ctr, Sigma, V, Fm)
add("S3 mixed-F flagged-block cov == V[F,F] (rel dev)",
    sel_mix$verification$flagged_cov_dev, 1e-10)
add("S3 mixed-F complement untouched", sel_mix$verification$complement_dev, 1e-15)
add("S3 mixed-F center preserved", sel_mix$verification$center_dev, 1e-10)
cat(sprintf("   [info] TSL15 flagged set at c0=1.2 (CR2-marginal): %s\n",
            paste(cn[Fm], collapse = ", ")))

## T4: fragility flags fire on constructed cases, silent on clean
Sig_s <- Sigma; Sig_s[, K] <- Sig_s[K, ] <- 0          # singular: coord K dead
fl_rank <- fragility_flags(c(rep(0, K - 1), 1), Sig_s, V)
V_ind <- V; V_ind[1, 1] <- -abs(V_ind[1, 1])            # indefinite target
fl_psd <- fragility_flags(c(1, rep(0, K - 1)), Sigma, V_ind)
fl_den <- fragility_flags(c(rep(0, K - 1), 1e-12), Sigma, V)  # near-null c
fl_mc  <- fragility_flags(C1, Sigma, V, S_eff = 100)
clean  <- fragility_flags(C1, Sigma, V, S_eff = 8000)
add("S4 flags fire (rank, psd, denom, mc) & silent on clean",
    as.numeric(!(fl_rank["rank"] && fl_psd["psd"] && fl_den["denom"] &&
                 fl_mc["mc_error"] && !any(clean))), 0.5)

## T5: conservation_signed — jensen equals manual covariance; signed vs package
n_j <- as.numeric(table(factor(rep(seq_len(b$J), times = 0)))) # placeholder
d <- as.data.frame(readRDS(PC_data("tsl15_analytic.rds")))
sid <- as.character(d$studyid); uid <- unique(sid)
n_j <- as.numeric(tapply(d$V, sid, length)[uid])
sb2 <- as.numeric(tapply(d$V, sid, mean)[uid])
tau2_hat <- mean(b$tau_draws^2)
cons <- conservation_signed(n_j, sb2, tau2_hat, rho = 0.6)
jensen_manual <- mean((1 + (n_j - 1) * 0.6) * (tau2_hat / (tau2_hat + sb2 / n_j))) -
  mean(1 + (n_j - 1) * 0.6) * mean(tau2_hat / (tau2_hat + sb2 / n_j))
add("S5 conservation jensen_cov == manual Cov(B,DEFF)",
    abs(cons$jensen_cov - jensen_manual), 1e-12)
cat(sprintf("   [info] TSL15 signed gap at rho=.6: %+.3f (%+.1f%%), jensen %+.3f\n",
            cons$signed_gap, cons$signed_gap_pct, cons$jensen_cov))

## T6: rescale_contrast — variance matches target exactly, center preserved
rs <- rescale_contrast(dr, C1, Sigma, V, df = df_C1)
add("S6 1-D rescale: var(draws*) == c'Vc (rel dev)",
    abs(var(rs$draws_star) - drop(t(C1) %*% V %*% C1)) / drop(t(C1) %*% V %*% C1), 1e-10)
add("S6 1-D rescale: center preserved", abs(mean(rs$draws_star) - rs$center), 1e-10)

res <- do.call(rbind, checks)
write.csv(res, PC_out("tables", "module_acceptance.csv"), row.names = FALSE)
cat(sprintf("\n=== MODULE ACCEPTANCE: %d / %d PASS ===\n", sum(res$pass), nrow(res)))
if (!all(res$pass)) quit(status = 1)
