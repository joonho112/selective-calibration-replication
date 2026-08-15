# =============================================================================
# app_02_exhibits.R: assemble the TSL15 audit exhibits from the fitted bundles
# =============================================================================
#
# Purpose : Turn the fitted CE and CHE bundles into the applied evidence of
#           Section 7. Four exhibits:
#
#             rc6   the per-estimand DER table across variants -- the empirical
#                   DER against the declared CR2 target, the external
#                   clubSandwich CR2 benchmark computed on an independent REML
#                   refit, the theorem-layer marginal DER, the between weight
#                   omega_B, the per-estimand Satterthwaite df, and the flag.
#                   This is Table 7.
#             rc8   the rho-sensitivity sweep behind Figure 3.
#             rc9   the signed conservation display of Corollary 1, with the
#                   Cov(B_j, DEFF_j) decomposition (Supplement S-E).
#             rc10  the selective-vs-blanket interval comparison, and the
#                   per-study forest widening factors sqrt(B_j DEFF_j) behind
#                   Figure 4.
#
#           The external benchmark deliberately goes through a second, fully
#           independent codebase (metafor + clubSandwich on a REML refit with
#           imputed rho = 0.6 covariances): agreement between the two columns is
#           the cross-implementation check Section 7 reports.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 7; Supplement S-E.
# Reads   : data/tsl15_{ce,che}_bundle.rds (from app_01_fits.R),
#           data/tsl15_analytic.rds, data/precomputed/p1_tsl15_theorem_ders.csv
# Writes  : output/tables/rc{6,8,9,10}_*.csv -- diff against data/precomputed/
# Run     : Sys.setenv(DER_TRACK = "F"); Rscript code/04_application/app_02_exhibits.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(metafor); library(clubSandwich) })


ce  <- readRDS(PC_data("tsl15_ce_bundle.rds"))
che <- readRDS(PC_data("tsl15_che_bundle.rds"))
thm <- read.csv(PC_frozen("p1_tsl15_theorem_ders.csv"))
d <- as.data.frame(readRDS(PC_data("tsl15_analytic.rds")))
d$dv_cat <- factor(d$dv_cat)

K <- ce$K; cn <- ce$coef_names
idx <- function(nm) match(nm, cn)
mkc <- function(plus, minus = NULL) { c_ <- rep(0, K); c_[idx(plus)] <- 1
  if (!is.null(minus)) c_[idx(minus)] <- -1; c_ }
C1 <- mkc("dv_catFrequency of heavy use", "dv_catFrequency of use")
C2 <- { c_ <- rep(0, K); c_[1:6] <- 1/6; c_ }
C3 <- mkc("dv_catQuantity of use", "dv_catBlood alcohol concentration")
CONTR <- list(`C1:heavy-minus-freq` = C1, `C2:grand-outcome-mean` = C2,
              `C3:quantity-minus-BAC` = C3)

## ---------- external frequentist benchmark (clubSandwich CR2 on metafor) ---
Vmat <- impute_covariance_matrix(d$V, cluster = d$studyid, r = 0.6, smooth_vi = TRUE)
frq <- rma.mv(es ~ 0 + dv_cat + postwks_c + postwks_long + percoll_c +
                permale_c + attrition_c,
              V = Vmat, random = ~ 1 | studyid, data = d, method = "REML",
              sparse = TRUE)
V_ext <- as.matrix(vcovCR(frq, cluster = d$studyid, type = "CR2"))

## ---------- RC-6: per-estimand DER x variant table ---------------------------
variant_tab <- function(bundle, label) {
  Sig <- bundle$sw$Sigma_MCMC[seq_len(K), seq_len(K)]
  V   <- bundle$sw$V_sand_marg[seq_len(K), seq_len(K)]
  tab <- der_table(Sig, V, coef_names = cn, contrasts = CONTR,
                   target_label = paste0(label, ":CR2-marg(rho=.6)"),
                   sw_internal = bundle$sw, S_eff = 8000)
  ests <- c(setNames(lapply(seq_len(K), function(k) { e <- rep(0,K); e[k] <- 1; e }), cn), CONTR)
  tab$DER_ext_CR2 <- vapply(ests, function(c_)
    drop(t(c_) %*% V_ext %*% c_) / drop(t(c_) %*% Sig %*% c_), numeric(1))
  tab$model <- label
  tab
}
rc6 <- rbind(variant_tab(ce, "CE"), variant_tab(che, "CHE"))
## graft theorem-level values (rho=.6) onto CE rows by estimand name
thm6 <- thm[thm$rho == 0.6, ]
thm_key <- gsub("^E\\d+:", "", thm6$estimand)
map_est <- function(e) {
  e2 <- sub("^dv_cat", "", e)
  m <- match(e2, thm_key); if (is.na(m)) m <- match(sub(":.*", "", e), sub(":.*", "", thm6$estimand)); m }
mi <- vapply(rc6$estimand, map_est, numeric(1))
rc6$DER_thm_cond <- thm6$DER_cond[mi]; rc6$DER_thm_marg <- thm6$DER_marg[mi]
rc6$omega_B <- thm6$omega_B[mi]
write.csv(rc6, PC_out("tables", "rc6_der_variants.csv"), row.names = FALSE)

## ---------- RC-8: rho sensitivity -------------------------------------------
if (is.data.frame(ce$sens)) {
  write.csv(as.data.frame(ce$sens), PC_out("tables", "rc8_rho_sensitivity.csv"),
            row.names = FALSE)
}

## ---------- RC-9: signed conservation + Jensen -------------------------------
sid <- as.character(d$studyid); uid <- unique(sid)
n_j <- as.numeric(tapply(d$V, sid, length)[uid])
sb2 <- as.numeric(tapply(d$V, sid, mean)[uid])
tau2_ce <- mean(ce$tau_draws^2)
rc9 <- do.call(rbind, lapply(c(0, 0.3, 0.6, 0.8), function(r)
  conservation_signed(n_j, sb2, tau2_ce, rho = r)))
write.csv(rc9, PC_out("tables", "rc9_conservation_signed.csv"), row.names = FALSE)

## ---------- RC-10: selective-vs-blanket impact + forest widening -------------
Sig <- ce$sw$Sigma_MCMC[seq_len(K), seq_len(K)]
V   <- ce$sw$V_sand_marg[seq_len(K), seq_len(K)]
tab_ce <- rc6[rc6$model == "CE" & !rc6$is_contrast, ]
Fm <- which(tab_ce$DER > 1.2)
ctr <- colMeans(ce$beta_draws)
sel <- ccc_selective(ce$beta_draws, ctr, Sig, V, Fm)
dfv <- ce$sw$df_satt[seq_len(K)]
ci_of <- function(draws_mat, use_t) t(vapply(seq_len(K), function(k) {
  z <- draws_mat[, k]
  if (use_t && is.finite(dfv[k]))
    mean(z) + qt(c(.025, .975), dfv[k]) * sd(z)
  else quantile(z, c(.025, .975))
}, numeric(2)))
ci_raw <- ci_of(ce$beta_draws, FALSE)
ci_sel <- ci_of(sel$draws_star, TRUE)   # flagged coords calibrated + t
## honest hybrid: unflagged coords keep raw quantile CI
ci_sel[-Fm, ] <- ci_raw[-Fm, ]
ci_bla <- ci_of(ce$cal$draws_star[, seq_len(K)], TRUE)
rc10 <- data.frame(coef = cn, flagged = seq_len(K) %in% Fm,
                   DER = tab_ce$DER, df = dfv,
                   raw_lo = ci_raw[,1], raw_hi = ci_raw[,2],
                   sel_lo = ci_sel[,1], sel_hi = ci_sel[,2],
                   bla_lo = ci_bla[,1], bla_hi = ci_bla[,2])
rc10$w_raw <- rc10$raw_hi - rc10$raw_lo
rc10$w_sel <- rc10$sel_hi - rc10$sel_lo
rc10$w_bla <- rc10$bla_hi - rc10$bla_lo
write.csv(rc10, PC_out("tables", "rc10_selective_impact.csv"), row.names = FALSE)

## forest widening (theta, conditional target, rho=.6)
if (is.data.frame(ce$sens_study)) {
  ss <- as.data.frame(ce$sens_study)
  ss$widen_factor <- sqrt(pmax(ss$DER_theta_cond, 0))
  write.csv(ss, PC_out("tables", "rc10_forest_theta.csv"), row.names = FALSE)
  cat("forest widening sqrt(B_j DEFF_j): median",
      round(median(ss$widen_factor), 2), "range",
      paste(round(range(ss$widen_factor), 2), collapse = "-"), "\n")
}

## ---------- digest ------------------------------------------------------------
cat("\n--- RC-6 (CE): estimand | DER_emp | ext_CR2 | thm_marg | omega_B | tier | df ---\n")
print(rc6[rc6$model == "CE",
          c("estimand", "DER", "DER_ext_CR2", "DER_thm_marg", "omega_B", "tier", "df_satt")],
      digits = 3, row.names = FALSE)
cat("\nflagged set (CE, c0=1.2):", paste(cn[Fm], collapse = ", "), "\n")
cat("\n--- RC-10 width ratios (selective/blanket):",
    round(median(rc10$w_sel / rc10$w_bla), 3), "median ---\n")
cat("\nWritten: rc6/rc8/rc9/rc10 CSVs in output/tables/\n")
