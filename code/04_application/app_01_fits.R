# =============================================================================
# app_01_fits.R: fit the CE and CHE working models to the TSL15 synthesis
# =============================================================================
#
# Purpose : Fit the two working models of Section 7 to the frozen analytic
#           sample (1,198 effect sizes across 117 studies) under the paper's
#           declared conventions, and save everything the applied audit needs:
#           the posterior draws, the CR2-corrected marginal sandwich at the
#           declared rho_work = 0.6, the blanket calibration, and the two
#           rho-sensitivity sweeps (coefficient-level and study-level).
#
#           Declared conventions, all fixed here:
#             model     cell-means meta-regression on outcome category plus the
#                       five moderators (K = 11; the registry of Table 2)
#             priors    beta ~ N(0, 10^2); tau, omega ~ half-Cauchy(0, 0.5)
#             MCMC      4 chains x (2,000 warmup + 2,000 sampling), S = 8,000
#             seed      20260703
#             target    sandwich(rho = 0.6, small_sample = "CR2")
#           The paper reports Rhat_max = 1.009 (CE) and 1.001 (CHE).
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 7; Supplement S-E.
# Reads   : data/tsl15_analytic.rds (build it with app_00_build_data.R first)
# Writes  : data/tsl15_{ce,che}_bundle.rds  (draws + sandwich + calibration)
#           output/tables/tsl15_fit_summary.csv  (convergence and timing)
# Run     : Sys.setenv(DER_TRACK = "F"); Rscript code/04_application/app_01_fits.R
#           About 10-20 minutes once Stan has compiled the models.
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(bayesRVE) })

OUTD <- PC_data()

d <- as.data.frame(readRDS(PC_data("tsl15_analytic.rds")))
stopifnot(nrow(d) == 1198, length(unique(d$studyid)) == 117)
d$dv_cat <- factor(d$dv_cat)

form <- es | se(V) ~ 0 + dv_cat + postwks_c + postwks_long + percoll_c +
  permale_c + attrition_c

run_one <- function(model) {
  t0 <- proc.time()["elapsed"]
  prior <- if (model == "ce") {
    bm_prior(beta = normal(0, 10), tau = half_cauchy(0, 0.5))
  } else {
    bm_prior(beta = normal(0, 10), tau = half_cauchy(0, 0.5),
             omega = half_cauchy(0, 0.5))
  }
  fit <- bm_fit(form, data = d, study = ~ studyid, model = model,
                prior = prior, seed = 20260703,
                chains = 4, iter_warmup = 2000, iter_sampling = 2000,
                parallel_chains = 4, refresh = 0)
  sw   <- sandwich(fit, rho = 0.6, small_sample = "CR2")
  cal  <- ccc(fit, sandwich_obj = sw)
  sens <- tryCatch(bm_sensitivity_rho(fit, sandwich_obj = sw,
                                      rho_grid = c(0, 0.3, 0.6, 0.8)),
                   error = function(e) paste("sens-error:", conditionMessage(e)))
  sens_study <- tryCatch(bm_sensitivity_rho_study(fit, sandwich_obj = sw, rho = 0.6),
                         error = function(e) paste("sens-study-error:", conditionMessage(e)))
  K <- fit$K
  beta_draws <- tryCatch({
    dr <- fit$fit$draws("beta", format = "matrix"); matrix(as.numeric(dr), nrow = nrow(dr))
  }, error = function(e) NULL)
  theta_draws <- if (model == "ce") tryCatch({
    dr <- fit$fit$draws("theta", format = "matrix"); matrix(as.numeric(dr), nrow = nrow(dr))
  }, error = function(e) NULL) else NULL
  tau_draws <- tryCatch(as.numeric(fit$fit$draws("tau", format = "matrix")),
                        error = function(e) NULL)
  omega_draws <- if (model == "che") tryCatch(
    as.numeric(fit$fit$draws("omega", format = "matrix")), error = function(e) NULL) else NULL
  diag <- tryCatch({
    s <- fit$fit$summary(c("beta", "tau"))
    list(rhat_max = max(s$rhat, na.rm = TRUE),
         ess_bulk_min = min(s$ess_bulk, na.rm = TRUE))
  }, error = function(e) list(rhat_max = NA, ess_bulk_min = NA))
  bundle <- list(
    model = model, K = K, J = fit$J,
    coef_names = names(coef(fit))[seq_len(K)],
    beta_hat = coef(fit)[seq_len(K)],
    Sigma_post = if (!is.null(beta_draws)) cov(beta_draws) else NULL,
    beta_draws = beta_draws, theta_draws = theta_draws,
    tau_draws = tau_draws, omega_draws = omega_draws,
    sw = sw, cal = cal, sens = sens, sens_study = sens_study,
    rhat_max = diag$rhat_max, ess_bulk_min = diag$ess_bulk_min,
    elapsed_sec = as.numeric(proc.time()["elapsed"] - t0),
    seed = 20260703, rho_work = 0.6, spec = "PaperB-s5-priors; registry K=11")
  saveRDS(bundle, file.path(OUTD, paste0("tsl15_", model, "_bundle.rds")))
  cat(sprintf("[%s] done in %.1f min | rhat_max %.4f | ess_bulk_min %.0f\n",
              model, bundle$elapsed_sec / 60, bundle$rhat_max, bundle$ess_bulk_min))
  bundle
}

cat("=== TSL15 P2 fits start ===\n")
b_ce  <- run_one("ce")
b_che <- run_one("che")

summ <- data.frame(
  model = c("ce", "che"),
  rhat_max = c(b_ce$rhat_max, b_che$rhat_max),
  ess_bulk_min = c(b_ce$ess_bulk_min, b_che$ess_bulk_min),
  elapsed_min = round(c(b_ce$elapsed_sec, b_che$elapsed_sec) / 60, 2),
  K = c(b_ce$K, b_che$K), J = c(b_ce$J, b_che$J))
write.csv(summ, PC_out("tables", "tsl15_fit_summary.csv"), row.names = FALSE)
cat("=== TSL15 P2 fits complete ===\n")
