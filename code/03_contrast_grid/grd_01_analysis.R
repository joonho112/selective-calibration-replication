# =============================================================================
# grd_01_analysis.R: registered-contrast operating characteristics from shards
# =============================================================================
#
# Purpose : Turn the 18 committed per-replication grid shards into the
#           registered-contrast evidence of Section 6.2 and Supplement S-D.2.
#           For every retained replication the shard carries the contrast
#           sufficient statistics (center, raw sd, raw quantile interval, DER
#           and df at both declared working correlations) and the per-
#           coefficient DERs, so every estimator in the paper reconstructs
#           arithmetically -- no Stan, no refitting.
#
#           Reconstructed here, for each contrast x cell x threshold:
#             raw               the uncalibrated posterior quantile interval
#             gated             the DER-gated selective interval (2.1) with the
#                               per-estimand Satterthwaite reference
#             blanket-projected the same scaling applied unconditionally
#           together with the fragility disclosure rate (DER > 50 or df < 2),
#           the tier-reversal prevalence against the component coefficients,
#           the estimated-gate vs cell-median-gate stability comparison, and
#           the dual-target flag agreement across rho_work in {0.8, 0.6}.
#
#           Replications are screened on Rhat < 1.05 exactly as in the paper,
#           and fragile replications are excluded for ALL estimators
#           symmetrically before any coverage is computed.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 6.2; Supplement S-C.2 and S-D.2.
# Reads   : data/grid_shards/cell_*.rds  (18 shards, committed)
# Writes  : output/tables/rc11_{contrast_oc, reversal, stability, fragility,
#           dual_target}.csv -- diff these against data/precomputed/
# Run     : Rscript code/03_contrast_grid/grd_01_analysis.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
shards <- list.files(PC_data("grid_shards"), pattern = "^cell_.*rds$",
                     full.names = TRUE)
stopifnot(length(shards) >= 18)

C0_GRID <- c(1.05, 1.1, 1.2, 1.5, 2.0)
FRAG_DER <- 50; FRAG_DF <- 2

crows <- list(); krows <- list()
for (s in shards) {
  sh <- readRDS(s)
  for (r in sh$results) if (isTRUE(r$ok) && is.finite(r$rhat_max) && r$rhat_max < 1.05) {
    crows[[length(crows) + 1]] <- cbind(r$contrasts, rhat_max = r$rhat_max)
    krows[[length(krows) + 1]] <- r$coefs
  }
}
cc <- bind_rows(crows); kk <- bind_rows(krows)
cat("converged reps in analysis:", length(unique(paste(cc$condition_id, cc$rep))), "\n")

## fragility disclosure (G-6 rule for A-1)
cc <- cc |> mutate(fragile = DER_rw8 > FRAG_DER | df_rw8 < FRAG_DF)
frag <- cc |> group_by(condition_id, contrast) |>
  summarise(n = n(), frag_rate = mean(fragile), .groups = "drop")
write.csv(frag, PC_out("tables", "rc11_fragility.csv"), row.names = FALSE)

ana <- cc |> filter(!fragile)

## estimator OCs across c0 grid (gated vs raw vs blanket; target rw8 primary)
oc <- bind_rows(lapply(C0_GRID, function(c0) {
  ana |> mutate(
    hw    = qt(.975, df_rw8) * sqrt(pmax(DER_rw8, 0)) * sd_raw,
    lo_g  = ifelse(DER_rw8 > c0, center - hw, q025),
    hi_g  = ifelse(DER_rw8 > c0, center + hw, q975),
    lo_b  = center - hw, hi_b = center + hw,
    cover_raw = true >= q025 & true <= q975,
    cover_gat = true >= lo_g & true <= hi_g,
    cover_bla = true >= lo_b & true <= hi_b,
    w_raw = q975 - q025, w_gat = hi_g - lo_g, w_bla = hi_b - lo_b,
    gate_share = DER_rw8 > c0) |>
    group_by(condition_id, contrast) |>
    summarise(n = n(), across(c(cover_raw, cover_gat, cover_bla, gate_share), mean),
              across(c(w_raw, w_gat, w_bla), median),
              mcse = sqrt(.95 * .05 / n()), .groups = "drop") |>
    mutate(c0 = c0)
}))
write.csv(oc, PC_out("tables", "rc11_contrast_oc.csv"), row.names = FALSE)

## reversal prevalence: contrast tier vs component-coefficient tiers (rw8, c0=1.2)
comp <- list(SC1 = c("beta4", "beta5"), SC2 = c("beta4", "beta5", "beta6"),
             SC3 = c("beta1", "beta2"), SCA1 = c("beta0", "beta4", "beta5", "beta6"),
             SCA2 = c("beta1", "beta2", "beta4", "beta5"))
kk_f <- kk |> mutate(flag_k = DER_rw8 > 1.2) |>
  select(condition_id, rep, coef, flag_k)
rev_tab <- bind_rows(lapply(names(comp), function(nm) {
  x <- ana |> filter(contrast == nm) |>
    mutate(flag_c = DER_rw8 > 1.2) |>
    select(condition_id, rep, flag_c)
  y <- kk_f |> filter(coef %in% comp[[nm]]) |>
    group_by(condition_id, rep) |>
    summarise(any_comp = any(flag_k), all_comp = all(flag_k), .groups = "drop")
  inner_join(x, y, by = c("condition_id", "rep")) |>
    group_by(condition_id) |>
    summarise(contrast = nm, n = n(),
              rev_c_not_comp = mean(flag_c & !any_comp),   # contrast flags, no component does
              rev_comp_not_c = mean(!flag_c & all_comp),   # all components flag, contrast doesn't
              .groups = "drop")
}))
write.csv(rev_tab, PC_out("tables", "rc11_reversal.csv"), row.names = FALSE)

## stability (R-5): estimated gate vs cell-median gate at c0 = 1.2
stab <- ana |> group_by(condition_id, contrast) |>
  mutate(der_med = median(DER_rw8)) |> ungroup() |>
  mutate(hw = qt(.975, df_rw8) * sqrt(pmax(DER_rw8, 0)) * sd_raw,
         gate_est = DER_rw8 > 1.2, gate_med = der_med > 1.2,
         cov_est = ifelse(gate_est, true >= center - hw & true <= center + hw,
                          true >= q025 & true <= q975),
         cov_med = ifelse(gate_med, true >= center - hw & true <= center + hw,
                          true >= q025 & true <= q975)) |>
  group_by(condition_id, contrast) |>
  summarise(n = n(), gate_disagree = mean(gate_est != gate_med),
            cov_est = mean(cov_est), cov_med = mean(cov_med), .groups = "drop")
write.csv(stab, PC_out("tables", "rc11_stability.csv"), row.names = FALSE)

## dual-target agreement
dual <- cc |> mutate(f8 = DER_rw8 > 1.2, f6 = DER_rw6 > 1.2) |>
  group_by(contrast) |> summarise(n = n(), flag_rw8 = mean(f8), flag_rw6 = mean(f6),
                                  agree = mean(f8 == f6), .groups = "drop")
write.csv(dual, PC_out("tables", "rc11_dual_target.csv"), row.names = FALSE)

## digest
cat("\n--- RC-11 contrast OCs at c0=1.2 (pooled over cells) ---\n")
print(as.data.frame(oc |> filter(c0 == 1.2) |> group_by(contrast) |>
  summarise(n_cells = n(), cov_raw = mean(cover_raw), cov_gated = mean(cover_gat),
            cov_blanket = mean(cover_bla), gate_share = mean(gate_share),
            w_gat_over_bla = median(w_gat / w_bla))), digits = 3, row.names = FALSE)
cat("\n--- reversal prevalence (pooled) ---\n")
print(as.data.frame(rev_tab |> group_by(contrast) |>
  summarise(rev_c_not_comp = mean(rev_c_not_comp),
            rev_comp_not_c = mean(rev_comp_not_c))), digits = 3, row.names = FALSE)
cat("\n--- fragility disclosure rates (pooled) ---\n")
print(as.data.frame(frag |> group_by(contrast) |> summarise(frag = mean(frag_rate))),
      digits = 3, row.names = FALSE)
cat("\nWritten: rc11_{contrast_oc,reversal,stability,fragility,dual_target}.csv in output/tables/\n")
