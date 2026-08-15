# =============================================================================
# cst_01_retro_analysis.R: the coefficient-level stream, with no new sampling
# =============================================================================
#
# Purpose : Synthesise the DER-gated selective estimator retroactively from the
#           stored replication layer of the companion three-layer paper. Because
#           the calibrated and uncalibrated methods share each Stan fit, the
#           gated estimator reconstructs replication by replication: take the
#           calibrated interval where the stored DER exceeds the gate, and the
#           raw posterior interval otherwise. No model is refitted.
#
#           Filters, in this order (the paper's numbers-lock recipe):
#             1. correct specification (CE method under CE generation; CHE/CHE)
#             2. the operating envelope J >= max(8, 2K + 2)
#             3. joint convergence of all three comparators
#           leaving the 955,762 coefficient-level replications the paper
#           analyses, spanning J in 10..80, K in {1,4,7}, rho in {0,.3,.6,.8}
#           and two heterogeneity structures.
#
#           Run cst_00_identity_check.R first: it verifies the DER = r_k^2
#           identity this reconstruction depends on.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 6.1; Supplement S-D.1.
# Reads   : the Paper B replication bulk (Parquet) and the 324-condition grid,
#           archived on Zenodo at DOI 10.5281/zenodo.21259722; point
#           DER_BULK_PARQUET / DER_CONDITION_GRID at your local copies.
#           See data/DATA_ACCESS.md.
# Writes  : output/tables/stream1_{der_dist, dual_target, oc_table,
#           threshold_sweep}.csv -- diff these against data/precomputed/
# Run     : Sys.setenv(DER_TRACK = "S")
#           Rscript code/02_coefficient_stream/cst_01_retro_analysis.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(arrow); library(dplyr); library(tidyr) })

source(file.path(PC_ROOT, "code", "02_coefficient_stream", "_bulk_path.R"))

PQ   <- DER_bulk_parquet()
GRID <- DER_grid_csv()
OUTD <- PC_out("tables")

grid <- read.csv(GRID) |>
  select(condition_id, DGP, J, K, tau, omega, rho_true, rho_work, block,
         prior, RE_dist, n_j_type)

ds <- open_dataset(PQ)
cols <- c("condition_id", "rep", "method", "coefficient", "se", "r_k",
          "ci_lower", "ci_upper", "true_value", "converged")
pull_m <- function(m) ds |> filter(method == m) |> select(all_of(cols)) |> collect()

cat("loading methods...\n")
m_cal <- bind_rows(pull_m("M1") |> mutate(arm = "ce"),
                   pull_m("M2") |> mutate(arm = "che")) |>
  rename(se_cal = se, lo_cal = ci_lower, hi_cal = ci_upper, conv_cal = converged)
m_raw <- bind_rows(pull_m("M3") |> mutate(arm = "ce"),
                   pull_m("M6") |> mutate(arm = "che")) |>
  select(condition_id, rep, coefficient, arm, se_raw = se,
         lo_raw = ci_lower, hi_raw = ci_upper, conv_raw = converged)
m_cr2 <- bind_rows(pull_m("M4") |> mutate(arm = "ce"),
                   pull_m("M5") |> mutate(arm = "che")) |>
  select(condition_id, rep, coefficient, arm, se_f = se,
         lo_f = ci_lower, hi_f = ci_upper, conv_f = converged)

d <- m_cal |>
  inner_join(m_raw, by = c("condition_id", "rep", "coefficient", "arm")) |>
  inner_join(m_cr2, by = c("condition_id", "rep", "coefficient", "arm")) |>
  inner_join(grid, by = "condition_id")

## correct specification + envelope + convergence (numbers-lock recipe)
d <- d |>
  mutate(spec_correct = (arm == "ce" & DGP == "CE") | (arm == "che" & DGP == "CHE"),
         J_min = pmax(8, 2 * K + 2),
         in_env = J >= J_min,
         der = r_k^2,
         coef_type = case_when(
           coefficient == "beta0" ~ "beta0 (intercept)",
           coefficient %in% c("beta1", "beta2", "beta3") ~ "study-level (b1-b3)",
           coefficient %in% c("beta4", "beta5", "beta6") ~ "within-study dummies (b4-b6)",
           TRUE ~ coefficient),
         cover_raw = true_value >= lo_raw & true_value <= hi_raw,
         cover_cal = true_value >= lo_cal & true_value <= hi_cal,
         cover_f   = true_value >= lo_f   & true_value <= hi_f,
         w_raw = hi_raw - lo_raw, w_cal = hi_cal - lo_cal, w_f = hi_f - lo_f,
         rej0_raw = lo_raw > 0 | hi_raw < 0,
         rej0_cal = lo_cal > 0 | hi_cal < 0,
         rej0_f   = lo_f > 0 | hi_f < 0) |>
  filter(conv_cal, conv_raw, conv_f, !is.na(der))   # jointly converged (3-way)

core <- d |> filter(spec_correct, in_env)
cat("analysis rows (correct-spec, in-envelope, converged):", nrow(core), "\n")

## ---------- RC-2: DER distributions + flag rates ---------------------------
der_dist <- core |>
  group_by(coef_type, rho_true, omega) |>
  summarise(n = n(),
            der_q10 = quantile(der, .1), der_q50 = quantile(der, .5),
            der_q90 = quantile(der, .9),
            flag_rate_1.2 = mean(der > 1.2),
            flag_mcse = sqrt(flag_rate_1.2 * (1 - flag_rate_1.2) / n()),
            .groups = "drop")
write.csv(der_dist, file.path(OUTD, "stream1_der_dist.csv"), row.names = FALSE)

## dual-target display: same conditions, two declared rho_work
dual <- core |>
  filter(block %in% c("core", "S_rho")) |>
  group_by(coef_type, rho_work) |>
  summarise(n = n(), der_q50 = quantile(der, .5),
            flag_rate_1.2 = mean(der > 1.2), .groups = "drop")
write.csv(dual, file.path(OUTD, "stream1_dual_target.csv"), row.names = FALSE)

## ---------- estimator synthesis + OC aggregation ---------------------------
oc_for <- function(dat, c0) {
  dat |>
    mutate(cover_sel = ifelse(der > c0, cover_cal, cover_raw),
           w_sel     = ifelse(der > c0, w_cal, w_raw),
           rej0_sel  = ifelse(der > c0, rej0_cal, rej0_raw),
           sel_share = der > c0) |>
    group_by(condition_id, coefficient, coef_type) |>
    summarise(n_rep = n(),
              across(c(cover_raw, cover_sel, cover_cal, cover_f,
                       rej0_raw, rej0_sel, rej0_cal, rej0_f, sel_share), mean),
              across(c(w_raw, w_sel, w_cal, w_f), median),
              .groups = "drop") |>
    group_by(coefficient, coef_type) |>
    summarise(n_cond = n(), n_rep_tot = sum(n_rep),
              across(c(cover_raw, cover_sel, cover_cal, cover_f),
                     list(mean = mean, bse = ~ sd(.x) / sqrt(n()))),
              across(c(rej0_raw, rej0_sel, rej0_cal, rej0_f), mean),
              across(c(w_raw, w_sel, w_cal, w_f), median),
              sel_share = mean(sel_share),
              mcse_bin = sqrt(0.95 * 0.05 / sum(n_rep)),
              .groups = "drop")
}

oc <- oc_for(core, 1.2) |> mutate(c0 = 1.2)
write.csv(oc, file.path(OUTD, "stream1_oc_table.csv"), row.names = FALSE)

## ---------- RC-4: threshold sweep -------------------------------------------
sweep <- bind_rows(lapply(c(1.05, 1.1, 1.2, 1.5, 2.0), function(c0)
  oc_for(core, c0) |> mutate(c0 = c0)))
write.csv(sweep, file.path(OUTD, "stream1_threshold_sweep.csv"), row.names = FALSE)

## ---------- console digest ---------------------------------------------------
cat("\n--- RC-3 headline (correct spec, in-envelope): coverage by coefficient ---\n")
print(as.data.frame(oc |> select(coefficient, n_cond, n_rep_tot,
        cov_raw = cover_raw_mean, cov_sel = cover_sel_mean,
        cov_blanket = cover_cal_mean, cov_CR2 = cover_f_mean, sel_share)),
      digits = 3, row.names = FALSE)
cat("\n--- RC-3 widths (median) & power/type-I ---\n")
print(as.data.frame(oc |> select(coefficient, w_raw, w_sel, w_cal, w_f,
        rej_raw = rej0_raw, rej_sel = rej0_sel, rej_blanket = rej0_cal,
        rej_CR2 = rej0_f)), digits = 3, row.names = FALSE)
cat("\n--- RC-2 digest: median DER + flag rate at rho_true=0.8, omega=0.1 ---\n")
print(as.data.frame(der_dist |> filter(rho_true == 0.8, omega == 0.1)),
      digits = 3, row.names = FALSE)
cat("\n--- RC-2 false-positive story: rho_true=0 & omega=0 (correct model) ---\n")
print(as.data.frame(der_dist |> filter(rho_true == 0, omega == 0)),
      digits = 3, row.names = FALSE)
cat("\nWritten: stream1_{der_dist,dual_target,oc_table,threshold_sweep}.csv in output/tables/\n")
