# =============================================================================
# cst_00_identity_check.R: verify DER = r_k^2 on the stored replication layer
# =============================================================================
#
# Purpose : The coefficient-level stream of Section 6.1 re-uses the stored
#           replications of the companion three-layer paper without any new
#           posterior sampling. That re-use rests on one identity: because the
#           calibration matches the target variance exactly, the stored
#           per-coefficient calibration ratio r_k equals sqrt(DER) against the
#           CR2 target, so DER = r_k^2 recovers the diagnostic an analyst would
#           have computed. This script verifies that identity row by row BEFORE
#           the stream is analysed, comparing r_k^2 against (se_cal/se_raw)^2.
#
#           The paper reports: 1,904,177 usable rows; median relative deviation
#           2.7e-16 (CE) and 0 (CHE); 99th percentile <= 4.9e-15; no row above
#           1e-2; and the 3.1% of joined rows excluded are exactly the
#           non-converged replications.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 6.1; Supplement S-D.1 and S-G.
# Reads   : the Paper B replication bulk (Parquet). NOT committed here: it is
#           archived on Zenodo, DOI 10.5281/zenodo.21259722. Point
#           DER_BULK_PARQUET at your local copy; see data/DATA_ACCESS.md.
# Writes  : output/tables/g8_parity_result.csv
# Run     : Sys.setenv(DER_TRACK = "S")
#           Rscript code/02_coefficient_stream/cst_00_identity_check.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(arrow); library(dplyr); library(tidyr) })

source(file.path(PC_ROOT, "code", "02_coefficient_stream", "_bulk_path.R"))


PARQUET <- DER_bulk_parquet()
OUT <- PC_out("tables", "g8_parity_result.csv")

ds <- open_dataset(PARQUET)

cols <- c("condition_id", "rep", "method", "coefficient", "se", "r_k", "converged")

pull_pair <- function(m_cal, m_raw, label) {
  cal <- ds |> filter(method == m_cal) |> select(all_of(cols)) |> collect() |>
    rename(se_cal = se, r_k_cal = r_k, conv_cal = converged)
  raw <- ds |> filter(method == m_raw) |>
    select(condition_id, rep, coefficient, se, converged) |> collect() |>
    rename(se_raw = se, conv_raw = converged)
  inner_join(cal, raw, by = c("condition_id", "rep", "coefficient")) |>
    mutate(pair = label)
}

d <- bind_rows(pull_pair("M1", "M3", "CE:M1/M3"),
               pull_pair("M2", "M6", "CHE:M2/M6"))

n_all <- nrow(d)
d <- d |> mutate(
  usable = !is.na(r_k_cal) & !is.na(se_cal) & !is.na(se_raw) &
           se_raw > .Machine$double.eps & conv_cal & conv_raw)

res <- d |> filter(usable) |> mutate(
  der_A = r_k_cal^2,
  der_B = (se_cal / se_raw)^2,
  rel_dev = abs(der_A - der_B) / pmax(der_A, .Machine$double.eps))

summ <- res |> group_by(pair) |> summarise(
  n            = n(),
  median_dev   = median(rel_dev),
  p99_dev      = quantile(rel_dev, 0.99),
  max_dev      = max(rel_dev),
  pct_gt_1e2   = mean(rel_dev > 1e-2) * 100,
  pct_gt_10pct = mean(rel_dev > 0.10) * 100,
  .groups = "drop")

overall <- res |> summarise(
  pair = "OVERALL", n = n(),
  median_dev = median(rel_dev), p99_dev = quantile(rel_dev, 0.99),
  max_dev = max(rel_dev),
  pct_gt_1e2 = mean(rel_dev > 1e-2) * 100,
  pct_gt_10pct = mean(rel_dev > 0.10) * 100)

out <- bind_rows(summ, overall)

na_audit <- d |> group_by(pair) |> summarise(
  n_joined = n(), n_usable = sum(usable),
  n_rk_na = sum(is.na(r_k_cal)), n_nonconv = sum(!(conv_cal & conv_raw)),
  .groups = "drop")

cat("=== G-8 parity: DER = r_k^2 vs (se_cal/se_raw)^2 ===\n")
cat("joined rows:", n_all, "| usable:", sum(d$usable), "\n\n")
print(as.data.frame(na_audit), row.names = FALSE)
cat("\n")
print(as.data.frame(out), row.names = FALSE)

verdict <- with(overall,
  if (median_dev < 1e-3 && p99_dev < 1e-2) "PASS"
  else if (pct_gt_10pct > 10) "GROSS-FAIL (diagnose schema)"
  else "ESCALATE (se-ratio route becomes primary)")
cat("\nVERDICT:", verdict, "\n")

dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
write.csv(bind_rows(out |> mutate(section = "parity"),
                    na_audit |> mutate(section = "audit") |>
                      rename(n = n_joined)),
          OUT, row.names = FALSE)
cat("Written:", OUT, "\n")
