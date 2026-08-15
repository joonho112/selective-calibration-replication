# =============================================================================
# build_tables.R: rebuild every reported table from the frozen artifacts
# =============================================================================
#
# Purpose : Regenerate the paper's numeric tables from data/precomputed/ and
#           assert each published value against the rebuilt one. Nothing is
#           written until every assertion passes, so a silent drift between the
#           committed artifacts and the manuscript is impossible.
#
#           Rebuilt here (main text):
#             Table 5  coefficient-level operating characteristics (Section 6.1)
#             Table 6  registered-contrast operating characteristics (6.2)
#             Table 7  TSL15 audit, CE fit (Section 7)
#           and (supplement):
#             Table S-D.1  threshold sweep
#             Table S-D.2  grid diagnostics by contrast
#             conditional-coverage diagnostics (S-D.1)
#             signed conservation display (S-E)
#             target-layer decomposition L0-L3 (S-E)
#
#           Table 1 (notation), Table 2 (the estimand registry), Table 3 (the
#           four constructed counterexamples) and Table 4 (the action tiers)
#           carry no estimated quantities. Table 3's arithmetic is checked in
#           code/tests/test_module.R rather than here.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
# Reads   : data/precomputed/{stream1_oc_table, stream1_threshold_sweep,
#           rc11_contrast_oc, rc11_fragility, rc11_stability, rc11_reversal,
#           rc11_dual_target, rc6_der_variants, rc9_conservation_signed,
#           rc12_layer_decomposition, rc13_conditional_coverage}.csv
# Writes  : output/tables/*.csv  (one file per table)
#           output/tables/_assertions.txt  (the pass/fail ledger)
# Run     : source("code/00_setup.R"); source("code/05_exhibits/build_tables.R")
#           or: Rscript code/05_exhibits/build_tables.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_frozen")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(dplyr) })


###############################################################################
## Section 1 : assertion harness
###############################################################################

## Every published value is asserted against the value rebuilt from the frozen
## artifacts. `assert()` records the comparison; nothing is written if any fail.
.assertions <- character(0)
.failed     <- 0L

assert <- function(label, got, want, tol = 5e-4) {
  ok <- length(got) == length(want) &&
    all(is.finite(got)) && all(abs(got - want) <= tol)
  .assertions <<- c(.assertions, sprintf("[%s] %s (got %s | paper %s)",
                                         if (ok) "PASS" else "FAIL", label,
                                         paste(sprintf("%.4g", got), collapse = ", "),
                                         paste(sprintf("%.4g", want), collapse = ", ")))
  if (!ok) .failed <<- .failed + 1L
  invisible(ok)
}

r3 <- function(x) round(x, 3)
r2 <- function(x) round(x, 2)


###############################################################################
## Section 2 : Table 5 -- coefficient-level operating characteristics
###############################################################################

oc <- read.csv(PC_frozen("stream1_oc_table.csv"))

## The paper reports beta4-beta6 as a range; keep the per-coefficient rows and
## add the collapsed display row exactly as typeset.
lab <- c(beta0 = "beta0 (average effect)", beta1 = "beta1 (small slope)",
         beta2 = "beta2 (larger slope)",  beta3 = "beta3 (null slope)",
         beta4 = "beta4 (within dummy)",  beta5 = "beta5 (within dummy)",
         beta6 = "beta6 (within dummy)")

T5 <- oc |>
  transmute(coefficient, label = lab[coefficient],
            n_cond, n_rep_tot,
            cover_raw = r3(cover_raw_mean), cover_selective = r3(cover_sel_mean),
            cover_blanket = r3(cover_cal_mean), cover_CR2 = r3(cover_f_mean),
            gate_share = r2(sel_share),
            width_ratio_sel_over_blanket = r2(w_sel / w_cal),
            typeI_or_power_raw = r3(rej0_raw), typeI_or_power_sel = r3(rej0_sel),
            typeI_or_power_blanket = r3(rej0_cal), typeI_or_power_CR2 = r3(rej0_f))

## --- assertions: every cell the paper prints in Table 5 --------------------
g <- function(k, col) T5[[col]][T5$coefficient == k]
assert("T5 total replications", sum(oc$n_rep_tot), 955762, tol = 0)
assert("T5 beta0 row", c(g("beta0","cover_raw"), g("beta0","cover_selective"),
                         g("beta0","cover_blanket"), g("beta0","cover_CR2"),
                         g("beta0","gate_share"), g("beta0","width_ratio_sel_over_blanket")),
       c(.953, .954, .952, .948, .03, 1.00))
assert("T5 beta1 row", c(g("beta1","cover_raw"), g("beta1","cover_selective"),
                         g("beta1","cover_blanket"), g("beta1","cover_CR2"),
                         g("beta1","gate_share"), g("beta1","width_ratio_sel_over_blanket")),
       c(.962, .975, .978, .904, .36, 0.79))
assert("T5 beta2 row", c(g("beta2","cover_raw"), g("beta2","cover_selective"),
                         g("beta2","cover_blanket"), g("beta2","cover_CR2"),
                         g("beta2","gate_share"), g("beta2","width_ratio_sel_over_blanket")),
       c(.961, .970, .971, .961, .27, 0.93))
assert("T5 beta3 row", c(g("beta3","cover_raw"), g("beta3","cover_selective"),
                         g("beta3","cover_blanket"), g("beta3","cover_CR2"),
                         g("beta3","gate_share"), g("beta3","width_ratio_sel_over_blanket")),
       c(.965, .971, .966, .956, .18, 0.99))

wd <- T5[T5$coefficient %in% c("beta4", "beta5", "beta6"), ]
assert("T5 within-dummy raw range",      range(wd$cover_raw),       c(.956, .965))
assert("T5 within-dummy selective range", range(wd$cover_selective), c(.964, .972))
assert("T5 within-dummy blanket range",   range(wd$cover_blanket),   c(.952, .961))
assert("T5 within-dummy CR2 range",       range(wd$cover_CR2),       c(.952, .961))

## Section 6.1 prose: power on the small slope and Type-I on the null slope.
assert("S6.1 beta1 power (sel/blanket/CR2)",
       c(g("beta1","typeI_or_power_sel"), g("beta1","typeI_or_power_blanket"),
         g("beta1","typeI_or_power_CR2")), c(.030, .027, .101))
assert("S6.1 beta3 type-I CR2", g("beta3","typeI_or_power_CR2"), .044)
bayes_t1 <- c(g("beta3","typeI_or_power_raw"), g("beta3","typeI_or_power_sel"),
              g("beta3","typeI_or_power_blanket"))
assert("S6.1 beta3 type-I Bayesian range", range(bayes_t1), c(.029, .035))


###############################################################################
## Section 3 : Table 6 -- registered-contrast operating characteristics
###############################################################################

coc  <- read.csv(PC_frozen("rc11_contrast_oc.csv"))
frag <- read.csv(PC_frozen("rc11_fragility.csv"))

## Aggregation convention (Table 6 caption): coverage and gate share are
## UNWEIGHTED means of the 18 cell-level summaries; the width column is the
## MEDIAN of the 18 cell-level width ratios; "fragile" is the mean cell-level
## disclosure rate.
T6 <- coc |>
  filter(c0 == 1.2) |>
  group_by(contrast) |>
  summarise(n_cells = n(),
            raw     = r3(mean(cover_raw)),
            gated   = r3(mean(cover_gat)),
            blanket_projected = r3(mean(cover_bla)),
            share   = r2(mean(gate_share)),
            width_gated_over_blanket = r2(median(w_gat / w_bla)),
            .groups = "drop") |>
  left_join(frag |> group_by(contrast) |>
              summarise(fragile_pct = round(100 * mean(frag_rate), 1),
                        .groups = "drop"),
            by = "contrast")

want6 <- data.frame(
  contrast = c("SC1", "SC2", "SC3", "SCA1", "SCA2"),
  raw      = c(.962, .969, .962, .965, .964),
  gated    = c(.972, .975, .973, .970, .973),
  blanket  = c(.958, .954, .973, .955, .973),
  share    = c(.18, .17, .27, .14, .26),
  width    = c(0.97, 1.00, 0.92, 1.00, 0.92),
  fragile  = c(4.3, 1.5, 16.7, 0.0, 16.7))
stopifnot(identical(T6$contrast, want6$contrast))

assert("T6 n_cells = 18 each", unique(T6$n_cells), 18, tol = 0)
assert("T6 raw column",     T6$raw,     want6$raw)
assert("T6 gated column",   T6$gated,   want6$gated)
assert("T6 blanket column", T6$blanket_projected, want6$blanket)
assert("T6 share column",   T6$share,   want6$share)
assert("T6 width column",   T6$width_gated_over_blanket, want6$width, tol = 5e-3)
assert("T6 fragile column", T6$fragile_pct, want6$fragile, tol = 5e-2)

## Section 6.2 prose: the headline ranges.
assert("S6.2 gated coverage range",   range(T6$gated),   c(.970, .975))
assert("S6.2 blanket-narrowed range",
       range(T6$blanket_projected[T6$contrast %in% c("SC1","SC2","SCA1")]),
       c(.954, .958))


###############################################################################
## Section 4 : Table 7 -- the TSL15 audit (CE fit)
###############################################################################

rc6 <- read.csv(PC_frozen("rc6_der_variants.csv"))

## Row order as typeset: the six outcome cells, the five moderators, then the
## three registered contrasts.
ord <- c("dv_catFrequency of use", "dv_catFrequency of heavy use",
         "dv_catQuantity of use", "dv_catPeak consumption",
         "dv_catBlood alcohol concentration", "dv_catCombined measures",
         "postwks_c", "postwks_long", "percoll_c", "permale_c", "attrition_c",
         "C1:heavy-minus-freq", "C2:grand-outcome-mean", "C3:quantity-minus-BAC")
pretty <- c("Frequency of use", "Frequency of heavy use", "Quantity of use",
            "Peak consumption", "Blood alcohol concentration", "Combined measures",
            "Follow-up week (within-varying)", "Long follow-up (within-varying)",
            "% college", "% male", "Attrition",
            "C1: heavy - frequency", "C2: grand outcome mean", "C3: quantity - BAC")

ce <- rc6[rc6$model == "CE", ]
ce <- ce[match(ord, ce$estimand), ]
stopifnot(!any(is.na(ce$estimand)))

## The df column is typeset at the precision the paper prints: whole numbers on
## the six between-identified outcome cells and on C2, one decimal elsewhere.
## This is an editorial display choice, not a numeric rule, so it is encoded
## per row rather than derived from a threshold.
df_as_integer <- c(rep(TRUE, 6), rep(FALSE, 5), FALSE, TRUE, FALSE)

T7 <- data.frame(estimand = pretty,
                 DER_emp  = r2(ce$DER),
                 ext_CR2  = r2(ce$DER_ext_CR2),
                 thm_marg = r2(ce$DER_thm_marg),
                 omega_B  = round(ce$omega_B, 2),
                 df       = ifelse(df_as_integer, round(ce$df_satt),
                                   round(ce$df_satt, 1)),
                 df_exact = round(ce$df_satt, 4),
                 flag     = ce$DER > 1.2)

assert("T7 DER_emp column", T7$DER_emp,
       c(1.09, 1.25, 1.02, 1.24, 0.96, 1.11, 2.79, 2.70, 2.73, 3.71, 3.84,
         1.39, 1.12, 0.92), tol = 5e-3)
assert("T7 ext_CR2 column", T7$ext_CR2,
       c(1.03, 1.27, 0.99, 1.29, 1.01, 1.13, 2.98, 2.72, 0.99, 6.40, 4.71,
         1.37, 1.13, 0.92), tol = 5e-3)
assert("T7 thm_marg column", T7$thm_marg,
       c(1.20, 1.25, 1.34, 1.11, 1.08, 0.98, 0.47, 0.42, 1.25, 1.21, 0.81,
         0.41, 1.37, 0.42), tol = 5e-3)
assert("T7 omega_B column", T7$omega_B,
       c(.81, .85, .94, .71, .67, .58, .07, .02, .99, .83, .43,
         .01, .96, .02), tol = 5e-3)
assert("T7 df column", T7$df,
       c(76, 76, 93, 36, 47, 28, 6.3, 7.4, 13.4, 23.7, 26.8, 17.2, 94, 9.7),
       tol = 5e-2)
assert("T7 flag count (7 of 11 coefficients)", sum(T7$flag[1:11]), 7, tol = 0)
assert("T7 contrast flags: C1 yes, C2 no, C3 no",
       as.numeric(T7$flag[12:14]), c(1, 0, 0), tol = 0)

## Section 3 prose: the C1 component cells and the two target layers.
assert("S3 C1 component cell DERs", T7$DER_emp[1:2], c(1.09, 1.25), tol = 5e-3)
assert("S3 C1 declared vs theorem", c(T7$DER_emp[12], T7$thm_marg[12]),
       c(1.39, 0.41), tol = 5e-3)


###############################################################################
## Section 5 : supplement tables
###############################################################################

## --- Table S-D.1: threshold sweep (beta1 side; the grid side lives with the
## contrast artifacts) ------------------------------------------------------
sweep <- read.csv(PC_frozen("stream1_threshold_sweep.csv"))
TSD1_beta1 <- sweep |>
  filter(coefficient == "beta1") |>
  transmute(c0, coverage = r3(cover_sel_mean), median_width = round(w_sel, 3)) |>
  arrange(c0)
assert("S-D.1 beta1 coverage over c0", TSD1_beta1$coverage,
       c(.977, .976, .975, .972, .969))
assert("S-D.1 beta1 median width over c0", TSD1_beta1$median_width,
       c(.669, .662, .650, .623, .596), tol = 5e-4)

TSD1_grid <- coc |>
  group_by(c0) |>
  summarise(coverage = r3(mean(cover_gat)),
            width_ratio = round(median(w_gat / w_bla), 3),
            gate_share = r2(mean(gate_share)), .groups = "drop") |>
  arrange(c0)
assert("S-D.1 grid coverage over c0", TSD1_grid$coverage,
       c(.975, .974, .973, .969, .966))
assert("S-D.1 grid width ratio over c0", TSD1_grid$width_ratio,
       c(.990, .977, .964, .936, .921), tol = 1e-3)
assert("S-D.1 grid gate share over c0", TSD1_grid$gate_share,
       c(.29, .26, .21, .10, .04))

## Section 6.1 prose: selective slope coverage moves .977 -> .969 over the grid.
assert("S6.1 threshold sensitivity endpoints",
       c(TSD1_beta1$coverage[TSD1_beta1$c0 == 1.05],
         TSD1_beta1$coverage[TSD1_beta1$c0 == 2.00]), c(.977, .969))

## --- Table S-D.2: grid diagnostics by contrast ----------------------------
stab <- read.csv(PC_frozen("rc11_stability.csv"))
rev  <- read.csv(PC_frozen("rc11_reversal.csv"))
dual <- read.csv(PC_frozen("rc11_dual_target.csv"))

TSD2 <- dual |>
  transmute(contrast, flag_rate = r3(flag_rw8), dual_agree = r2(agree)) |>
  left_join(stab |> group_by(contrast) |>
              summarise(cov_est_gate = r3(mean(cov_est)),
                        cov_med_gate = r3(mean(cov_med)), .groups = "drop"),
            by = "contrast") |>
  left_join(rev |> group_by(contrast) |>
              summarise(rev_c_not_comp = round(100 * mean(rev_c_not_comp), 1),
                        rev_comp_not_c = round(100 * mean(rev_comp_not_c), 1),
                        .groups = "drop"), by = "contrast") |>
  left_join(frag |> group_by(contrast) |>
              summarise(fragility = r3(mean(frag_rate)), .groups = "drop"),
            by = "contrast")
TSD2 <- TSD2[match(want6$contrast, TSD2$contrast), ]

assert("S-D.2 flag rate", TSD2$flag_rate, c(.183, .168, .388, .138, .382))
assert("S-D.2 dual agreement all 1.00", TSD2$dual_agree, rep(1, 5))
assert("S-D.2 estimated-gate coverage", TSD2$cov_est_gate,
       c(.972, .975, .973, .970, .973))
assert("S-D.2 median-gate coverage", TSD2$cov_med_gate,
       c(.962, .969, .962, .965, .964))
assert("S-D.2 reversal (contrast not components)", TSD2$rev_c_not_comp,
       c(5.3, 0.4, 0.9, 0.7, 0.6), tol = 5e-2)
assert("S-D.2 reversal (components not contrast)", TSD2$rev_comp_not_c,
       c(3.0, 0.1, 0.6, 0.0, 0.1), tol = 5e-2)
assert("S-D.2 fragility", TSD2$fragility, c(.043, .015, .167, .000, .167))

## Section 6.2 prose: the stability comparison and the reversal range.
assert("S6.2 estimated-gate range", range(TSD2$cov_est_gate), c(.970, .975))
assert("S6.2 median-gate range",    range(TSD2$cov_med_gate), c(.962, .969))
assert("S6.2 reversal range",
       range(c(TSD2$rev_c_not_comp, TSD2$rev_comp_not_c)), c(0.0, 5.3), tol = 5e-2)

## Worst single-cell fragility, quoted in Section 6.2 and Supplement S-C.2.
worst <- frag[which.max(frag$frag_rate), ]
assert("S-C.2 worst single-cell fragility (SC3 at J=16)",
       round(100 * worst$frag_rate, 1), 36.6, tol = 5e-2)

## --- conditional-coverage diagnostics (Supplement S-D.1) ------------------
ccov <- read.csv(PC_frozen("rc13_conditional_coverage.csv"))
pick <- function(f, b) ccov$cov[ccov$facet == f & ccov$der_bin == b]
TCC <- ccov |> transmute(facet, bin = der_bin, n, coverage = r3(cov),
                         median_width = round(w, 2))

assert("S-D.1 gate status coverage (unflagged, flagged)",
       c(pick("gate status", "unflagged"), pick("gate status", "flagged")),
       c(.959, .995))
assert("S-D.1 gate status n (unflagged, flagged)",
       c(ccov$n[ccov$facet == "gate status" & ccov$der_bin == "unflagged"],
         ccov$n[ccov$facet == "gate status" & ccov$der_bin == "flagged"]),
       c(782253, 173517), tol = 0)
assert("S-D.1 threshold proximity bands",
       c(pick("|log(DER/c0)| proximity", "(0,0.1]"),
         pick("|log(DER/c0)| proximity", "(0.1,0.25]")), c(.970, .962))
assert("S-D.1 df bins are monotone-decreasing in coverage",
       as.numeric(all(diff(ccov$cov[ccov$facet == "df bin (flagged only)"]) < 0)), 1, tol = 0)
assert("S-D.1 df bin coverages",
       r3(ccov$cov[ccov$facet == "df bin (flagged only)"]),
       c(1.000, .998, .996, .991, .982))
assert("S-D.1 calibrated mid-bin (0.95,1.05]", pick("DER bin", "(0.95,1.05]"), .954)
assert("S-D.1 extreme DER bin (4,Inf]", pick("DER bin", "(4,Inf]"), 1.000)

## Section 6.1 prose: no conditioning subset is anti-conservative.
assert("S6.1 no subset below nominal", as.numeric(min(ccov$cov) >= 0.95), 1, tol = 0)

## --- signed conservation display (Supplement S-E) -------------------------
cons <- read.csv(PC_frozen("rc9_conservation_signed.csv"))
TCONS <- cons |> transmute(rho, DEFF_bar = r2(DEFF_bar),
                           signed_gap = round(signed_gap, 3),
                           gap_pct = round(signed_gap_pct, 1),
                           cov_B_DEFF = round(jensen_cov, 3))
assert("S-E DEFF-bar column", TCONS$DEFF_bar, c(1.00, 3.77, 6.54, 8.39), tol = 5e-3)
assert("S-E signed gap column", TCONS$signed_gap, c(0, .294, .588, .784), tol = 5e-4)
assert("S-E gap percent column", TCONS$gap_pct, c(0, 7.8, 9.0, 9.3), tol = 5e-2)
assert("S-E gap equals Cov(B,DEFF) identically",
       max(abs(TCONS$signed_gap - TCONS$cov_B_DEFF)), 0, tol = 1e-9)
## Section 7 prose quotes the rho = 0.6 row.
assert("S7 signed gap at rho=0.6", TCONS$gap_pct[TCONS$rho == 0.6], 9.0, tol = 5e-2)

## --- target-layer decomposition L0-L3 (Supplement S-E) --------------------
lay <- read.csv(PC_frozen("rc12_layer_decomposition.csv"))
sel_rows <- c("postwks_c", "postwks_long", "percoll_c", "permale_c", "attrition_c",
              "C1:heavy-minus-freq", "C3:quantity-minus-BAC",
              "dv_catFrequency of heavy use")
TLAY <- lay[match(sel_rows, lay$estimand), ] |>
  transmute(estimand, L0_theorem = r2(L0_thm_marg), L1_perobs_HC0 = r2(L1_HC0_perobs),
            L2_CR2_declared = r2(L2_CR2_declared), L3_external = r2(L3_external_REML))
assert("S-E layer L0 column", TLAY$L0_theorem,
       c(0.47, 0.42, 1.25, 1.21, 0.81, 0.41, 0.42, 1.25), tol = 5e-3)
assert("S-E layer L1 column", TLAY$L1_perobs_HC0,
       c(2.35, 2.37, 3.04, 4.42, 3.83, 1.16, 0.82, 1.17), tol = 5e-3)
assert("S-E layer L2 column", TLAY$L2_CR2_declared,
       c(2.79, 2.70, 2.73, 3.71, 3.84, 1.39, 0.92, 1.25), tol = 5e-3)
assert("S-E layer L3 column", TLAY$L3_external,
       c(2.98, 2.72, 0.99, 6.40, 4.71, 1.37, 0.92, 1.27), tol = 5e-3)
## The L2 column must reproduce the frozen audit values (Table 7).
assert("S-E L2 reproduces the frozen audit column",
       max(abs(lay$L2_CR2_declared - lay$DER_emp_frozen)), 0, tol = 1e-12)


###############################################################################
## Section 6 : gate, then write
###############################################################################

if (.failed > 0L) {
  writeLines(c("build_tables.R assertion ledger", format(Sys.time()), "",
               .assertions), PC_out("tables", "_assertions.txt"))
  stop(sprintf(paste0("\n%d assertion(s) FAILED -- no tables written.\n",
                      "See output/tables/_assertions.txt for the ledger."),
               .failed), call. = FALSE)
}

write.csv(T5,   PC_out("tables", "table5_coefficient_oc.csv"), row.names = FALSE)
write.csv(T6,   PC_out("tables", "table6_contrast_oc.csv"), row.names = FALSE)
write.csv(T7,   PC_out("tables", "table7_tsl15_audit.csv"), row.names = FALSE)
write.csv(TSD1_beta1, PC_out("tables", "tableSD1_threshold_sweep_beta1.csv"), row.names = FALSE)
write.csv(TSD1_grid,  PC_out("tables", "tableSD1_threshold_sweep_grid.csv"), row.names = FALSE)
write.csv(TSD2, PC_out("tables", "tableSD2_grid_diagnostics.csv"), row.names = FALSE)
write.csv(TCC,  PC_out("tables", "tableSD_conditional_coverage.csv"), row.names = FALSE)
write.csv(TCONS,PC_out("tables", "tableSE_conservation_signed.csv"), row.names = FALSE)
write.csv(TLAY, PC_out("tables", "tableSE_layer_decomposition.csv"), row.names = FALSE)

writeLines(c("build_tables.R assertion ledger", format(Sys.time()), "",
             .assertions,
             "", sprintf("%d assertions, 0 failures.", length(.assertions))),
           PC_out("tables", "_assertions.txt"))

cat(sprintf("\n%d assertions, 0 failures.\n", length(.assertions)))
cat("Tables written to output/tables/ (ledger: _assertions.txt)\n")

# =============================================================================
# End of build_tables.R
# =============================================================================
