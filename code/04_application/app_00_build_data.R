# =============================================================================
# app_00_build_data.R: rebuild the TSL15 analytic sample from the OSF raw file
# =============================================================================
#
# Purpose  : Reconstruct the Tanner-Smith & Lipsey (2015) brief-alcohol-
#            intervention analytic sample used by the applied audit of
#            Section 7, starting from the third-party raw subset distributed by
#            Pustejovsky & Tipton (2022). The raw tibble (1289 effect sizes x
#            20 columns, 133 studies) is read from a reader-supplied OSF
#            download; the script applies P&T's published complete-case rule --
#            keep rows with non-missing percoll, attrition_all, and permale --
#            derives the five model covariates from their published centering
#            conventions, and then verifies, before writing anything, that the
#            result is exactly 1198 effect sizes across 117 studies (median 6
#            ES/study, range 1-108) with the six outcome categories in the
#            order the paper's cell-means coding assumes.
#
#            The five derived covariates, and the conventions behind them:
#              postwks_c    = pmin(postwks, 26) - 12   follow-up week, centered
#                                                      at 12 and capped at 26
#              postwks_long = 1(postwks > 26)          long-follow-up indicator
#              percoll_c    = percoll - 1              % college, centered at 1
#              permale_c    = permale - 0.5            % male, centered at 0.5
#              attrition_c  = attrition_all - median(attrition_all)
#            The cap and the long-follow-up indicator together let a single
#            follow-up variable carry both the short-horizon slope and the
#            long-horizon shift; this is the specification the registry of
#            Table 2 declares (K = 11: six cell means + these five moderators).
#
#            The raw file is THIRD-PARTY and is NOT redistributed with this
#            package. The reader downloads it from OSF; see Reads. Cite the
#            ORIGINAL data sources below -- NOT this replication package:
#              Tanner-Smith, E. E., & Lipsey, M. W. (2015). Brief alcohol
#                interventions for adolescents and young adults: A systematic
#                review and meta-analysis. Journal of Substance Abuse
#                Treatment, 51, 1-18. doi:10.1016/j.jsat.2014.09.001
#              Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with
#                robust variance estimation: Expanding the range of working
#                models. Prevention Science, 23(3), 425-438.
#                doi:10.1007/s11121-021-01246-3 (replication materials on OSF,
#                https://osf.io/x8yre).
#
# Paper    : Lee (2026), Section 7 and Supplement S-E (data build).
# Reads    : data/tsl15_raw/Tanner-Smith-Lipsey-2015-subset.rds -- the raw
#            subset from Pustejovsky & Tipton (2022), downloaded by the reader
#            from OSF (https://osf.io/x8yre, "Brief alcohol interventions"
#            component). NOT committed to this package. Override the location
#            with the DER_TSL15_RAW environment variable.
# Writes   : data/tsl15_analytic.rds -- the derived, regenerable analytic
#            sample (1198 x 117) with the five model covariates; the input to
#            app_01_fits.R and to the theory check in code/01_theory/.
# Run      : Rscript code/04_application/app_00_build_data.R
# Author   : JoonHo Lee (jlee296@ua.edu)
# License  : MIT
# =============================================================================

ROOT <- tryCatch(here::here(), error = function(e) getwd())


###############################################################################
## Section 1 : resolve the raw-file path (OSF download; not committed)
###############################################################################

RAW_PATH <- Sys.getenv(
  "DER_TSL15_RAW",
  unset = file.path(ROOT, "data", "tsl15_raw",
                    "Tanner-Smith-Lipsey-2015-subset.rds")
)

if (!file.exists(RAW_PATH)) {
  stop(call. = FALSE, paste0(
    "\n",
    "Raw data file not found:\n",
    "  ", RAW_PATH, "\n\n",
    "This package does NOT redistribute the Tanner-Smith & Lipsey (2015)",
    " raw\nsubset -- it is third-party data.",
    " To build the analytic sample yourself:\n\n",
    "  1. Open the Pustejovsky & Tipton (2022) replication materials on OSF:\n",
    "       https://osf.io/x8yre\n",
    "  2. Open the \"Brief alcohol interventions\" component and download\n",
    "       Tanner-Smith-Lipsey-2015-subset.rds\n",
    "  3. Place that file at the path shown above, i.e.\n",
    "       data/tsl15_raw/Tanner-Smith-Lipsey-2015-subset.rds\n",
    "     (relative to the replication package root); OR point the\n",
    "     DER_TSL15_RAW environment variable at wherever you saved it:\n",
    "       Sys.setenv(DER_TSL15_RAW = \"/full/path/to/",
    "Tanner-Smith-Lipsey-2015-subset.rds\")\n\n",
    "Then re-run this script."
  ))
}


###############################################################################
## Section 2 : read the raw subset and check the data contract
###############################################################################

raw <- as.data.frame(readRDS(RAW_PATH))

## Guard against the wrong file before anything else touches it.
required_cols <- c("studyid", "esid", "es", "V", "dv_cat", "postwks",
                   "percoll", "permale", "attrition_all")
missing_cols  <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0L) {
  stop(call. = FALSE, sprintf(paste0(
    "The raw file at\n  %s\nis missing expected column(s): %s.\n",
    "Columns found: %s.\n",
    "Is this the correct file (Tanner-Smith-Lipsey-2015-subset.rds)?"),
    RAW_PATH, paste(missing_cols, collapse = ", "),
    paste(names(raw), collapse = ", ")))
}

cat(sprintf("Read raw subset: %d effect sizes x %d columns, %d studies.\n",
            nrow(raw), ncol(raw), length(unique(as.character(raw$studyid)))))


###############################################################################
## Section 3 : the published complete-case filter
###############################################################################

keep     <- !is.na(raw$percoll) & !is.na(raw$attrition_all) & !is.na(raw$permale)
analytic <- raw[keep, , drop = FALSE]


###############################################################################
## Section 4 : derive the five model covariates
###############################################################################

analytic$postwks_c    <- pmin(analytic$postwks, 26) - 12
analytic$postwks_long <- as.numeric(analytic$postwks > 26)
analytic$percoll_c    <- analytic$percoll - 1
analytic$permale_c    <- analytic$permale - 0.5
analytic$attrition_c  <- analytic$attrition_all - median(analytic$attrition_all)

## The cell-means coding of Table 2 numbers the six outcome categories in the
## order below; the factor must carry exactly these levels, in this order, or
## the coefficient vector no longer matches the registry.
DV_LEVELS <- c("Frequency of use", "Frequency of heavy use",
               "Quantity of use", "Peak consumption",
               "Blood alcohol concentration", "Combined measures")
analytic$dv_cat <- factor(as.character(analytic$dv_cat), levels = DV_LEVELS)


###############################################################################
## Section 5 : verification gate (stop on mismatch)
###############################################################################

sid       <- as.character(analytic$studyid)
n_es      <- nrow(analytic)
n_studies <- length(unique(sid))
es_per    <- as.integer(table(sid))

## Published TSL15 analytic dimensions (Supplement S-E) and the derived-column
## contract (the values Section 7 and the theory layer depend on).
problems <- character(0)
chk <- function(cond, msg) if (!isTRUE(cond)) problems <<- c(problems, msg)

chk(n_es == 1198L,
    sprintf("effect sizes: got %d, expected 1198", n_es))
chk(n_studies == 117L,
    sprintf("studies: got %d, expected 117", n_studies))
chk(stats::median(es_per) == 6,
    sprintf("median ES/study: got %s, expected 6", stats::median(es_per)))
chk(min(es_per) == 1L && max(es_per) == 108L,
    sprintf("ES/study range: got %d-%d, expected 1-108",
            min(es_per), max(es_per)))
chk(!any(is.na(analytic$dv_cat)),
    "dv_cat: unexpected category outside the six declared levels")
chk(nlevels(analytic$dv_cat) == 6L,
    sprintf("dv_cat levels: got %d, expected 6", nlevels(analytic$dv_cat)))

## Six outcome categories with 56-470 estimates each; 94 of 117 studies
## contribute to more than one category (Supplement S-E).
cat_n <- as.integer(table(analytic$dv_cat))
chk(min(cat_n) == 56L && max(cat_n) == 470L,
    sprintf("category sizes: got %d-%d, expected 56-470", min(cat_n), max(cat_n)))
multi <- sum(tapply(as.character(analytic$dv_cat), sid,
                    function(z) length(unique(z))) > 1L)
chk(multi == 94L,
    sprintf("studies in >1 category: got %d, expected 94", multi))

## Derived-covariate contract, to four decimals (Section 7's design matrix).
chk(abs(min(analytic$postwks_c) - (-12)) < 1e-8 &&
      abs(max(analytic$postwks_c) - 14) < 1e-8,
    "postwks_c: expected range -12 to 14")
chk(abs(mean(analytic$postwks_long) - 0.16778) < 1e-4,
    sprintf("postwks_long mean: got %.5f, expected 0.16778",
            mean(analytic$postwks_long)))
chk(abs(min(analytic$percoll_c) - (-1)) < 1e-8 &&
      abs(max(analytic$percoll_c) - 0) < 1e-8,
    "percoll_c: expected range -1 to 0")
chk(abs(min(analytic$permale_c) - (-0.5)) < 1e-8 &&
      abs(max(analytic$permale_c) - 0.5) < 1e-8,
    "permale_c: expected range -0.5 to 0.5")
chk(abs(stats::median(analytic$attrition_c)) < 1e-12,
    "attrition_c: expected exact zero median")

if (length(problems) > 0L) {
  stop(call. = FALSE, paste0(
    "Verification gate FAILED -- the rebuilt sample does not match the\n",
    "published TSL15 analytic contract:\n  - ",
    paste(problems, collapse = "\n  - "),
    "\nExpected: 1198 effect sizes, 117 studies, median 6 ES/study ",
    "(range 1-108),\nsix outcome categories of 56-470 estimates, ",
    "94 studies in more than one.\n",
    "Check that DER_TSL15_RAW points at the correct raw subset and that no\n",
    "rows were altered."))
}

cat(sprintf(paste0(
  "Verification gate PASSED.\n",
  "  Analytic sample : %d effect sizes across %d studies.\n",
  "  ES per study    : median %s (range %d-%d).\n",
  "  Outcome cells   : %d categories, %d-%d estimates each ",
  "(%d studies span >1).\n"),
  n_es, n_studies, stats::median(es_per), min(es_per), max(es_per),
  nlevels(analytic$dv_cat), min(cat_n), max(cat_n), multi))


###############################################################################
## Section 6 : write the derived analytic object
###############################################################################

OUT_PATH <- file.path(ROOT, "data", "tsl15_analytic.rds")
dir.create(dirname(OUT_PATH), recursive = TRUE, showWarnings = FALSE)
saveRDS(analytic, OUT_PATH)

cat(sprintf("\nWrote analytic sample to:\n  %s\n", OUT_PATH))
cat("This derived, regenerable file is the input to app_01_fits.R.\n")
cat("Reminder: cite the ORIGINAL data sources (Tanner-Smith & Lipsey, 2015;\n")
cat("Pustejovsky & Tipton, 2022), not this replication package.\n")

# =============================================================================
# End of app_00_build_data.R
# =============================================================================
