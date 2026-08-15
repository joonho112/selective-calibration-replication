# =============================================================================
# 00_setup.R: environment setup, track selection, and shared paths
# =============================================================================
#
# Purpose : Single entry point for every script in this package. Selects a
#           reproduction track, checks the R version, installs and loads only
#           the packages that track needs, resolves the package root once, and
#           exposes the shared path helpers (PC_data(), PC_out(), PC_code())
#           and the analysis module in code/R/der_workflow.R.
#
#           Track V (the default) reproduces every number, table, and figure
#           in the paper from the committed frozen artifacts in
#           data/precomputed/ -- CRAN only, no Stan, no downloads. Track G
#           re-runs the registered-contrast analysis from the committed
#           per-replication grid shards (still no Stan). Tracks S, F, and R
#           regenerate the upstream evidence and need more: Track S the Paper B
#           replication bulk, Tracks F and R the Stan toolchain and bayesRVE.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
# Reads   : code/R/der_workflow.R
# Writes  : nothing (defines objects in the calling environment)
# Run     : source("code/00_setup.R")            # Track V, the default
#           Sys.setenv(DER_TRACK = "R"); source("code/00_setup.R")
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================


###############################################################################
## Section 1 : track selection
###############################################################################

cat("=== selective-calibration-replication: environment setup ===\n\n")

# DER_TRACK selects how much of the pipeline is exercised. Every track
# reproduces the paper's numbers; they differ in start point and toolchain:
#
#   Track  Starts from                  Reproduces                Requires
#   -----  ---------------------------  ------------------------  ---------------
#   V      committed precomputed CSVs   every table and figure    R + CRAN
#   T      nothing (constructed truth)  the theorem verification  R only
#   G      committed grid shards        registered-contrast OCs   R + CRAN
#   S      Paper B replication bulk     the coefficient stream    R + arrow
#   F      the TSL15 synthesis          the applied audit         R + Stan + bayesRVE
#   R      the contrast-grid DGP        9,000 new fits            R + Stan + bayesRVE
#
# Track V is the default and needs no Stan and no restricted data. Choose a
# heavier track for the current session with, e.g.:
#   Sys.setenv(DER_TRACK = "F"); source("code/00_setup.R")
TRACK <- toupper(Sys.getenv("DER_TRACK", "V"))
if (!TRACK %in% c("V", "T", "G", "S", "F", "R")) {
  stop("DER_TRACK must be one of 'V', 'T', 'G', 'S', 'F', 'R' (current: ",
       TRACK, ").", call. = FALSE)
}

# Tracks F and R fit models and need the Stan toolchain plus the companion
# package; Track S reads the Paper B analytic bulk and needs arrow.
NEEDS_STAN  <- TRACK %in% c("F", "R")
NEEDS_ARROW <- identical(TRACK, "S")

cat(sprintf("  Track: %s\n", TRACK))
if (!NEEDS_STAN) {
  cat("  This track installs no Stan toolchain (no cmdstanr, CmdStan, bayesRVE).\n")
  cat("  For the applied audit or a grid rerun, run:\n")
  cat("    Sys.setenv(DER_TRACK = 'F'); source('code/00_setup.R')\n")
}


###############################################################################
## Section 2 : R version floor
###############################################################################

r_version <- getRversion()
if (r_version < "4.1.0") {
  stop("R >= 4.1 is required (current: ", r_version, ").", call. = FALSE)
}
cat(sprintf("  R version: %s\n", r_version))


###############################################################################
## Section 3 : packages, by track
###############################################################################

# The reporting stack every track needs. Kept deliberately small: the frozen
# artifacts are plain CSVs, so Track V runs on base R plus these.
pkgs_core <- c("here", "dplyr", "tidyr", "ggplot2", "patchwork", "ragg")

# Track S reads the Paper B replication bulk, which is stored as Parquet.
pkgs_arrow <- "arrow"

# Tracks F and R fit models and compare against the external frequentist
# benchmark used in the applied audit.
pkgs_stan <- c("cmdstanr", "metafor", "clubSandwich")

pkgs <- c(pkgs_core,
          if (NEEDS_ARROW) pkgs_arrow,
          if (NEEDS_STAN) pkgs_stan)

install_if_missing <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) return(invisible(TRUE))
  cat(sprintf("  installing %s ...\n", p))
  if (identical(p, "cmdstanr")) {
    install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                           getOption("repos")))
  } else {
    install.packages(p)
  }
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("failed to install required package: ", p, call. = FALSE)
  }
  invisible(TRUE)
}
invisible(lapply(pkgs, install_if_missing))

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  if (NEEDS_ARROW) library(arrow)
  if (NEEDS_STAN) { library(metafor); library(clubSandwich) }
})

# bayesRVE is pinned to the tagged release: the pipeline is API-sensitive, so
# it must resolve to a fixed version rather than the moving default branch.
if (NEEDS_STAN) {
  if (!requireNamespace("bayesRVE", quietly = TRUE)) {
    stop(call. = FALSE, paste0(
      "\nTracks F and R need the companion package bayesRVE, pinned to v0.7.0:\n",
      "  remotes::install_github(\"joonho112/bayesRVE@v0.7.0\")\n",
      "  # or: pak::pak(\"joonho112/bayesRVE@v0.7.0\")\n",
      "They also need a working CmdStan installation:\n",
      "  cmdstanr::check_cmdstan_toolchain(fix = TRUE); cmdstanr::install_cmdstan()"))
  }
  suppressPackageStartupMessages(library(bayesRVE))
  cat(sprintf("  bayesRVE: %s\n", as.character(packageVersion("bayesRVE"))))
}


###############################################################################
## Section 4 : paths (resolved once, never hard-coded)
###############################################################################

# here::here() walks up to the project marker (.Rproj / .git). If `here` cannot
# resolve, fall back to the working directory so scripts still run from root.
PC_ROOT <- tryCatch(here::here(), error = function(e) getwd())

PC_data  <- function(...) file.path(PC_ROOT, "data", ...)
PC_code  <- function(...) file.path(PC_ROOT, "code", ...)
PC_out   <- function(...) file.path(PC_ROOT, "output", ...)
PC_frozen <- function(...) file.path(PC_ROOT, "data", "precomputed", ...)

dir.create(PC_out("figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(PC_out("tables"),  recursive = TRUE, showWarnings = FALSE)

cat(sprintf("  Package root: %s\n", PC_ROOT))


###############################################################################
## Section 5 : the analysis module and the paper's fixed constants
###############################################################################

source(PC_code("R", "der_workflow.R"))

# The declared gate threshold and the operational working correlation. Both are
# declared conventions of the paper, not estimates (Sections 2.2 and 5).
C0_DEFAULT   <- 1.2
RHO_WORK     <- 0.6

# Seeds, fixed throughout. The applied fits use one seed; the contrast grid
# uses seed(cell, r) = 9000000 + cell_index * 10000 + r.
SEED_TSL15   <- 20260703
SEED_GRID_BASE <- 9000000L

cat("\n  Module loaded: der_table(), ccc_selective(), conservation_signed(),\n")
cat("                 rescale_contrast(), sat_df_contrast()\n")
cat(sprintf("  Constants: c0 = %.1f, rho_work = %.1f, seeds fixed\n",
            C0_DEFAULT, RHO_WORK))
cat("\n=== setup complete ===\n\n")

# =============================================================================
# End of 00_setup.R
# =============================================================================
