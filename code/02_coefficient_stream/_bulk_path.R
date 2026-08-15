# =============================================================================
# _bulk_path.R: resolve the Paper B replication bulk and condition grid
# =============================================================================
#
# Purpose : The coefficient-level stream (Section 6.1) re-analyses the stored
#           replication layer of the companion three-layer paper. That layer is
#           ~433 MB and is NOT committed here: it is archived on Zenodo at DOI
#           10.5281/zenodo.21259722. These two helpers resolve the reader's
#           local copy and fail with actionable instructions when it is absent,
#           so no script in code/02_coefficient_stream/ ever hard-codes a path.
#
# Paper   : Lee (2026), Section 6.1.
# Reads   : nothing (defines two functions)
# Writes  : nothing
# Run     : sourced by cst_00_identity_check.R and cst_01_retro_analysis.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

DER_bulk_parquet <- function() {
  p <- Sys.getenv("DER_BULK_PARQUET",
                  unset = file.path(PC_ROOT, "data", "bulk",
                                    "replications.parquet"))
  if (!file.exists(p)) {
    stop(call. = FALSE, paste0(
      "\nThe stored replication layer was not found:\n  ", p, "\n\n",
      "It is ~433 MB and is not committed to this package. It is the analytic\n",
      "bulk of the companion three-layer paper, archived on Zenodo:\n",
      "  https://doi.org/10.5281/zenodo.21259722\n\n",
      "Download replications.parquet from that record and either place it at\n",
      "  data/bulk/replications.parquet\n",
      "or point the environment variable at your copy:\n",
      "  Sys.setenv(DER_BULK_PARQUET = \"/full/path/to/replications.parquet\")\n\n",
      "You do NOT need this file to reproduce any reported number: the frozen\n",
      "aggregates in data/precomputed/ carry every value the paper prints, and\n",
      "code/05_exhibits/ rebuilds every table and figure from them."))
  }
  p
}

DER_grid_csv <- function() {
  p <- Sys.getenv("DER_CONDITION_GRID",
                  unset = file.path(PC_ROOT, "data", "bulk",
                                    "full_study_grid_sorted.csv"))
  if (!file.exists(p)) {
    stop(call. = FALSE, paste0(
      "\nThe 324-condition grid was not found:\n  ", p, "\n\n",
      "It ships with the same Zenodo record as the replication bulk\n",
      "(https://doi.org/10.5281/zenodo.21259722) and with the simulation\n",
      "codebase of the companion paper. Place it at\n",
      "  data/bulk/full_study_grid_sorted.csv\n",
      "or set DER_CONDITION_GRID to your copy."))
  }
  p
}

# =============================================================================
# End of _bulk_path.R
# =============================================================================
