# =============================================================================
# verify_data.R: check every shipped artifact against the SHA-256 ledger
# =============================================================================
#
# Purpose : Confirm that the committed data layer is exactly what the paper was
#           built from. Reads manifest/pipeline_manifest.csv -- a SHA-256 ledger
#           of every file in data/precomputed/, data/grid_shards/, and the
#           derived DGP pool -- and re-hashes each file on disk. Reports any
#           mismatch, any missing file, and any file present on disk but absent
#           from the ledger, then exits non-zero if anything is wrong.
#
#           Run this first if a reproduction disagrees with the paper: it
#           separates "my inputs differ" from "my computation differs".
#
# Paper   : Lee (2026). Supplement S-G (verification ledger).
# Reads   : manifest/pipeline_manifest.csv and the files it lists
# Writes  : nothing (console report only)
# Run     : Rscript manifest/verify_data.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

ROOT <- tryCatch(here::here(), error = function(e) getwd())

if (!requireNamespace("digest", quietly = TRUE)) {
  stop("package 'digest' is required: install.packages(\"digest\")", call. = FALSE)
}

LEDGER <- file.path(ROOT, "manifest", "pipeline_manifest.csv")
if (!file.exists(LEDGER)) {
  stop("ledger not found: ", LEDGER, call. = FALSE)
}
man <- read.csv(LEDGER, stringsAsFactors = FALSE)

cat("=== verifying", nrow(man), "shipped artifacts against the SHA-256 ledger ===\n\n")

missing  <- character(0)
mismatch <- character(0)

for (i in seq_len(nrow(man))) {
  p <- file.path(ROOT, man$path[i])
  if (!file.exists(p)) { missing <- c(missing, man$path[i]); next }
  got <- digest::digest(p, algo = "sha256", file = TRUE)
  if (!identical(got, man$sha256[i])) {
    mismatch <- c(mismatch, sprintf("%s\n    ledger %s\n    ondisk %s",
                                    man$path[i], man$sha256[i], got))
  }
}

## Files on disk that the ledger does not know about: not an error, but worth
## surfacing -- an unlisted file in the shipped tree is usually a stray.
tracked <- normalizePath(file.path(ROOT, man$path), mustWork = FALSE)
ondisk  <- normalizePath(c(
  list.files(file.path(ROOT, "data", "precomputed"), full.names = TRUE),
  list.files(file.path(ROOT, "data", "grid_shards"), full.names = TRUE)),
  mustWork = FALSE)
untracked <- setdiff(ondisk, tracked)

if (length(missing))  cat("MISSING (", length(missing), "):\n  ",
                          paste(missing, collapse = "\n  "), "\n\n", sep = "")
if (length(mismatch)) cat("HASH MISMATCH (", length(mismatch), "):\n  ",
                          paste(mismatch, collapse = "\n  "), "\n\n", sep = "")
if (length(untracked)) cat("UNTRACKED in shipped tree (", length(untracked), "):\n  ",
                           paste(basename(untracked), collapse = "\n  "), "\n\n", sep = "")

if (length(missing) || length(mismatch)) {
  cat("RESULT: FAIL\n")
  quit(status = 1)
}
cat(sprintf("RESULT: PASS -- all %d artifacts match the ledger.\n", nrow(man)))

# =============================================================================
# End of verify_data.R
# =============================================================================
