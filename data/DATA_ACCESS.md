# Data access

This package ships everything needed to reproduce **every number the paper
reports**. It does not ship two classes of input: third-party study data, and
large regenerable bulk. This file says exactly what is here, what is not, where
to get what is not, and which reproduction tracks need it.

---

## What ships in this repository

| Path | Size | What it is |
|---|---|---|
| `data/precomputed/` | ~140 KB | **The frozen analytic layer.** Twenty-two CSVs carrying every aggregate the paper prints: the coefficient-stream operating characteristics and DER distributions, the registered-contrast results and their diagnostics, the TSL15 audit table and its variant columns, the theorem-layer DER table, the conservation display, the target-layer decomposition, the conditional-coverage diagnostics, the threshold sweeps, and the two verification ledgers. |
| `data/grid_shards/` | ~8.5 MB | **The registered-contrast grid, per replication.** Eighteen shards, one per cell, each carrying for every retained replication the full posterior covariance, the target covariance at both declared working correlations, the per-contrast sufficient statistics (center, raw sd, raw quantile interval, DER, df), and the per-coefficient DERs. This is what lets Track G rebuild every contrast number **without Stan and without refitting 9,000 models**. |
| `data/tsl15_calibration.rds` | 52 KB | The derived DGP pool (study structures, moderator values, sampling-variance profiles resampled from the TSL15 database) that the contrast grid draws from. The authors' own derived product. |

Nothing in `data/precomputed/` or `data/grid_shards/` is third-party: both are
derived products of the authors' own pipeline.

---

## What does not ship, and why

### 1. The TSL15 raw study data — third-party, linked not vendored

The applied audit of Section 7 uses the Tanner-Smith and Lipsey (2015)
synthesis of brief alcohol interventions, in the analytic form curated by
Pustejovsky and Tipton (2022). **That raw file belongs to its original authors
and is not redistributed here.**

To run Tracks F and R:

1. Open the Pustejovsky and Tipton (2022) replication materials on OSF:
   <https://osf.io/x8yre>
2. Open the **Brief alcohol interventions** component and download
   `Tanner-Smith-Lipsey-2015-subset.rds` (1,289 effect sizes × 20 columns,
   133 studies).
3. Place it at `data/tsl15_raw/Tanner-Smith-Lipsey-2015-subset.rds`, or point
   the environment variable at wherever you saved it:

   ```r
   Sys.setenv(DER_TSL15_RAW = "/full/path/to/Tanner-Smith-Lipsey-2015-subset.rds")
   ```
4. Build the analytic sample:

   ```sh
   Rscript code/04_application/app_00_build_data.R
   ```

That script applies P&T's published complete-case rule, derives the five model
covariates from their published centering conventions, and **verifies before
writing anything** that the result is exactly 1,198 effect sizes across 117
studies (median 6 per study, range 1–108), with six outcome categories of
56–470 estimates and 94 studies spanning more than one. If any check fails it
stops and writes nothing.

**Cite the original sources, not this package:**

> Tanner-Smith, E. E., & Lipsey, M. W. (2015). Brief alcohol interventions for
> adolescents and young adults: A systematic review and meta-analysis.
> *Journal of Substance Abuse Treatment*, 51, 1–18.
> <https://doi.org/10.1016/j.jsat.2014.09.001>
>
> Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance
> estimation: Expanding the range of working models. *Prevention Science*,
> 23(3), 425–438. <https://doi.org/10.1007/s11121-021-01246-3>

### 2. The stored replication layer — large, archived not committed

The coefficient-level stream of Section 6.1 re-analyses the stored replications
of the companion three-layer paper: ~433 MB of Parquet, 5.7 million rows. It is
archived on Zenodo rather than committed here.

**DOI: [10.5281/zenodo.21259722](https://doi.org/10.5281/zenodo.21259722)**

Download `replications.parquet` and `full_study_grid_sorted.csv` from that
record, then either place them under `data/bulk/` or point the environment
variables at your copies:

```r
Sys.setenv(DER_BULK_PARQUET   = "/full/path/to/replications.parquet")
Sys.setenv(DER_CONDITION_GRID = "/full/path/to/full_study_grid_sorted.csv")
```

This is needed only for Track S. **Every number Track S produces is already
frozen in `data/precomputed/`**, so a reader who only wants to verify the
paper never has to download it.

### 3. The Monte Carlo engine — needed only to regenerate the grid from scratch

`code/03_contrast_grid/grd_00_run_grid.R` re-runs all 9,000 fits from the
data-generating process. It needs the simulation engine of the companion paper
(`generate_meta()`, `get_true_beta()`, the `SIM_*` MCMC constants):

```r
Sys.setenv(DER_SIM_CODEBASE = "/path/to/bayesRVE-simulation-codebase")
```

Most readers should not run this. The committed shards in `data/grid_shards/`
reproduce every reported contrast number through `grd_01_analysis.R`, which
needs no Stan at all.

---

## Which track needs what

| Track | Needs | External data required |
|---|---|---|
| **V** — tables and figures | R + CRAN | **none** |
| **T** — theorem verification | R only | **none** |
| **G** — contrast analysis | R + CRAN | **none** (uses committed shards) |
| **S** — coefficient stream | R + `arrow` | the Zenodo bulk |
| **F** — applied audit | R + CmdStan + `bayesRVE` | the OSF raw file |
| **R** — full grid rerun | R + CmdStan + `bayesRVE` | the simulation codebase |

Tracks V, T, and G together reproduce **every table and figure in the paper**
with no download of any kind.

---

## Generated files (not committed)

These are written by the pipeline and are ignored by git:

| Path | Written by |
|---|---|
| `data/tsl15_analytic.rds` | `app_00_build_data.R` |
| `data/tsl15_{ce,che}_bundle.rds` | `app_01_fits.R` |
| `output/tables/*.csv`, `output/figures/*.png` | the builders in `code/05_exhibits/` and the analysis scripts |

To confirm a rerun matches the shipped artifacts, diff the regenerated CSVs in
`output/tables/` against their counterparts in `data/precomputed/`; see
`verification/reproduction-map.csv` for the target-by-target map.
