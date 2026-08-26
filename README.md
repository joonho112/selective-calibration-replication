# Replication package: Which Coefficients Need Correction?

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D%204.1-1f65b7.svg)](https://www.r-project.org/)

This repository is the replication package for

> **Which Coefficients Need Correction? Design-Effect-Ratio Diagnostics and
> Selective Calibration for Bayesian Meta-Analysis With Dependent Effect Sizes.**
> JoonHo Lee (2026).
> Preprint. Zenodo. <https://doi.org/10.5281/zenodo.22117610>

It reproduces every table, figure, and reported number in the paper: the
theorem verification, both simulation studies, and the applied audit of the
Tanner-Smith and Lipsey (2015) synthesis. Model fitting uses the companion R
package [**bayesRVE**](https://github.com/joonho112/bayesRVE), which implements
the correlated-effects working models and the calibration this paper gates.

---

## Overview

Bayesian meta-analysis with dependent effect sizes can be paired with a
post-processing calibration that rescales the posterior to a declared robust
variance target. That correction is currently applied to the whole coefficient
block at once. The paper points out that coefficients differ systematically in
how much within-study dependence they inherit, so blanket rescaling narrows the
posterior for estimands the hierarchical model was already protecting — at a
measurable cost in coverage. The **design-effect ratio (DER)**, the ratio of the
declared target variance to the working-posterior variance for a pre-specified
coefficient or contrast, is proposed as a two-sided diagnostic for applying the
calibration selectively.

This package's single job is to let any reader confirm each of those claims from
runnable code rather than take it on faith.

## What is reproduced

**The theory.** Every displayed identity of Section 4 — the directional
decomposition, the exact mixture representation, the random-effect ratio and its
finite-*J* factor, conservation and the *ρ* = 0 boundary, reparameterization
invariance, and the two-parameter CHE substitution — checked against brute-force
linear algebra and Monte Carlo (18/18) and then re-checked on the real *K* = 11
design (5/5). No data and no Stan: this runs in seconds.

**The coefficient-level stream.** A re-analysis of 955,762 stored replications
with **no new posterior sampling**, resting on the verified identity
DER = *r*<sub>k</sub><sup>2</sup> (median relative deviation 2.7 × 10⁻¹⁶ over
1.9 million rows). Reproduces Table 5: selective calibration holds .970–.975
coverage on the slopes where CR2 drops to .904, and holds .964–.972 on the
within-study dummies where blanket calibration narrows to .952–.961.

**The registered-contrast study.** An 18-cell design, 9,000 fits, five contrasts
registered before the simulation ran. Reproduces Table 6 and the grid
diagnostics. The per-replication shards ship with this package, so the whole
contrast analysis reruns **without Stan**.

**The applied audit.** The TSL15 synthesis — 1,198 effect sizes across 117
studies — reproducing Table 7, the signed conservation display, the target-layer
decomposition, and the per-study forest widening factors (median 1.88, range
0.47–8.06).

**The exhibits.** All seven numeric tables and all five figures, including the
workflow schematic of Figure 1, whose displayed constants are guarded against
the printed tier rules so that the diagram cannot drift from the procedure it
depicts.

## Reproduction tracks

Tracks V, T, and G reproduce **every table and figure in the paper with no
download of any kind**. The heavier tracks regenerate the upstream evidence.

| | Track V — exhibits | Track T — theory | Track G — contrasts | Track S — coefficient stream | Track F — applied audit | Track R — full grid |
|---|---|---|---|---|---|---|
| **Starts from** | committed `data/precomputed/` | nothing | committed `data/grid_shards/` | the Zenodo replication bulk | the TSL15 synthesis (OSF) | the DGP |
| **Reproduces** | every table and figure | Theorems 1–3, Corollary 1 | Table 6 + S-D.2 | Table 5 + S-D.1 | Table 7 + S-E | the 18 shards |
| **Requires** | R + CRAN | R only | R + CRAN | R + `arrow` | R + CmdStan + `bayesRVE` | R + CmdStan + `bayesRVE` |
| **Time** | seconds | seconds | ~1 min | ~10 min | ~15 min | hours |

## Quick start (Track V)

From the package root, or after opening
`selective-calibration-replication.Rproj` in RStudio:

```r
source("code/00_setup.R")                    # Track V is the default
source("code/05_exhibits/build_tables.R")    # all tables  -> output/tables/
source("code/05_exhibits/build_figures.R")   # all figures -> output/figures/
```

Both builders are **self-gating**. `build_tables.R` asserts 65 published values
against the frozen artifacts and writes nothing if any assertion fails;
`build_figures.R` runs 22 hard guards before writing a single figure. A drift
between the shipped artifacts and the manuscript cannot pass silently.

The cheapest independent check of the theory needs nothing at all:

```sh
Rscript code/01_theory/thy_01_verify_toy.R   # 18/18 checks, no data
```

## Requirements

- **R ≥ 4.1** (the paper's results were produced under R 4.6.0).
- **Tracks V, T, G: CRAN only** — `here`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `ragg`. No Stan.
- **Track S** adds `arrow`.
- **Tracks F and R** add `metafor`, `clubSandwich`, and the Stan toolchain plus
  the companion package, pinned to the tagged release so the API-sensitive
  pipeline resolves to a fixed version rather than the moving default branch:

  ```r
  remotes::install_github("joonho112/bayesRVE@v0.7.0")   # or pak::pak(...)
  cmdstanr::check_cmdstan_toolchain(fix = TRUE)
  cmdstanr::install_cmdstan()
  ```

`code/00_setup.R` enforces the R floor and installs only what the selected track
needs. Choose a heavier track for the session before sourcing it:

```r
Sys.setenv(DER_TRACK = "F"); source("code/00_setup.R")
```

## Repository structure

```
selective-calibration-replication/
|-- README.md                     # this file
|-- LICENSE                       # MIT, (c) 2026 JoonHo Lee
|-- CITATION.cff                  # paper + software metadata
|-- code/
|   |-- 00_setup.R                # track-aware entry point: packages, paths, constants
|   |-- R/der_workflow.R          # the analysis module (der_table, ccc_selective,
|   |                             #   conservation_signed, rescale_contrast, sat_df_contrast)
|   |-- 01_theory/                # thy_01 constructed truth (18 checks)
|   |                             # thy_02 the real K=11 design (5 checks)
|   |-- 02_coefficient_stream/    # cst_00 the DER = r_k^2 identity check
|   |                             # cst_01 the retroactive stream synthesis
|   |-- 03_contrast_grid/         # grd_00 run the 18-cell grid (9,000 fits)
|   |                             # grd_01 analysis from the committed shards
|   |-- 04_application/           # app_00 build the TSL15 analytic sample from OSF
|   |                             # app_01 CE and CHE fits
|   |                             # app_02 the audit exhibits
|   |-- 05_exhibits/              # build_tables.R, build_figures.R (both self-gating)
|   `-- tests/test_module.R       # 13 module acceptance checks
|-- data/
|   |-- DATA_ACCESS.md            # what ships, what does not, and where to get it
|   |-- precomputed/              # the frozen analytic layer (~140 KB, 22 CSVs)
|   |-- grid_shards/              # per-replication contrast grid (~8.5 MB, 18 shards)
|   `-- tsl15_calibration.rds     # the derived DGP pool (52 KB)
|-- manifest/
|   |-- pipeline_manifest.csv     # SHA-256 ledger of all 41 shipped artifacts
|   `-- verify_data.R             # re-hashes and reports; exits non-zero on mismatch
|-- verification/
|   |-- reproduction-map.csv      # target -> track -> script -> reads -> writes -> how verified
|   `-- expected/                 # reader-facing diff targets (Tables 5-7, the toy ledger)
`-- output/                       # generated tables and figures land here (ships empty)
```

## Data availability

- **Tracks V, T, and G need nothing external.** The frozen aggregates and the
  grid shards are committed, and both are derived products of the author's own
  pipeline — no third-party data is redistributed here.
- **The TSL15 raw data is third-party: linked, not vendored.** Track F downloads
  it from OSF ([`x8yre`](https://osf.io/x8yre); Pustejovsky and Tipton 2022) and
  `code/04_application/app_00_build_data.R` rebuilds the analytic sample behind a
  verification gate (1,198 × 117, median 6 ES/study, range 1–108, six categories
  of 56–470, 94 studies spanning more than one).
- **The stored replication layer is archived, not committed.** The ~433 MB
  Parquet bulk that Track S re-analyses lives on Zenodo at DOI
  [10.5281/zenodo.21259722](https://doi.org/10.5281/zenodo.21259722).

Full detail, including the environment variables that point at each external
input, is in [`data/DATA_ACCESS.md`](data/DATA_ACCESS.md).

## Reproducibility

- **Seeds are fixed throughout.** The applied fits use seed `20260703`; the
  contrast grid uses `seed(cell, r) = 9,000,000 + cell_index × 10,000 + r`.
- **Verify the shipped data first.** `Rscript manifest/verify_data.R` re-hashes
  every committed artifact against the SHA-256 ledger and exits non-zero on any
  mismatch, missing file, or stray. Run it before diagnosing a disagreement: it
  separates "my inputs differ" from "my computation differs".
- **What reproduces exactly.** Tracks V, T, G, and S do arithmetic on frozen
  inputs and reproduce every published table and figure exactly. On the
  author's machine a fresh Track-F run also reproduced the applied audit
  exactly, seed for seed; on a different CmdStan version, compiler, or BLAS the
  MCMC-derived quantities may move in the last decimal place. Everything not
  derived from MCMC — the theorem checks, the external `clubSandwich` benchmark,
  the arithmetic in every builder — reproduces exactly on any platform.
- **Two independent implementations.** The applied audit computes its DER
  columns through this package's own module *and* through `metafor` +
  `clubSandwich` on a REML refit. Agreement between those columns is the
  cross-implementation check Section 7 reports.

## Citation

```bibtex
@misc{lee2026selective,
  author       = {Lee, JoonHo},
  title        = {Which Coefficients Need Correction? {Design-Effect-Ratio}
             Diagnostics and Selective Calibration for {Bayesian}
             Meta-Analysis With Dependent Effect Sizes},
  year         = {2026},
  organization = {Zenodo},
  note         = {Preprint},
  doi          = {10.5281/zenodo.22117610},
  url          = {https://doi.org/10.5281/zenodo.22117610}
}
```

The identifier and DOI will be added here once the preprint is posted.

The pipeline depends on the companion R package:

```bibtex
@Manual{bayesRVE,
  author  = {Lee, JoonHo and Tipton, Elizabeth},
  title   = {bayesRVE: Bayesian Meta-Analysis with Robust Variance Estimation
             via Cholesky Calibration Correction},
  year    = {2026},
  note    = {R package version 0.7.0},
  url     = {https://joonho112.github.io/bayesRVE/}
}
```

Machine-readable metadata is in [`CITATION.cff`](CITATION.cff).

## Author

- **JoonHo Lee**, The University of Alabama
  ([jlee296@ua.edu](mailto:jlee296@ua.edu), GitHub
  [@joonho112](https://github.com/joonho112), ORCID
  [0009-0006-4019-8703](https://orcid.org/0009-0006-4019-8703))

## License

Released under the MIT License. Copyright (c) 2026 JoonHo Lee. See
[`LICENSE`](LICENSE).
