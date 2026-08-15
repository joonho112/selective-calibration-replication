# =============================================================================
# thy_02_verify_tsl15.R: verify the theory layer on the real TSL15 design
# =============================================================================
#
# Purpose : Re-run the Section 4 identities on the actual K = 11 registry design
#           rather than a constructed one, at the REML plug-in tau^2. Five
#           checks: the exact mixture representation against the matrix DER for
#           every registry estimand across the rho grid; the R(c) bounds; the
#           reparameterization invariance of a fixed estimand under the
#           cell-means-to-reference-cell recoding; the prior-negligibility
#           remark of condition (M3) (replacing the flat prior with N(0, 10^2)
#           moves every registry DER by at most 1.5e-4 in relative terms); and
#           V-1, the coefficient count of the registry model.
#
#           This is the script that produces the theorem-layer columns the
#           applied audit reports alongside the empirical ones in Table 7.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 4 and Section 7; Supplement S-A and S-G.
# Reads   : data/tsl15_analytic.rds (build it first with
#           code/04_application/app_00_build_data.R)
# Writes  : output/tables/p1_tsl15_theorem_ders.csv  (estimand x rho table)
#           output/tables/p1_tsl15_verification.csv  (the five checks)
# Run     : Rscript code/01_theory/thy_02_verify_tsl15.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

suppressPackageStartupMessages({ library(metafor) })
set.seed(1)

d <- as.data.frame(readRDS(PC_data("tsl15_analytic.rds")))
stopifnot(nrow(d) == 1198, length(unique(d$studyid)) == 117)

## registry model design (cell means + 5 moderators)
X <- model.matrix(~ 0 + dv_cat + postwks_c + postwks_long + percoll_c +
                    permale_c + attrition_c, data = d)
colnames(X) <- sub("^dv_cat", "", colnames(X))
K <- ncol(X); J <- length(unique(d$studyid))
cat("V-1: registry model K =", K, "columns:\n  ",
    paste(colnames(X), collapse = " | "), "\n\n")

## CE REML fit for tau2 plug-in (working model of the CE frame)
fit <- rma.mv(es ~ 0 + dv_cat + postwks_c + postwks_long + percoll_c +
                permale_c + attrition_c,
              V = V, random = ~ 1 | studyid, data = d, method = "REML",
              sparse = TRUE)
tau2 <- fit$sigma2
cat("CE REML tau2 =", round(tau2, 5), "(tau =", round(sqrt(tau2), 4), ")\n")

## per-study objects
sid <- as.character(d$studyid); uid <- unique(sid)
sbar2 <- tapply(d$V, sid, mean)[uid]
n_j   <- tapply(d$V, sid, length)[uid]
a_j   <- n_j / sbar2
B_j   <- tau2 / (tau2 + sbar2 / n_j)
cat("B_j: min", round(min(B_j), 3), "median", round(median(B_j), 3),
    "max", round(max(B_j), 3), "| n_j: 1..", max(n_j), "\n\n")

theory_objects <- function(rho) {
  S <- Hbb <- Mc <- Mm <- matrix(0, K, K)
  parts <- vector("list", length(uid))
  for (jj in seq_along(uid)) {
    rows <- which(sid == uid[jj]); n <- length(rows)
    Xj <- X[rows, , drop = FALSE]
    xb <- colMeans(Xj); Xc <- sweep(Xj, 2, xb)
    Wj <- crossprod(Xc) / sbar2[jj]
    DEFFj <- 1 + (n - 1) * rho
    S   <- S   + Wj + a_j[jj] * (1 - B_j[jj]) * tcrossprod(xb)
    Hbb <- Hbb + Wj + a_j[jj] * tcrossprod(xb)
    Mc  <- Mc  + (1 - rho) * Wj +
           DEFFj * (1 - B_j[jj])^2 * a_j[jj] * tcrossprod(xb)
    Mm  <- Mm  + (1 - rho) * Wj + a_j[jj] * (1 - B_j[jj]) *
           ((1 - B_j[jj]) * DEFFj + B_j[jj]) * tcrossprod(xb)
    parts[[jj]] <- list(xb = xb, W = Wj, DEFF = DEFFj)
  }
  list(S = S, Hbb = Hbb, Mc = Mc, Mm = Mm, parts = parts)
}

DERf <- function(c_, S, M) { u <- solve(S, c_); drop(crossprod(u, M %*% u) / crossprod(c_, u)) }
Rcf  <- function(c_, S, H) 1 - drop(crossprod(c_, solve(H, c_)) / crossprod(c_, solve(S, c_)))
mixf <- function(c_, obj, rho) {
  u <- solve(obj$S, c_); qW <- 0; qBb <- 0; qBm <- 0
  for (jj in seq_along(obj$parts)) {
    p <- obj$parts[[jj]]; proj <- drop(crossprod(p$xb, u))^2
    qW  <- qW  + drop(crossprod(u, p$W %*% u))
    qBb <- qBb + (1 - B_j[jj]) * a_j[jj] * proj
    qBm <- qBm + p$DEFF * (1 - B_j[jj])^2 * a_j[jj] * proj
  }
  wB <- qBb / (qW + qBb)
  list(der = (1 - rho) * (1 - wB) + ifelse(qBb > 0, qBm / qBb, 0) * wB, wB = wB)
}

## registry estimands
cells <- c("Frequency of use", "Frequency of heavy use", "Quantity of use",
           "Peak consumption", "Blood alcohol concentration", "Combined measures")
stopifnot(all(cells %in% colnames(X)))
ests <- list()
for (k in seq_len(K)) { e <- rep(0, K); e[k] <- 1
  ests[[paste0("E", sprintf("%02d", k), ":", colnames(X)[k])]] <- e }
mk <- function(plus, minus = NULL, w = 1) {
  c_ <- rep(0, K); c_[match(plus, colnames(X))] <- w
  if (!is.null(minus)) c_[match(minus, colnames(X))] <- -w; c_ }
ests[["C1:heavy-minus-freq"]]  <- mk("Frequency of heavy use", "Frequency of use")
ests[["C2:grand-outcome-mean"]] <- { c_ <- rep(0, K); c_[match(cells, colnames(X))] <- 1/6; c_ }
ests[["C3:quantity-minus-BAC"]] <- mk("Quantity of use", "Blood alcohol concentration")

rho_grid <- c(0, 0.3, 0.6, 0.8)
tab <- list(); mixdev <- bndv <- numeric(0)
for (rho in rho_grid) {
  ob <- theory_objects(rho)
  for (nm in names(ests)) {
    c_ <- ests[[nm]]
    der_c <- DERf(c_, ob$S, ob$Mc); der_m <- DERf(c_, ob$S, ob$Mm)
    mx <- mixf(c_, ob, rho); r <- Rcf(c_, ob$S, ob$Hbb)
    mixdev <- c(mixdev, abs(mx$der - der_c) / der_c)
    bndv   <- c(bndv, max(-r, r - max(B_j)))
    tab[[length(tab) + 1]] <- data.frame(
      estimand = nm, rho = rho, DER_cond = der_c, DER_marg = der_m,
      R_c = r, omega_B = mx$wB)
  }
}
tab <- do.call(rbind, tab)

## reparameterization invariance on the real design: reference-cell recoding
Xr <- model.matrix(~ dv_cat + postwks_c + postwks_long + percoll_c +
                     permale_c + attrition_c, data = d)   # intercept + 5 dummies
Amap <- solve(crossprod(X), crossprod(X, Xr))   # X %*% Amap == Xr (exact linear map)
stopifnot(max(abs(X %*% Amap - Xr)) < 1e-8)
ob6 <- theory_objects(0.6)
S_r  <- t(Amap) %*% ob6$S  %*% Amap
Mc_r <- t(Amap) %*% ob6$Mc %*% Amap
inv_dev <- sapply(list(ests[["C1:heavy-minus-freq"]], ests[["C2:grand-outcome-mean"]]),
  function(c_) {
    d_ <- drop(t(Amap) %*% c_)            # same estimand in recoded frame
    abs(DERf(d_, S_r, Mc_r) - DERf(c_, ob6$S, ob6$Mc)) / DERf(c_, ob6$S, ob6$Mc) })

## prior-negligibility remark: beta ~ N(0, 10^2) adds 1/100 to S diagonal
Sp <- ob6$S + diag(1 / 100, K)
prior_shift <- max(sapply(ests, function(c_)
  abs(DERf(c_, Sp, ob6$Mc) - DERf(c_, ob6$S, ob6$Mc)) / DERf(c_, ob6$S, ob6$Mc)))

## verdicts
checks <- data.frame(
  check = c("B1 mixture==matrix DER, all estimands x rho (max rel dev)",
            "B2 R(c) bounds violation (max)",
            "B3 recoding invariance C1/C2 at rho=.6 (max rel dev)",
            "B4 prior-negligibility: max DER shift from N(0,100) prior",
            "B5 V-1 coefficient count == 11"),
  stat = c(max(mixdev), max(bndv), max(inv_dev), prior_shift, K),
  tol  = c(1e-10, 1e-12, 1e-10, 1e-3, 11),
  pass = c(max(mixdev) < 1e-10, max(bndv) < 1e-12, max(inv_dev) < 1e-10,
           prior_shift < 1e-3, K == 11))
print(checks, row.names = FALSE)

OUTD <- PC_out("tables", "p1_tsl15_theorem_ders.csv")
OUTC <- PC_out("tables", "p1_tsl15_verification.csv")
write.csv(tab, OUTD, row.names = FALSE)
write.csv(checks, OUTC, row.names = FALSE)
cat("\nWritten:", OUTD, "\n        ", OUTC, "\n")
cat("\n--- theorem-level DERs at rho = 0.6 (conditional | marginal | R | wB) ---\n")
print(subset(tab, rho == 0.6)[, -2], row.names = FALSE, digits = 3)
if (!all(checks$pass)) quit(status = 1)
