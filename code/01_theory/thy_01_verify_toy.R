# =============================================================================
# thy_01_verify_toy.R: verify Theorems 1-3 and Corollary 1 on constructed truth
# =============================================================================
#
# Purpose : Check every displayed identity of Section 4 against brute-force
#           linear algebra and Monte Carlo on a constructed CE design where the
#           truth is known by construction. Eighteen checks: the bread and the
#           two meats against direct X'Sw^-1(.)Sw^-1 X computation; the exact
#           mixture representation of Theorem 2 against the matrix DER; the
#           special directions (between: DEFF(1-B); within: 1-rho under the
#           representer condition); the R(c) bounds; conservation and the
#           rho = 0 boundary of Corollary 1; the random-effect ratio
#           B_j DEFF_j and its finite-J factor kappa_j(J) against a
#           brute-forced joint (K+J)-dimensional sandwich; reparameterization
#           invariance; and the two-parameter CHE substitution.
#
#           Pure algebra and simulation -- no data, no Stan, no bayesRVE. Runs
#           in seconds on Track T, and is the cheapest way to confirm that the
#           theory layer of the paper is internally sound.
#
# Paper   : Lee, J. (2026). Which Coefficients Need Correction?
#           Design-Effect-Ratio Diagnostics and Selective Calibration for
#           Bayesian Meta-Analysis With Dependent Effect Sizes. arXiv preprint.
#           Section 4; Supplement S-A (proofs) and S-G (verification ledger).
# Reads   : nothing
# Writes  : output/tables/theory_toy_verification.csv (one row per check)
# Run     : Rscript code/01_theory/thy_01_verify_toy.R
# Author  : JoonHo Lee (jlee296@ua.edu)
# License : MIT
# =============================================================================

if (!exists("PC_out")) source(file.path(
  tryCatch(here::here(), error = function(e) getwd()), "code", "00_setup.R"))

OUT <- PC_out("tables", "theory_toy_verification.csv")

set.seed(20260703)
checks <- list()
add <- function(name, value, tol, note = "") {
  pass <- is.finite(value) && value < tol
  checks[[length(checks) + 1]] <<- data.frame(check = name, stat = value,
                                              tol = tol, pass = pass, note = note)
  cat(sprintf("%-58s %10.3e  tol %.0e  %s\n", name, value, tol,
              ifelse(pass, "PASS", "FAIL")))
}

Cmat <- function(n, rho) (1 - rho) * diag(n) + rho * matrix(1, n, n)

make_toy <- function(J, n_j, sbar2, tau2, rho, balanced_x = FALSE) {
  X <- vector("list", J)
  for (j in seq_len(J)) {
    n <- n_j[j]
    x2 <- rnorm(1)                       # study-level covariate (constant in j)
    x3 <- scale(rnorm(n), TRUE, FALSE)   # pure within-study (mean 0 exactly)
    x4 <- rnorm(n)                       # mixed covariate
    X[[j]] <- cbind(int = 1, bt = x2, wi = as.numeric(x3), mx = x4)
  }
  list(J = J, n_j = n_j, sbar2 = sbar2, tau2 = tau2, rho = rho, X = X, K = 4)
}

# --- closed-form objects ----------------------------------------------------
theory_objects <- function(tw) {
  with(tw, {
    K <- ncol(X[[1]])
    S <- Hbb <- Mc <- Mm <- matrix(0, K, K)
    a <- n_j / sbar2; B <- tau2 / (tau2 + sbar2 / n_j)
    DEFF <- 1 + (n_j - 1) * rho
    parts <- vector("list", J)
    for (j in seq_len(J)) {
      Xj <- X[[j]]; n <- n_j[j]
      xb <- colMeans(Xj); Xc <- sweep(Xj, 2, xb)
      Wj <- crossprod(Xc) / sbar2[j]
      S    <- S    + Wj + a[j] * (1 - B[j]) * tcrossprod(xb)
      Hbb  <- Hbb  + Wj + a[j] * tcrossprod(xb)
      Mc   <- Mc   + (1 - rho) * Wj +
              DEFF[j] * (1 - B[j])^2 * a[j] * tcrossprod(xb)
      Mm   <- Mm   + (1 - rho) * Wj +
              a[j] * (1 - B[j]) * ((1 - B[j]) * DEFF[j] + B[j]) * tcrossprod(xb)
      parts[[j]] <- list(xb = xb, W = Wj)
    }
    list(S = S, Hbb = Hbb, Mc = Mc, Mm = Mm, a = a, B = B, DEFF = DEFF,
         parts = parts)
  })
}

# --- brute-force objects (working-covariance algebra) ------------------------
brute_objects <- function(tw) {
  with(tw, {
    K <- ncol(X[[1]])
    S <- Mc <- Mm <- matrix(0, K, K)
    for (j in seq_len(J)) {
      n <- n_j[j]; Xj <- X[[j]]
      Sw  <- sbar2[j] * diag(n) + tau2 * matrix(1, n, n)   # working marginal
      Swi <- solve(Sw)
      Tr  <- sbar2[j] * Cmat(n, rho)                        # true eps cov
      S  <- S  + t(Xj) %*% Swi %*% Xj
      Mc <- Mc + t(Xj) %*% Swi %*% Tr %*% Swi %*% Xj
      Mm <- Mm + t(Xj) %*% Swi %*% (Tr + tau2 * matrix(1, n, n)) %*% Swi %*% Xj
    }
    list(S = S, Mc = Mc, Mm = Mm)
  })
}

relF <- function(A, B) norm(A - B, "F") / max(norm(B, "F"), 1e-300)

DER <- function(c_, S, M) {
  u <- solve(S, c_)
  drop(crossprod(u, M %*% u) / crossprod(c_, u))
}
Rc <- function(c_, S, Hbb)
  1 - drop(crossprod(c_, solve(Hbb, c_)) / crossprod(c_, solve(S, c_)))
mixture_DER <- function(c_, obj, rho) {
  u <- solve(obj$S, c_)
  qW <- 0; qB_bread <- 0; qB_meat <- 0
  for (j in seq_along(obj$parts)) {
    p <- obj$parts[[j]]
    qW <- qW + drop(crossprod(u, p$W %*% u))
    proj <- drop(crossprod(p$xb, u))^2
    qB_bread <- qB_bread + (1 - obj$B[j]) * obj$a[j] * proj
    qB_meat  <- qB_meat  + obj$DEFF[j] * (1 - obj$B[j])^2 * obj$a[j] * proj
  }
  den <- qW + qB_bread
  wB  <- qB_bread / den
  (1 - rho) * (1 - wB) + ifelse(qB_bread > 0, qB_meat / qB_bread, 0) * wB
}

## ===========================================================================
## A1. Unbalanced toy: exact matrix identities
## ===========================================================================
cat("=== A1: exact identities, unbalanced toy (J=12, K=4) ===\n")
tw <- make_toy(J = 12, n_j = sample(3:8, 12, TRUE),
               sbar2 = runif(12, .04, .12), tau2 = 0.04, rho = 0.5)
th <- theory_objects(tw); br <- brute_objects(tw)
add("A1 bread S: theory vs brute",        relF(th$S,  br$S),  1e-10)
add("A1 meat Mcond: theory vs brute",     relF(th$Mc, br$Mc), 1e-10)
add("A1 meat Mmarg: theory vs brute",     relF(th$Mm, br$Mm), 1e-10)

## A2. Mixture formula == matrix DER, 50 random contrasts; R(c) bounds; invariance
cat("\n=== A2: T-2 contrast objects ===\n")
devs <- inv <- bnd <- numeric(0)
A <- matrix(rnorm(16), 4, 4); while (abs(det(A)) < 1e-3) A <- matrix(rnorm(16), 4, 4)
# beta = A alpha: scores transform by A', so precision/meat gain t(A) ... A
S_a  <- t(A) %*% th$S  %*% A               # alpha-frame bread (precision)
Mc_a <- t(A) %*% th$Mc %*% A               # alpha-frame meat
for (i in 1:50) {
  c_ <- rnorm(4)
  devs <- c(devs, abs(mixture_DER(c_, th, tw$rho) - DER(c_, th$S, th$Mc)) /
                    DER(c_, th$S, th$Mc))
  d_ <- t(A) %*% c_                          # same estimand in alpha frame
  inv <- c(inv, abs(DER(d_, S_a, Mc_a) - DER(c_, th$S, th$Mc)) / DER(c_, th$S, th$Mc))
  r <- Rc(c_, th$S, th$Hbb)
  bnd <- c(bnd, max(-r, r - max(th$B)))      # negative part & excess over Bmax
}
add("A2 mixture formula == matrix DER (max rel dev, 50 c)", max(devs), 1e-10)
add("A2 reparameterization invariance (max rel dev)",       max(inv),  1e-10)
add("A2 R(c) bounds violation (max of -R, R-Bmax)",         max(bnd),  1e-12,
    "0 <= R(c) <= max_j B_j")

## A3. Special directions on a balanced toy (common n, sbar2)
cat("\n=== A3: special directions, balanced toy ===\n")
J <- 20; n <- 5
twb <- make_toy(J, rep(n, J), rep(0.08, J), tau2 = 0.05, rho = 0.4)
thb <- theory_objects(twb)
B <- thb$B[1]; DEFFb <- thb$DEFF[1]
e_int <- c(1, 0, 0, 0)
# between-direction reference on intercept-only sub-model:
S1  <- sum(thb$a * (1 - thb$B))
Mc1 <- sum(thb$DEFF * (1 - thb$B)^2 * thb$a)
add("A3 intercept-only DER_mu == DEFF(1-B)",
    abs(Mc1 / S1 - DEFFb * (1 - B)) / (DEFFb * (1 - B)), 1e-12)
Mm1 <- sum(thb$a * (1 - thb$B) * ((1 - thb$B) * thb$DEFF + thb$B))
add("A3 marginal DER_mu == B + DEFF(1-B)",
    abs(Mm1 / S1 - (B + DEFFb * (1 - B))) / (B + DEFFb * (1 - B)), 1e-12)
# pure within-study direction: exact under the representer condition
# xbar_j' S^-1 c = 0 for all j.  Canonical instance: K=2 {intercept, within}
# model, where S is exactly block-diagonal (xbar_wi = 0 kills all coupling).
tw2 <- twb; tw2$X <- lapply(twb$X, function(x) x[, c(1, 3)]); tw2$K <- 2
th2 <- theory_objects(tw2)
e2 <- c(0, 1)
add("A3 pure-within DER == 1 - rho (representer condition holds)",
    abs(DER(e2, th2$S, th2$Mc) - (1 - twb$rho)) / (1 - twb$rho), 1e-12,
    "exact iff xbar_j' S^-1 c = 0 for all j; directional refinement (not DEFF)")
# and in the K=4 model, e_wi violates the representer condition (x3-x4 within-
# study correlation couples coordinates) -> DER differs from 1-rho but the
# mixture formula remains exact:
e_wi <- c(0, 0, 1, 0)
add("A3 K=4 e_wi: mixture formula still exact (rel dev)",
    abs(mixture_DER(e_wi, thb, twb$rho) - DER(e_wi, thb$S, thb$Mc)) /
      DER(e_wi, thb$S, thb$Mc), 1e-12,
    "general contrasts: use the mixture/matrix form, not 1-rho")
# conservation, intercept-only balanced: DER_mu + DER_theta^cond = DEFF
DER_theta_cond <- B * DEFFb
add("A3 conservation DER_mu + DER_theta == DEFF",
    abs(Mc1 / S1 + DER_theta_cond - DEFFb) / DEFFb, 1e-12)
# boundary rho = 0
twb0 <- twb; twb0$rho <- 0; thb0 <- theory_objects(twb0)
S10  <- sum(thb0$a * (1 - thb0$B)); Mc10 <- sum(thb0$a * (1 - thb0$B)^2)
add("A3 boundary rho=0: DER_mu == 1-B",
    abs(Mc10 / S10 - (1 - B)) / (1 - B), 1e-12)

## A4. Monte-Carlo: population covariances (marginal & conditional)
cat("\n=== A4: Monte-Carlo population check (R = 6000) ===\n")
mc_cov <- function(tw, R, conditional = FALSE) {
  th <- theory_objects(tw); K <- 4
  Swi <- lapply(seq_len(tw$J), function(j)
    solve(tw$sbar2[j] * diag(tw$n_j[j]) + tw$tau2 * matrix(1, tw$n_j[j], tw$n_j[j])))
  Ts <- matrix(0, R, K)
  for (r in seq_len(R)) {
    t_ <- numeric(K)
    for (j in seq_len(tw$J)) {
      n <- tw$n_j[j]
      L <- chol(tw$sbar2[j] * Cmat(n, tw$rho))
      eps <- drop(crossprod(L, rnorm(n)))
      rj  <- eps + if (conditional) 0 else rnorm(1, 0, sqrt(tw$tau2))
      t_  <- t_ + drop(t(tw$X[[j]]) %*% Swi[[j]] %*% rj)
    }
    Ts[r, ] <- t_
  }
  cov(Ts)
}
Mm_mc <- mc_cov(tw, 6000, conditional = FALSE)
Mc_mc <- mc_cov(tw, 6000, conditional = TRUE)
add("A4 MC score cov vs Mmarg (rel Frobenius)", relF(Mm_mc, th$Mm), 0.08,
    "MC error ~ O(1/sqrt(6000))")
add("A4 MC conditional score cov vs Mcond",     relF(Mc_mc, th$Mc), 0.08)

## A5. Joint-system block identity + theta-DER with kappa (balanced, brute force)
cat("\n=== A5: joint (beta,theta) system ===\n")
joint_objects <- function(tw) {
  with(tw, {
    K <- ncol(X[[1]]); P <- K + J
    H <- M <- matrix(0, P, P)
    for (j in seq_len(J)) {
      n <- n_j[j]; Xj <- X[[j]]; one <- rep(1, n)
      iS <- diag(n) / sbar2[j]
      Zx <- seq_len(K); Zt <- K + j
      H[Zx, Zx] <- H[Zx, Zx] + t(Xj) %*% iS %*% Xj
      H[Zx, Zt] <- H[Zx, Zt] + t(Xj) %*% iS %*% one
      H[Zt, Zx] <- t(H[Zx, Zt])
      H[Zt, Zt] <- drop(t(one) %*% iS %*% one) + 1 / tau2   # + prior precision
      Tr <- sbar2[j] * Cmat(n, rho)
      M[Zx, Zx] <- M[Zx, Zx] + t(Xj) %*% iS %*% Tr %*% iS %*% Xj
      M[Zx, Zt] <- M[Zx, Zt] + t(Xj) %*% iS %*% Tr %*% iS %*% one
      M[Zt, Zx] <- t(M[Zx, Zt])
      M[Zt, Zt] <- drop(t(one) %*% iS %*% Tr %*% iS %*% one)
    }
    list(H = H, M = M)
  })
}
jo <- joint_objects(tw)
Vj <- solve(jo$H, jo$M) %*% solve(jo$H)
add("A5 joint-sandwich beta-block == profiled S^-1 Mc S^-1",
    relF(Vj[1:4, 1:4], solve(th$S, th$Mc) %*% solve(th$S)), 1e-10,
    "block-inverse identity")
# theta-DER, balanced intercept-only toy, flat prior on mu -> survey Thm 2 kappa
twk <- make_toy(J = 15, n_j = rep(4, 15), sbar2 = rep(0.06, 15),
                tau2 = 0.03, rho = 0.6)
twk$X <- lapply(twk$X, function(x) x[, 1, drop = FALSE]); twk$K <- 1
jok <- joint_objects(twk)
Vk  <- solve(jok$H, jok$M) %*% solve(jok$H)
Hik <- solve(jok$H)
Bk <- 0.03 / (0.03 + 0.06 / 4); DEFFk <- 1 + 3 * 0.6; Jk <- 15
kap <- 1 - 1 / (Jk * (1 - Bk) + Bk)
der_theta_bf <- diag(Vk)[2:(Jk + 1)] / diag(Hik)[2:(Jk + 1)]
add("A5 theta-DER brute force == B*DEFF*kappa(J) (max rel dev)",
    max(abs(der_theta_bf - Bk * DEFFk * kap) / (Bk * DEFFk * kap)), 1e-10,
    "survey Thm 2 imported form")

## A6. T-3 demo: CHE == CE after substitution sbar2 -> sbar2 + omega2
cat("\n=== A6: T-3 CHE substitution demo ===\n")
omega2 <- 0.02
twc <- tw; twc$sbar2 <- tw$sbar2 + omega2          # CE frame with substitution
thc <- theory_objects(twc)
# direct CHE brute force: working Sw = (sbar2+omega2) I + tau2 11'; true eps cov
# (conditional on theta): sbar2*C(rho) + omega2*I  -> equals substituted-CE with
# equicorrelation rho_che where (1-rho_che)(sbar2+omega2) = (1-rho)sbar2 + omega2
brC <- with(twc, {
  K <- 4; S <- Mc <- matrix(0, K, K)
  for (j in seq_len(J)) {
    n <- n_j[j]; Xj <- X[[j]]
    Sw <- (tw$sbar2[j] + omega2) * diag(n) + tau2 * matrix(1, n, n)
    Swi <- solve(Sw)
    Tr <- tw$sbar2[j] * Cmat(n, tw$rho) + omega2 * diag(n)
    S <- S + t(Xj) %*% Swi %*% Xj
    Mc <- Mc + t(Xj) %*% Swi %*% Tr %*% Swi %*% Xj
  }
  list(S = S, Mc = Mc)
})
add("A6 CHE bread == substituted-CE bread", relF(brC$S, thc$S), 1e-10)
rho_che_j <- (tw$rho * tw$sbar2) / (tw$sbar2 + omega2)  # effective equicorr
thc2 <- thc
Mc2 <- matrix(0, 4, 4)
for (j in seq_len(tw$J)) {
  p <- thc$parts[[j]]
  DEFFc <- 1 + (tw$n_j[j] - 1) * rho_che_j[j]
  Mc2 <- Mc2 + (1 - rho_che_j[j]) * p$W +
    DEFFc * (1 - thc$B[j])^2 * thc$a[j] * tcrossprod(p$xb)
}
add("A6 CHE meat == substituted-CE meat with rho_che_j",
    relF(brC$Mc, Mc2), 1e-10, "rho_che = rho*sbar2/(sbar2+omega2)")

## --------------------------------------------------------------------------
res <- do.call(rbind, checks)
write.csv(res, OUT, row.names = FALSE)
cat("\n=== SUMMARY:", sum(res$pass), "/", nrow(res), "checks pass ===\n")
cat("Written:", OUT, "\n")
if (!all(res$pass)) quit(status = 1)
