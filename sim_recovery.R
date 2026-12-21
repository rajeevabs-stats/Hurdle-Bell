# Parameter recovery for hurdle Bell regression, with explicit acceptance rule.
suppressMessages(library(parallel))
source("lib.R")

Designs <- list(
  A = list(g = c(0.5, -0.5, 0.8),  b = c(-1.0, 0.5, -0.5)),  # original (zero-deflated, underdispersed positives)
  B = list(g = c(-0.5, -0.5, 0.8), b = c(-1.0, 0.5, -0.5)),  # original, more zeros
  C = list(g = c(0.6, -0.5, 0.8),  b = c(0.1, 0.3, -0.3)),   # new: excess zeros + overdispersed positives
  D = list(g = c(-0.6, -0.5, 0.8), b = c(0.1, 0.3, -0.3))    # new: heavier excess zeros
)
Ns <- c(100, 300, 500, 1000)
R <- 1000

# Acceptance rule (stated in the paper):
#  (a) logistic IRLS converged and max|gamma_hat| < 15 (no separation),
#  (b) BFGS convergence code 0 and score norm < 1e-4,
#  (c) observed information of beta block positive definite,
#  (d) design of {i: y_i >= 2} has full column rank (sufficient existence condition, Theorem 1).
#  Failed samples are recorded and NOT replaced.
OneRep <- function(seed, D, n) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5); X <- cbind(1, x1, x2)
  Pi <- plogis(drop(X %*% D$g)); Eta <- drop(X %*% D$b)
  Y <- rhurdlebell(Pi, Eta)
  Pos <- Y > 0
  Fail <- c(sep = 0, opt = 0, info = 0, exist = 0)
  if (qr(X[Y >= 2, , drop = FALSE])$rank < 3) { Fail["exist"] <- 1; return(list(ok = FALSE, Fail = Fail)) }
  f <- tryCatch(FitHurdleBell(Y, X), error = function(e) NULL)
  if (is.null(f)) { Fail["opt"] <- 1; return(list(ok = FALSE, Fail = Fail)) }
  if (max(abs(f$gamma)) >= 15) Fail["sep"] <- 1
  if (!f$converged || f$gradnorm > 1e-4) Fail["opt"] <- 1
  if (any(!is.finite(f$vcov_beta)) || any(eigen(f$vcov_beta, only.values = TRUE)$values <= 0)) Fail["info"] <- 1
  if (any(Fail > 0)) return(list(ok = FALSE, Fail = Fail))
  est <- c(f$gamma, f$beta); se <- c(sqrt(diag(f$vcov_gamma)), sqrt(diag(f$vcov_beta)))
  list(ok = TRUE, est = est, se = se, Fail = Fail, zeros = mean(!Pos),
       parentzero = mean(exp(-expm1(exp(Eta)))), od = mean(exp(Eta[Pos]) > 0.7637))
}

Results <- list()
for (dn in names(Designs)) for (n in Ns) {
  D <- Designs[[dn]]; True <- c(D$g, D$b)
  Out <- mclapply(1:R, function(r) OneRep(1e6 * match(dn, names(Designs)) + 1e4 * n / 100 + r, D, n), mc.cores = NC)
  Ok <- sapply(Out, `[[`, "ok")
  Fails <- rowSums(sapply(Out, `[[`, "Fail"))
  E <- t(sapply(Out[Ok], `[[`, "est")); S <- t(sapply(Out[Ok], `[[`, "se"))
  Bias <- colMeans(E) - True; MSE <- colMeans(sweep(E, 2, True)^2)
  Cov <- colMeans(abs(sweep(E, 2, True)) / S <= qnorm(0.975))
  Results[[paste(dn, n)]] <- list(design = dn, n = n, accepted = sum(Ok), fails = Fails,
    tab = data.frame(par = c("g0", "g1", "g2", "b0", "b1", "b2"), true = True, bias = Bias, mse = MSE, cov = Cov),
    zeros = mean(sapply(Out, function(o) if (o$ok) o$zeros else NA), na.rm = TRUE),
    parentzero = mean(sapply(Out, function(o) if (o$ok) o$parentzero else NA), na.rm = TRUE),
    od = mean(sapply(Out, function(o) if (o$ok) o$od else NA), na.rm = TRUE))
  cat(dn, n, "accepted", sum(Ok), "fails", Fails, "\n")
}
saveRDS(Results, "sim_recovery.rds")
for (k in names(Results)) {
  r <- Results[[k]]
  cat(sprintf("\n== Design %s, n=%d: accepted %d/%d | zeros %.1f%% | Bell-parent zeros %.1f%% | overdispersed positives %.1f%%\n",
              r$design, r$n, r$accepted, R, 100 * r$zeros, 100 * r$parentzero, 100 * r$od))
  print(r$tab, digits = 3, row.names = FALSE)
}
