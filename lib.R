# Number of cores for parallel::mclapply. Windows does not support mc.cores > 1,
# so the scripts run serially there; results are identical because every replicate sets its own seed.
NC <- if (.Platform$OS.type == "windows") 1L else 2L

# Hurdle Bell / Bell / ZIB fitting library (log-likelihoods with all constants)

LogBellNumbers <- function(MaxY) {
  # log B_0..B_MaxY via Bell triangle in log space
  LB <- numeric(MaxY + 1); LB[1] <- 0
  if (MaxY == 0) return(LB)
  Row <- 0  # log of row of Bell triangle, starts with B0
  for (J in 1:MaxY) {
    New <- numeric(J + 1)
    New[1] <- Row[length(Row)]
    for (K in seq_len(J)) {
      A <- New[K]; B <- Row[K]
      M <- max(A, B); New[K + 1] <- M + log(exp(A - M) + exp(B - M))
    }
    Row <- New
    LB[J + 1] <- Row[1]
  }
  LB
}
LBcache <- LogBellNumbers(400)
LogBell <- function(Y) LBcache[Y + 1]

# Bell log pmf with theta = exp(eta)
dbell_log <- function(Y, Eta) LogBell(Y) - lfactorial(Y) + Y * Eta - expm1(exp(Eta))
# log P(Y>0) for Bell
logC <- function(Eta) log(-expm1(-expm1(exp(Eta))))

# ---- zero-truncated Bell regression (positive part) ----
FitZTB <- function(Y, Z, Start = NULL) {
  stopifnot(all(Y > 0))
  NegLL <- function(B) {
    Eta <- drop(Z %*% B); if (max(Eta) > 6) return(1e10)
    -sum(dbell_log(Y, Eta) - logC(Eta))
  }
  Grad <- function(B) {
    Eta <- drop(Z %*% B); Th <- exp(Eta)
    P0 <- exp(-expm1(Th)); C <- 1 - P0
    Mu <- Th * exp(Th) / C
    -drop(crossprod(Z, Y - Mu))
  }
  if (is.null(Start)) {
    # intercept-only MLE solves truncated mean = ybar; slopes start at zero
    Start <- numeric(ncol(Z))
    Start[1] <- log(uniroot(function(T) T * exp(T) / (-expm1(-expm1(T))) - mean(Y), c(1e-8, 6), tol = 1e-12)$root)
  }
  Fit <- optim(Start, NegLL, Grad, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
  B <- Fit$par
  # Newton-Raphson polishing with the closed-form Hessian (24) and step halving
  for (It in 1:50) {
    Eta <- drop(Z %*% B); Th <- exp(Eta); P0 <- exp(-expm1(Th)); C <- 1 - P0
    W <- Th * exp(Th) * (1 + Th) / C - Th^2 * exp(2 * Th) * P0 / C^2
    G <- -Grad(B); Step <- tryCatch(solve(crossprod(Z * W, Z), G), error = function(e) NULL)
    if (is.null(Step) || sqrt(sum(G^2)) < 1e-10) break
    Old <- NegLL(B); S <- 1
    while (NegLL(B + S * Step) > Old + 1e-12 && S > 1e-8) S <- S / 2
    B <- B + S * Step
    if (max(abs(S * Step)) < 1e-12) break
  }
  Fit$value <- NegLL(B)
  Eta <- drop(Z %*% B); Th <- exp(Eta)
  P0 <- exp(-expm1(Th)); C <- 1 - P0
  W <- Th * exp(Th) * (1 + Th) / C - Th^2 * exp(2 * Th) * P0 / C^2
  Info <- crossprod(Z * W, Z)
  list(coef = B, vcov = solve(Info), logLik = -Fit$value, convergence = Fit$convergence,
       gradnorm = sqrt(sum(Grad(B)^2)), theta = Th)
}

# ---- hurdle Bell regression ----
FitHurdleBell <- function(Y, X, Z = X) {
  Pos <- Y > 0
  Logit <- glm.fit(X, as.numeric(Pos), family = binomial())
  ZTB <- FitZTB(Y[Pos], Z[Pos, , drop = FALSE])
  Pi <- Logit$fitted.values
  LLbin <- sum(dbinom(as.numeric(Pos), 1, Pi, log = TRUE))
  EtaAll <- drop(Z %*% ZTB$coef)
  Vg <- summary.glm(structure(Logit, class = c("glm", "lm")))$cov.unscaled
  list(gamma = Logit$coefficients, beta = ZTB$coef, vcov_gamma = Vg, vcov_beta = ZTB$vcov,
       logLik = LLbin + ZTB$logLik, npar = ncol(X) + ncol(Z), pi = Pi, eta = EtaAll,
       converged = Logit$converged && ZTB$convergence == 0, gradnorm = ZTB$gradnorm)
}
# pointwise log-lik and cdf for hurdle Bell given pi, eta
HB_logp <- function(Y, Pi, Eta) ifelse(Y == 0, log1p(-Pi), log(Pi) + dbell_log(Y, Eta) - logC(Eta))
HB_cdf <- function(Y, Pi, Eta) {
  # P(Y <= y)
  sapply(seq_along(Y), function(i) {
    if (Y[i] < 0) return(0)
    if (Y[i] == 0) return(1 - Pi[i])
    K <- 1:Y[i]
    (1 - Pi[i]) + Pi[i] * sum(exp(dbell_log(K, Eta[i]) - logC(Eta[i])))
  })
}
# random draws
rztbell <- function(N, Eta, Max = 80) {
  K <- 1:Max
  vapply(seq_len(N), function(i) {
    P <- exp(dbell_log(K, Eta[i]) - logC(Eta[i]))
    sample.int(Max, 1, prob = P)
  }, numeric(1))
}
rhurdlebell <- function(Pi, Eta) {
  N <- length(Pi); Y <- numeric(N); Pos <- runif(N) < Pi
  if (any(Pos)) Y[Pos] <- rztbell(sum(Pos), Eta[Pos])
  Y
}

# ---- plain Bell regression ----
FitBell <- function(Y, Z) {
  NegLL <- function(B) { Eta <- drop(Z %*% B); if (max(Eta) > 6) return(1e10); -sum(dbell_log(Y, Eta)) }
  Grad <- function(B) { Eta <- drop(Z %*% B); Th <- exp(Eta); -drop(crossprod(Z, Y - Th * exp(Th))) }
  S <- numeric(ncol(Z)); S[1] <- log(0.75)
  F <- optim(S, NegLL, Grad, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
  Eta <- drop(Z %*% F$par)
  list(coef = F$par, logLik = -F$value, npar = ncol(Z), eta = Eta, convergence = F$convergence)
}

# ---- zero-inflated Bell (Lemonte et al. 2020): P(0)=w+(1-w)Bell0, logit(w)=X'g ----
FitZIB <- function(Y, X, Z = X) {
  P <- ncol(Z); Q <- ncol(X)
  NegLL <- function(Par) {
    B <- Par[1:P]; G <- Par[P + 1:Q]
    Eta <- drop(Z %*% B); if (max(Eta) > 6) return(1e10)
    W <- plogis(drop(X %*% G))
    L0 <- log(W + (1 - W) * exp(-expm1(exp(Eta))))
    -sum(ifelse(Y == 0, L0, log1p(-W) + dbell_log(Y, Eta)))
  }
  # analytic gradient of NegLL (beta for log theta, gamma for the logit of W)
  Grad <- function(Par) {
    B <- Par[1:P]; G <- Par[P + 1:Q]
    Eta <- drop(Z %*% B); Th <- exp(Eta); W <- plogis(drop(X %*% G))
    P0 <- exp(-expm1(Th)); Den <- W + (1 - W) * P0; Zero <- Y == 0
    dEta <- ifelse(Zero, -(1 - W) * P0 * exp(Th) * Th / Den, Y - Th * exp(Th))
    dG <- ifelse(Zero, (1 - P0) * W * (1 - W) / Den, -W)
    -c(crossprod(Z, dEta), crossprod(X, dG))
  }
  Bf <- FitBell(Y, Z)
  Best <- NULL
  for (G0 in c(-3, -1.5, 0)) {
    F <- optim(c(Bf$coef, G0, rep(0, Q - 1)), NegLL, Grad, method = "BFGS",
               control = list(maxit = 3000, reltol = 1e-14))
    if (is.null(Best) || F$value < Best$value) Best <- F
  }
  B <- Best$par[1:P]; G <- Best$par[P + 1:Q]
  list(beta = B, gamma = G, logLik = -Best$value, npar = P + Q, eta = drop(Z %*% B),
       w = plogis(drop(X %*% G)), convergence = Best$convergence)
}
ZIB_logp <- function(Y, W, Eta) ifelse(Y == 0, log(W + (1 - W) * exp(-expm1(exp(Eta)))), log1p(-W) + dbell_log(Y, Eta))

# ---- additions for zero-inflated Bell residuals and simulation ----
rbell <- function(Eta, Max = 80) {
  K <- 0:Max
  vapply(seq_along(Eta), function(i) sample.int(Max + 1, 1, prob = exp(dbell_log(K, Eta[i]))) - 1, numeric(1))
}
rzib <- function(W, Eta) { Y <- rbell(Eta); Y[runif(length(W)) < W] <- 0; Y }
ZIB_cdf <- function(Y, W, Eta) sapply(seq_along(Y), function(i) {
  if (Y[i] < 0) return(0)
  W[i] + (1 - W[i]) * sum(exp(dbell_log(0:Y[i], Eta[i])))
})
