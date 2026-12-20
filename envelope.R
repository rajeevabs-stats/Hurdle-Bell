suppressMessages({library(pscl)})
source("lib.R")
data("bioChemists", package = "pscl")
D <- bioChemists; Y <- D$art; N <- length(Y)
F <- art ~ fem + mar + kid5 + phd + ment
X <- model.matrix(~ fem + mar + kid5 + phd + ment, D)

# randomized quantile residuals (Dunn & Smyth 1996); U fixed per observation so that
# observed and simulated residuals use the same randomization scheme
RQR <- function(Fa, Fb, U) qnorm(Fb + U * (Fa - Fb))   # Fa = F(y), Fb = F(y-1)

HBres <- function(Y, Pi, Eta, U) RQR(HB_cdf(Y, Pi, Eta), HB_cdf(Y - 1, Pi, Eta), U)
HNBres <- function(m, Dd, U) {
  y <- Dd$art
  Pz <- plogis(drop(X %*% m$coefficients$zero))          # P(Y > 0)
  mu <- exp(drop(X %*% m$coefficients$count)); th <- m$theta[["count"]]
  p0 <- dnbinom(0, size = th, mu = mu)
  Ctr <- function(k) ifelse(k <= 0, 0, (pnbinom(k, size = th, mu = mu) - p0) / (1 - p0))
  Fcdf <- function(k) ifelse(k < 0, 0, (1 - Pz) + Pz * Ctr(k))
  RQR(pmin(Fcdf(y), 1 - 1e-12), Fcdf(y - 1), U)
}

set.seed(1508)
U0 <- runif(N)
HB <- FitHurdleBell(Y, X)
HNB <- hurdle(F, D, dist = "negbin")
r_HB <- sort(HBres(Y, HB$pi, HB$eta, U0))
r_HNB <- sort(HNBres(HNB, D, U0))

B <- 199
Env <- function(SimFit) {
  S <- matrix(NA, N, B)
  for (b in 1:B) S[, b] <- sort(SimFit())
  t(apply(S, 1, quantile, c(0.025, 0.5, 0.975)))
}
EnvHB <- Env(function() {
  Ys <- rhurdlebell(HB$pi, HB$eta)
  f <- FitHurdleBell(Ys, X)
  HBres(Ys, f$pi, f$eta, runif(N))
})
EnvHNB <- Env(function() {
  Ds <- D; Ds$art <- simulate_hnb <- {
    pos <- runif(N) < plogis(drop(X %*% HNB$coefficients$zero))
    mu <- exp(drop(X %*% HNB$coefficients$count)); th <- HNB$theta["count"]
    y <- numeric(N)
    for (i in which(pos)) repeat { v <- rnbinom(1, size = th, mu = mu[i]); if (v > 0) { y[i] <- v; break } }
    y
  }
  f <- hurdle(F, Ds, dist = "negbin")
  HNBres(f, Ds, runif(N))
})
Out <- function(r, E) sum(r < E[, 1] | r > E[, 3])
cat("Points outside 95% pointwise band: HB", Out(r_HB, EnvHB), " HNB", Out(r_HNB, EnvHNB), "of", N, "\n")
saveRDS(list(r_HB = r_HB, r_HNB = r_HNB, EnvHB = EnvHB, EnvHNB = EnvHNB), "envelope.rds")

Plot <- function(file, dev) {
  dev(file)
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1), cex = 0.9)
  q <- qnorm(ppoints(N))
  for (k in 1:2) {
    r <- list(r_HB, r_HNB)[[k]]; E <- list(EnvHB, EnvHNB)[[k]]
    plot(q, r, type = "n", xlab = "Theoretical N(0,1) quantiles", ylab = "Ordered quantile residuals",
         main = c("(a) Hurdle Bell", "(b) Hurdle NB2")[k], ylim = range(c(r, E)))
    polygon(c(q, rev(q)), c(E[, 1], rev(E[, 3])), col = "grey85", border = NA)
    lines(q, E[, 2], lty = 2, col = "grey40")
    out <- r < E[, 1] | r > E[, 3]
    points(q, r, pch = 16, cex = 0.45, col = ifelse(out, "firebrick", "black"))
  }
  dev.off()
}
Plot("envelope.png", function(f) png(f, width = 2000, height = 950, res = 220, type = "cairo"))
Plot("envelope.pdf", function(f) pdf(f, width = 9, height = 4.3))
