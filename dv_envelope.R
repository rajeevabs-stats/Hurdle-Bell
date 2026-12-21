suppressMessages({library(pscl); library(AER); library(parallel)})
source("lib.R")
data("DoctorVisits", package = "AER"); D <- DoctorVisits; Y <- D$visits; N <- length(Y)
RHS <- "gender + age + I(age^2) + income + illness + reduced + health + private + freepoor + freerepat + nchronic + lchronic"
F2 <- as.formula(paste("visits ~", RHS, "|", RHS)); X <- model.matrix(as.formula(paste("~", RHS)), D)
RQR <- function(Fa, Fb, U) qnorm(Fb + U * (pmin(Fa, 1 - 1e-12) - Fb))
HBres <- function(y, f, U) RQR(HB_cdf(y, f$pi, f$eta), HB_cdf(y - 1, f$pi, f$eta), U)
ZIBres <- function(y, f, U) RQR(ZIB_cdf(y, f$w, f$eta), ZIB_cdf(y - 1, f$w, f$eta), U)
ZINBres <- function(y, m, U) {
  w <- plogis(drop(X %*% m$coefficients$zero)); mu <- exp(drop(X %*% m$coefficients$count)); th <- m$theta
  Fc <- function(k) ifelse(k < 0, 0, w + (1 - w) * pnbinom(k, size = th, mu = mu))
  RQR(Fc(y), Fc(y - 1), U)
}
set.seed(1508); U0 <- runif(N)
HB <- FitHurdleBell(Y, X); ZIB <- FitZIB(Y, X); ZINB <- zeroinfl(F2, D, dist = "negbin")
obs <- list(HB = sort(HBres(Y, HB, U0)), ZIB = sort(ZIBres(Y, ZIB, U0)), ZINB = sort(ZINBres(Y, ZINB, U0)))
B <- 99
sims <- list(
  HB = function(s) { set.seed(s); y <- rhurdlebell(HB$pi, HB$eta); sort(HBres(y, FitHurdleBell(y, X), runif(N))) },
  ZIB = function(s) { set.seed(s); y <- rzib(ZIB$w, ZIB$eta); sort(ZIBres(y, FitZIB(y, X), runif(N))) },
  ZINB = function(s) { set.seed(s)
    w <- plogis(drop(X %*% ZINB$coefficients$zero)); mu <- exp(drop(X %*% ZINB$coefficients$count))
    y <- ifelse(runif(N) < w, 0, rnbinom(N, size = ZINB$theta, mu = mu)); Ds <- D; Ds$visits <- y
    sort(ZINBres(y, zeroinfl(F2, Ds, dist = "negbin"), runif(N))) })
Env <- lapply(names(sims), function(nm) { t0 <- Sys.time()
  S <- do.call(cbind, mclapply(1:B, sims[[nm]], mc.cores = NC))
  cat(nm, "done in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
  t(apply(S, 1, quantile, c(0.025, 0.5, 0.975))) })
names(Env) <- names(sims)
Top <- function(r, E, k = 10) { i <- (N - k + 1):N; sum(r[i] > E[i, 3]) }
for (nm in names(sims)) cat(nm, ": top-10 residuals above band", Top(obs[[nm]], Env[[nm]]),
  "| bottom-10 below band", sum(obs[[nm]][1:10] < Env[[nm]][1:10, 1]), "\n")
saveRDS(list(obs = obs, Env = Env), "dv_envelope.rds")
q <- qnorm(ppoints(N))
pdf("dv_envelope.pdf", width = 10.5, height = 3.9); par(mfrow = c(1, 3), mar = c(4.2, 4.4, 2.5, 1), cex = 0.85)
Lim <- range(unlist(lapply(names(sims), function(nm) c(obs[[nm]] - Env[[nm]][, 2], Env[[nm]][, c(1, 3)] - Env[[nm]][, 2]))))
Lab <- c(HB = "(a) Hurdle Bell", ZIB = "(b) Zero-inflated Bell", ZINB = "(c) ZINB")
for (nm in names(sims)) { E <- Env[[nm]]; d <- obs[[nm]] - E[, 2]; lo <- E[, 1] - E[, 2]; hi <- E[, 3] - E[, 2]
  plot(q, d, type = "n", ylim = Lim, xlab = "Theoretical N(0,1) quantiles", ylab = "Residual minus simulated median", main = Lab[nm])
  polygon(c(q, rev(q)), c(lo, rev(hi)), col = "grey85", border = NA); abline(h = 0, lty = 2, col = "grey40")
  points(q, d, pch = 16, cex = 0.35, col = ifelse(d < lo | d > hi, "firebrick", "black")) }
dev.off(); cat("saved\n")
