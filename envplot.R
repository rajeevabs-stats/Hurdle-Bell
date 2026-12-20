E <- readRDS("envelope.rds"); N <- length(E$r_HB)
q <- qnorm(ppoints(N))
Plot <- function(dev, file) {
  dev(file)
  par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.5, 1), cex = 0.9)
  Lim <- range(c(E$r_HB - E$EnvHB[, 2], E$r_HNB - E$EnvHNB[, 2], E$EnvHB[, c(1, 3)] - E$EnvHB[, 2],
                 E$EnvHNB[, c(1, 3)] - E$EnvHNB[, 2]))
  for (k in 1:2) {
    r <- list(E$r_HB, E$r_HNB)[[k]]; Env <- list(E$EnvHB, E$EnvHNB)[[k]]
    d <- r - Env[, 2]; lo <- Env[, 1] - Env[, 2]; hi <- Env[, 3] - Env[, 2]
    plot(q, d, type = "n", ylim = Lim, xlab = "Theoretical N(0,1) quantiles",
         ylab = "Residual minus simulated median", main = c("(a) Hurdle Bell", "(b) Hurdle NB2")[k])
    polygon(c(q, rev(q)), c(lo, rev(hi)), col = "grey85", border = NA)
    abline(h = 0, lty = 2, col = "grey40")
    out <- d < lo | d > hi
    points(q, d, pch = 16, cex = 0.45, col = ifelse(out, "firebrick", "black"))
  }
  dev.off()
}
Plot(function(f) png(f, width = 2000, height = 950, res = 220, type = "cairo"), "worm.png")
Plot(function(f) pdf(f, width = 9, height = 4.3), "worm.pdf")
Top <- function(r, Env, k = 10) { i <- (N - k + 1):N; sum(r[i] > Env[i, 3]) }
cat("Top-10 residuals above the 97.5% band: HB", Top(E$r_HB, E$EnvHB), " HNB", Top(E$r_HNB, E$EnvHNB), "\n")
