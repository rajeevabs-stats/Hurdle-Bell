# Model selection under correct specification and misspecification.
suppressMessages({library(parallel); library(pscl); library(MASS)})
source("lib.R")
Args <- commandArgs(TRUE); R <- if (length(Args)) as.integer(Args[1]) else 500
n <- 500
g <- c(0.6, -0.5, 0.8)
Truths <- list(
  HB   = function(X) rhurdlebell(plogis(drop(X %*% g)), drop(X %*% c(0.1, 0.3, -0.3))),
  HNB  = function(X) { p <- plogis(drop(X %*% g)); mu <- exp(drop(X %*% c(0.5, 0.3, -0.3)))
                       y <- numeric(nrow(X)); for (i in which(runif(nrow(X)) < p)) repeat { v <- rnbinom(1, size = 2, mu = mu[i]); if (v > 0) { y[i] <- v; break } }; y },
  ZINB = function(X) { w <- plogis(drop(X %*% c(-1.2, 0.5, -0.8))); mu <- exp(drop(X %*% c(0.6, 0.3, -0.3)))
                       ifelse(runif(nrow(X)) < w, 0, rnbinom(nrow(X), size = 2, mu = mu)) },
  NB2  = function(X) rnbinom(nrow(X), size = 1.5, mu = exp(drop(X %*% c(0.5, 0.3, -0.3)))),
  HNBheavy = function(X) { p <- plogis(drop(X %*% g)); mu <- exp(drop(X %*% c(0.8, 0.3, -0.3)))
                       y <- numeric(nrow(X)); for (i in which(runif(nrow(X)) < p)) repeat { v <- rnbinom(1, size = 0.8, mu = mu[i]); if (v > 0) { y[i] <- v; break } }; y }
)
Run <- if (length(Args) > 1) strsplit(Args[2], ",")[[1]] else c("HB", "HNB", "ZINB", "NB2")
OutFile <- if (length(Args) > 2) Args[3] else "sim_compare.rds"
Models <- c("HP", "HB", "ZIB", "NB2", "ZINB", "HNB")
K <- c(HP = 6, HB = 6, ZIB = 6, NB2 = 4, ZINB = 7, HNB = 7)

OneRep <- function(seed, Truth) {
  set.seed(seed)
  D <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5)); X <- cbind(1, D$x1, D$x2)
  D$y <- Truths[[Truth]](X); Y <- D$y
  LL <- setNames(rep(NA_real_, length(Models)), Models)
  Try <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NA_real_)
  if (all(Y[Y > 0] == 1) || qr(X[Y >= 2, , drop = FALSE])$rank < 3) return(LL)
  LL["HP"] <- Try(as.numeric(logLik(hurdle(y ~ x1 + x2, D, dist = "poisson"))))
  LL["HB"] <- Try(FitHurdleBell(Y, X)$logLik)
  LL["ZIB"] <- Try(FitZIB(Y, X)$logLik)
  LL["NB2"] <- Try(as.numeric(logLik(glm.nb(y ~ x1 + x2, D))))
  LL["ZINB"] <- Try({ m <- zeroinfl(y ~ x1 + x2, D, dist = "negbin"); if (!m$converged) NA else as.numeric(logLik(m)) })
  LL["HNB"] <- Try({ m <- hurdle(y ~ x1 + x2, D, dist = "negbin"); if (!m$converged) NA else as.numeric(logLik(m)) })
  c(LL, zeros = mean(Y == 0), var_mean = var(Y) / mean(Y))
}

All <- list()
for (Tr in Run) {
  t0 <- Sys.time()
  Out <- do.call(rbind, mclapply(1:R, function(r) OneRep(7e6 + 1e4 * match(Tr, names(Truths)) + r, Tr), mc.cores = NC))
  LL <- Out[, Models]; Ok <- complete.cases(LL)
  AIC <- sweep(-2 * LL[Ok, ], 2, 2 * K, "+"); BIC <- sweep(-2 * LL[Ok, ], 2, log(n) * K, "+")
  Sel <- rbind(AIC = table(factor(Models[apply(AIC, 1, which.min)], Models)),
               BIC = table(factor(Models[apply(BIC, 1, which.min)], Models))) / sum(Ok) * 100
  All[[Tr]] <- list(Sel = Sel, fails = colSums(is.na(LL)), used = sum(Ok),
                    zeros = mean(Out[, "zeros"]), vm = mean(Out[, "var_mean"]),
                    dAIC_HB = colMeans(AIC - AIC[, "HB"]))
  cat(sprintf("\n== Truth %s: %d/%d replicates with all fits OK | zeros %.1f%% | var/mean %.2f | %.0fs\n",
              Tr, sum(Ok), R, 100 * mean(Out[, "zeros"]), mean(Out[, "var_mean"]), as.numeric(Sys.time() - t0, units = "secs")))
  cat("Failures by model:", paste(names(All[[Tr]]$fails), All[[Tr]]$fails, collapse = ", "), "\n")
  print(round(Sel, 1)); cat("Mean AIC minus AIC(HB):\n"); print(round(All[[Tr]]$dAIC_HB, 2))
}
saveRDS(All, OutFile)
