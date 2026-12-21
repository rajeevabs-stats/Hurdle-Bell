# Does the zero-mechanism diagnostic predict hurdle vs zero-inflated Bell?
suppressMessages(library(parallel)); source("lib.R")
n <- 500; R <- 300
Sc <- list(
  "HB, Design A (deflated)" = function(X) rhurdlebell(plogis(drop(X %*% c(0.5, -0.5, 0.8))), drop(X %*% c(-1, 0.5, -0.5))),
  "HB, Design C (inflated)" = function(X) rhurdlebell(plogis(drop(X %*% c(0.6, -0.5, 0.8))), drop(X %*% c(0.1, 0.3, -0.3))),
  "ZIB (inflated)"          = function(X) rzib(plogis(drop(X %*% c(-0.5, 0.5, -0.8))), drop(X %*% c(0.1, 0.3, -0.3))))
One <- function(seed, gen) {
  set.seed(seed); X <- cbind(1, rnorm(n), rbinom(n, 1, 0.5)); Y <- gen(X)
  if (qr(X[Y >= 2, , drop = FALSE])$rank < 3) return(rep(NA, 4))
  h <- tryCatch(FitHurdleBell(Y, X), error = function(e) NULL); z <- tryCatch(FitZIB(Y, X), error = function(e) NULL)
  if (is.null(h) || is.null(z)) return(rep(NA, 4))
  defl <- mean(1 - h$pi < exp(-expm1(exp(h$eta))))          # share of profiles needing fewer zeros than the Bell parent
  c(deflShare = defl, dAIC = 2 * (h$logLik - z$logLik),    # AIC(ZIB) - AIC(HB); both have 6 parameters
    zeros = mean(Y == 0), parent = mean(exp(-expm1(exp(h$eta)))))
}
Res <- lapply(seq_along(Sc), function(k) do.call(rbind, mclapply(1:R, function(r) One(9e6 + 1e4 * k + r, Sc[[k]]), mc.cores = NC)))
names(Res) <- names(Sc)
for (k in names(Res)) { M <- Res[[k]][complete.cases(Res[[k]]), ]
  cat(sprintf("%-26s fits %3d | zeros %.1f%% vs Bell-parent %.1f%% | mean deflation share %.2f | AIC picks HB %.1f%% | median AIC(ZIB)-AIC(HB) %.1f\n",
      k, nrow(M), 100 * mean(M[, "zeros"]), 100 * mean(M[, "parent"]), mean(M[, "deflShare"]), 100 * mean(M[, "dAIC"] > 0), median(M[, "dAIC"]))) }
saveRDS(Res, "sim_diag.rds")
