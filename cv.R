suppressMessages({library(pscl); library(MASS)})
source("lib.R")
data("bioChemists", package = "pscl")
D <- bioChemists; Y <- D$art; N <- length(Y)
F <- art ~ fem + mar + kid5 + phd + ment
Xall <- model.matrix(~ fem + mar + kid5 + phd + ment, D)

# Out-of-sample log score: 10-fold CV repeated 20 times; folds identical across models
Score <- function(Train, Test) {
  Dt <- D[Train, ]; Dv <- D[Test, ]; Yv <- Y[Test]
  Xt <- Xall[Train, ]; Xv <- Xall[Test, ]; Yt <- Y[Train]
  Mx <- max(Y) + 5
  pr <- function(m) log(predict(m, newdata = Dv, type = "prob", at = 0:Mx)[cbind(seq_along(Yv), Yv + 1)])
  out <- c()
  m <- glm(F, poisson, Dt); out["Poisson"] <- sum(dpois(Yv, predict(m, Dv, type = "response"), log = TRUE))
  m <- glm.nb(F, Dt); out["NB2"] <- sum(dnbinom(Yv, size = m$theta, mu = predict(m, Dv, type = "response"), log = TRUE))
  out["ZIP"] <- sum(pr(zeroinfl(F, Dt, dist = "poisson")))
  out["ZINB"] <- sum(pr(zeroinfl(F, Dt, dist = "negbin")))
  out["HP"] <- sum(pr(hurdle(F, Dt, dist = "poisson")))
  out["HNB"] <- sum(pr(hurdle(F, Dt, dist = "negbin")))
  b <- FitBell(Yt, Xt); out["Bell"] <- sum(dbell_log(Yv, drop(Xv %*% b$coef)))
  z <- FitZIB(Yt, Xt); out["ZIB"] <- sum(ZIB_logp(Yv, plogis(drop(Xv %*% z$gamma)), drop(Xv %*% z$beta)))
  h <- FitHurdleBell(Yt, Xt); out["HB"] <- sum(HB_logp(Yv, plogis(drop(Xv %*% h$gamma)), drop(Xv %*% h$beta)))
  out
}
set.seed(20261217)
Reps <- 20
Res <- t(sapply(1:Reps, function(r) {
  Fold <- sample(rep(1:10, length.out = N))
  rowSums(sapply(1:10, function(k) Score(Fold != k, Fold == k)))
}))
Order <- c("Poisson", "Bell", "NB2", "ZIP", "ZIB", "ZINB", "HP", "HB", "HNB")
Res <- Res[, Order]
Summary <- data.frame(Model = Order, MeanLogScore = colMeans(Res), SD = apply(Res, 2, sd),
                      DiffVsHB = colMeans(Res - Res[, "HB"]),
                      HBwinsPct = 100 * colMeans(Res[, "HB"] > Res))
print(Summary, digits = 6, row.names = FALSE)
saveRDS(list(Res = Res, Summary = Summary), "cv.rds")
