suppressMessages({library(pscl); library(MASS); library(AER); library(parallel)})
source("lib.R")
data("DoctorVisits", package = "AER"); D <- DoctorVisits; Y <- D$visits; N <- length(Y)
RHS <- "gender + age + I(age^2) + income + illness + reduced + health + private + freepoor + freerepat + nchronic + lchronic"
F <- as.formula(paste("visits ~", RHS)); F2 <- as.formula(paste("visits ~", RHS, "|", RHS))
Xall <- model.matrix(F, D)
Score <- function(Tr, Te) {
  Dt <- D[Tr, ]; Dv <- D[Te, ]; Yv <- Y[Te]; Xt <- Xall[Tr, ]; Xv <- Xall[Te, ]; Yt <- Y[Tr]
  pr <- function(m) log(predict(m, newdata = Dv, type = "prob", at = 0:15)[cbind(seq_along(Yv), Yv + 1)])
  o <- c()
  m <- glm(F, poisson, Dt); o["Poisson"] <- sum(dpois(Yv, predict(m, Dv, type = "response"), log = TRUE))
  m <- glm.nb(F, Dt); o["NB2"] <- sum(dnbinom(Yv, size = m$theta, mu = predict(m, Dv, type = "response"), log = TRUE))
  o["ZIP"] <- sum(pr(zeroinfl(F2, Dt, dist = "poisson"))); o["ZINB"] <- sum(pr(zeroinfl(F2, Dt, dist = "negbin")))
  o["HP"] <- sum(pr(hurdle(F2, Dt, dist = "poisson"))); o["HNB"] <- sum(pr(hurdle(F2, Dt, dist = "negbin")))
  b <- FitBell(Yt, Xt); o["Bell"] <- sum(dbell_log(Yv, drop(Xv %*% b$coef)))
  z <- FitZIB(Yt, Xt); o["ZIB"] <- sum(ZIB_logp(Yv, plogis(drop(Xv %*% z$gamma)), drop(Xv %*% z$beta)))
  h <- FitHurdleBell(Yt, Xt); o["HB"] <- sum(HB_logp(Yv, plogis(drop(Xv %*% h$gamma)), drop(Xv %*% h$beta)))
  o
}
set.seed(20261217); Reps <- 10
Folds <- lapply(1:Reps, function(r) sample(rep(1:10, length.out = N)))
Jobs <- expand.grid(r = 1:Reps, k = 1:10)
Out <- mclapply(seq_len(nrow(Jobs)), function(j) { f <- Folds[[Jobs$r[j]]]; Score(f != Jobs$k[j], f == Jobs$k[j]) }, mc.cores = NC)
Res <- t(sapply(1:Reps, function(r) Reduce(`+`, Out[Jobs$r == r])))
Order <- c("Poisson", "Bell", "NB2", "ZIP", "ZIB", "ZINB", "HP", "HB", "HNB"); Res <- Res[, Order]
S <- data.frame(Model = Order, MeanLogScore = colMeans(Res), SD = apply(Res, 2, sd),
                DiffVsHB = colMeans(Res - Res[, "HB"]), HBwinsPct = 100 * colMeans(Res[, "HB"] > Res))
print(S, digits = 6, row.names = FALSE); saveRDS(list(Res = Res, Summary = S), "dv_cv.rds")
