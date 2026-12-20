suppressMessages({library(pscl); library(MASS)})
source("lib.R")
data("bioChemists", package = "pscl")
D <- bioChemists
Y <- D$art; N <- length(Y)
X <- model.matrix(~ fem + mar + kid5 + phd + ment, D)
F <- art ~ fem + mar + kid5 + phd + ment

M <- list()
M$Poisson   <- glm(F, poisson, D)
M$NB2       <- glm.nb(F, D)
M$ZIP       <- zeroinfl(F, D, dist = "poisson")
M$ZINB      <- zeroinfl(F, D, dist = "negbin")
M$HP        <- hurdle(F, D, dist = "poisson")
M$HNB       <- hurdle(F, D, dist = "negbin")
Bell <- FitBell(Y, X); ZIB <- FitZIB(Y, X); HB <- FitHurdleBell(Y, X)

# pointwise log-lik
pw <- list()
pw$Poisson <- dpois(Y, fitted(M$Poisson), log = TRUE)
pw$NB2 <- dnbinom(Y, size = M$NB2$theta, mu = fitted(M$NB2), log = TRUE)
pzi <- function(m) log(predict(m, type = "prob", at = 0:max(Y))[cbind(1:N, Y + 1)])
pw$ZIP <- pzi(M$ZIP); pw$ZINB <- pzi(M$ZINB); pw$HP <- pzi(M$HP); pw$HNB <- pzi(M$HNB)
pw$Bell <- dbell_log(Y, Bell$eta)
pw$ZIB <- ZIB_logp(Y, ZIB$w, ZIB$eta)
pw$HB <- HB_logp(Y, HB$pi, HB$eta)

K <- c(Poisson = 6, NB2 = 7, ZIP = 12, ZINB = 13, HP = 12, HNB = 13, Bell = 6, ZIB = 12, HB = 12)
# expected zeros
ez <- c(Poisson = sum(dpois(0, fitted(M$Poisson))),
        NB2 = sum(dnbinom(0, size = M$NB2$theta, mu = fitted(M$NB2))),
        ZIP = sum(predict(M$ZIP, type = "prob")[, 1]), ZINB = sum(predict(M$ZINB, type = "prob")[, 1]),
        HP = sum(predict(M$HP, type = "prob")[, 1]), HNB = sum(predict(M$HNB, type = "prob")[, 1]),
        Bell = sum(exp(-expm1(exp(Bell$eta)))),
        ZIB = sum(ZIB$w + (1 - ZIB$w) * exp(-expm1(exp(ZIB$eta)))), HB = sum(1 - HB$pi))
Order <- c("Poisson", "Bell", "NB2", "ZIP", "ZIB", "ZINB", "HP", "HB", "HNB")
LL <- sapply(pw, sum)[Order]
Tab <- data.frame(Model = Order, K = K[Order], LogLik = LL, AIC = 2 * K[Order] - 2 * LL,
                  BIC = log(N) * K[Order] - 2 * LL, ExpZeros = ez[Order])
cat("Check pscl logLik vs pointwise:\n")
print(round(c(ZIP = as.numeric(logLik(M$ZIP)) - sum(pw$ZIP), HNB = as.numeric(logLik(M$HNB)) - sum(pw$HNB),
              NB2 = as.numeric(logLik(M$NB2)) - sum(pw$NB2)), 6))
print(Tab, digits = 6, row.names = FALSE)

# Observed vs expected frequencies 0..8+, for chi-square-type comparison
probs <- function(name) {
  At <- 0:60
  switch(name,
    Poisson = sapply(At, function(k) dpois(k, fitted(M$Poisson))),
    NB2 = sapply(At, function(k) dnbinom(k, size = M$NB2$theta, mu = fitted(M$NB2))),
    ZIP = predict(M$ZIP, type = "prob", at = At), ZINB = predict(M$ZINB, type = "prob", at = At),
    HP = predict(M$HP, type = "prob", at = At), HNB = predict(M$HNB, type = "prob", at = At),
    Bell = sapply(At, function(k) exp(dbell_log(rep(k, N), Bell$eta))),
    ZIB = sapply(At, function(k) exp(ZIB_logp(rep(k, N), ZIB$w, ZIB$eta))),
    HB = sapply(At, function(k) exp(HB_logp(rep(k, N), HB$pi, HB$eta))))
}
Freq <- sapply(Order, function(nm) { P <- probs(nm); c(colSums(P)[1:8], `8+` = sum(P[, 9:61])) })
Obs <- c(table(factor(pmin(Y, 8), 0:8)))
FreqTab <- cbind(Observed = Obs, round(Freq, 1)); rownames(FreqTab) <- c(0:7, "8+")
print(FreqTab)
Chi <- colSums((Freq - Obs)^2 / Freq); print(round(Chi, 2))

# Vuong tests, hurdle Bell vs each
Vuong <- function(a, b) { d <- a - b; z <- sqrt(N) * mean(d) / sd(d); c(z = z, p = 2 * pnorm(-abs(z))) }
V <- t(sapply(setdiff(Order, "HB"), function(nm) Vuong(pw$HB, pw[[nm]])))
cat("\nVuong (positive favours hurdle Bell)\n"); print(round(V, 3))

# Table 5 replication
cat("\nHurdle Bell estimates\n")
print(round(cbind(gamma = HB$gamma, se_g = sqrt(diag(HB$vcov_gamma)), beta = HB$beta, se_b = sqrt(diag(HB$vcov_beta))), 4))

saveRDS(list(Tab = Tab, FreqTab = FreqTab, Chi = Chi, V = V, HB = HB, pw = pw, ZIB = ZIB), "compare.rds")
