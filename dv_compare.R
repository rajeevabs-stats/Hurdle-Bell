# Second application: Australian Health Survey doctor visits (AER::DoctorVisits).
# Covariates as in the AER documentation example: all eleven regressors plus age^2.
suppressMessages({library(pscl); library(MASS); library(AER)})
source("lib.R")
data("DoctorVisits", package = "AER")
D <- DoctorVisits; Y <- D$visits; N <- length(Y)
F <- visits ~ gender + age + I(age^2) + income + illness + reduced + health +
  private + freepoor + freerepat + nchronic + lchronic
X <- model.matrix(F, D); P <- ncol(X)
cat("n =", N, " zeros =", sum(Y == 0), sprintf("(%.1f%%)", 100 * mean(Y == 0)),
    " mean =", round(mean(Y), 3), " var =", round(var(Y), 3), " max =", max(Y), " p =", P, "\n")

# Existence checks (Theorem 1): rank of Z on y >= 2; separation proxy for the logit part
cat("rank X =", qr(X)$rank, " rank of Z on y>=2 =", qr(X[Y >= 2, ])$rank, " (need", P, ")\n")

M <- list()
M$Poisson <- glm(F, poisson, D)
M$NB2 <- glm.nb(F, D)
RHS <- "gender + age + I(age^2) + income + illness + reduced + health + private + freepoor + freerepat + nchronic + lchronic"
F2 <- as.formula(paste("visits ~", RHS, "|", RHS))
M$ZIP <- zeroinfl(F2, D, dist = "poisson")
M$ZINB <- zeroinfl(F2, D, dist = "negbin")
M$HP <- hurdle(F2, D, dist = "poisson")
M$HNB <- hurdle(F2, D, dist = "negbin")
Bell <- FitBell(Y, X); ZIB <- FitZIB(Y, X); HB <- FitHurdleBell(Y, X)
cat("convergence: ZIP", M$ZIP$converged, " ZINB", M$ZINB$converged, " HP", M$HP$converged,
    " HNB", M$HNB$converged, " Bell", Bell$convergence, " ZIB", ZIB$convergence,
    " HB", HB$converged, "gradnorm", signif(HB$gradnorm, 3), " max|gamma|", round(max(abs(HB$gamma)), 2), "\n")

pzi <- function(m) log(predict(m, type = "prob", at = 0:max(Y))[cbind(1:N, Y + 1)])
pw <- list(Poisson = dpois(Y, fitted(M$Poisson), log = TRUE),
           NB2 = dnbinom(Y, size = M$NB2$theta, mu = fitted(M$NB2), log = TRUE),
           ZIP = pzi(M$ZIP), ZINB = pzi(M$ZINB), HP = pzi(M$HP), HNB = pzi(M$HNB),
           Bell = dbell_log(Y, Bell$eta), ZIB = ZIB_logp(Y, ZIB$w, ZIB$eta), HB = HB_logp(Y, HB$pi, HB$eta))
K <- c(Poisson = P, NB2 = P + 1, ZIP = 2 * P, ZINB = 2 * P + 1, HP = 2 * P, HNB = 2 * P + 1, Bell = P, ZIB = 2 * P, HB = 2 * P)
cat("check pscl logLik:", round(c(as.numeric(logLik(M$ZINB)) - sum(pw$ZINB), as.numeric(logLik(M$HNB)) - sum(pw$HNB)), 6), "\n")

At <- 0:40
probs <- function(nm) switch(nm,
  Poisson = sapply(At, function(k) dpois(k, fitted(M$Poisson))),
  NB2 = sapply(At, function(k) dnbinom(k, size = M$NB2$theta, mu = fitted(M$NB2))),
  ZIP = predict(M$ZIP, type = "prob", at = At), ZINB = predict(M$ZINB, type = "prob", at = At),
  HP = predict(M$HP, type = "prob", at = At), HNB = predict(M$HNB, type = "prob", at = At),
  Bell = sapply(At, function(k) exp(dbell_log(rep(k, N), Bell$eta))),
  ZIB = sapply(At, function(k) exp(ZIB_logp(rep(k, N), ZIB$w, ZIB$eta))),
  HB = sapply(At, function(k) exp(HB_logp(rep(k, N), HB$pi, HB$eta))))
Order <- c("Poisson", "Bell", "NB2", "ZIP", "ZIB", "ZINB", "HP", "HB", "HNB")
PR <- lapply(setNames(Order, Order), probs)
ez <- sapply(PR, function(p) sum(p[, 1]))
LL <- sapply(pw, sum)[Order]
Tab <- data.frame(Model = Order, K = K[Order], LogLik = LL, AIC = 2 * K[Order] - 2 * LL,
                  BIC = log(N) * K[Order] - 2 * LL, ExpZeros = ez[Order])
print(Tab, digits = 7, row.names = FALSE)

# frequencies 0..5, 6+ (grouping chosen so expected counts stay >= about 5)
Cut <- 6
Freq <- sapply(Order, function(nm) { p <- PR[[nm]]; c(colSums(p)[1:Cut], sum(p[, (Cut + 1):ncol(p)])) })
Obs <- c(table(factor(pmin(Y, Cut), 0:Cut)))
FreqTab <- cbind(Observed = Obs, Freq); rownames(FreqTab) <- c(0:(Cut - 1), paste0(Cut, "+"))
print(round(FreqTab, 1))
Chi <- colSums((Freq - Obs)^2 / Freq); print(round(Chi, 2))
Tail <- sapply(PR, function(p) sum(p[, 9:ncol(p)])); cat("Expected with 8+ visits (observed", sum(Y >= 8), "):\n"); print(round(Tail, 1))

Vuong <- function(a, b) { d <- a - b; z <- sqrt(N) * mean(d) / sd(d); c(z = z, p = 2 * pnorm(-abs(z))) }
V <- t(sapply(setdiff(Order, "HB"), function(nm) Vuong(pw$HB, pw[[nm]])))
cat("\nVuong (positive favours hurdle Bell)\n"); print(round(V, 3))
cat("\nVuong ZIB vs ZINB, HP vs ZIP, HNB vs ZINB:\n")
print(round(rbind(ZIBvZINB = Vuong(pw$ZIB, pw$ZINB), HPvZIP = Vuong(pw$HP, pw$ZIP), HNBvZINB = Vuong(pw$HNB, pw$ZINB)), 3))

# Zero mechanism: Bell parent zeros vs observed, profiles with fewer zeros than parent
ParentZero <- exp(-expm1(exp(HB$eta)))
cat("\nBell regression expected zeros:", round(ez["Bell"], 1), " observed:", sum(Y == 0), "\n")
cat("HB profiles with MORE zeros than Bell parent:", sum(1 - HB$pi > ParentZero), "of", N, "\n")
Th <- exp(HB$eta); cat("fitted theta quantiles:"); print(round(quantile(Th, c(0, .5, 1)), 3))
cat("share with overdispersed truncated part (theta > 0.7637):", round(mean(Th > 0.7637), 3), "\n")
cat("ZIB inflation weights: mean", round(mean(ZIB$w), 3), " range", round(range(ZIB$w), 3), "\n")
pos <- Y[Y > 0]; cat("positives: mean", round(mean(pos), 3), " var/mean", round(var(pos) / mean(pos), 3), "\n")

saveRDS(list(Tab = Tab, FreqTab = FreqTab, Chi = Chi, V = V, Tail = Tail, HB = HB, pw = pw, X = X, F = F), "dv_compare.rds")
