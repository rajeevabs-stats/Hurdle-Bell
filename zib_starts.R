suppressMessages(library(AER)); source("lib.R")
data("DoctorVisits", package = "AER"); D <- DoctorVisits; Y <- D$visits
RHS <- "gender + age + I(age^2) + income + illness + reduced + health + private + freepoor + freerepat + nchronic + lchronic"
X <- model.matrix(as.formula(paste("~", RHS)), D); P <- ncol(X)
base <- FitZIB(Y, X); cat("3 default starts: logLik", sprintf("%.4f", base$logLik), "\n")
# reuse FitZIB's likelihood and gradient through environment of a modified copy
# Refit zero-inflated Bell (doctor visits) from 50 random starting values (Section 6.2)
NegLL <- function(Par) { B <- Par[1:P]; G <- Par[P + 1:P]; Eta <- drop(X %*% B); if (max(Eta) > 6) return(1e10)
  W <- plogis(drop(X %*% G)); -sum(ifelse(Y == 0, log(W + (1 - W) * exp(-expm1(exp(Eta)))), log1p(-W) + dbell_log(Y, Eta))) }
Grad <- function(Par) { B <- Par[1:P]; G <- Par[P + 1:P]; Eta <- drop(X %*% B); Th <- exp(Eta); W <- plogis(drop(X %*% G))
  P0 <- exp(-expm1(Th)); Den <- W + (1 - W) * P0; Z0 <- Y == 0
  dE <- ifelse(Z0, -(1 - W) * P0 * exp(Th) * Th / Den, Y - Th * exp(Th)); dG <- ifelse(Z0, (1 - P0) * W * (1 - W) / Den, -W)
  -c(crossprod(X, dE), crossprod(X, dG)) }
set.seed(2026); ll <- numeric(50)
for (k in 1:50) { st <- c(base$beta + rnorm(P, 0, 0.2), base$gamma + rnorm(P, 0, 1)); st[1] <- min(st[1], 0)
  f <- tryCatch(optim(st, NegLL, Grad, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14)), error = function(e) NULL); ll[k] <- if (is.null(f)) NA else -f$value }
cat("random starts run:", sum(!is.na(ll)), "best", sprintf("%.4f", max(ll, na.rm=TRUE)), "| within 0.01 of default:", sum(ll > base$logLik - 0.01, na.rm=TRUE), "| none better:", all(ll <= base$logLik + 1e-4, na.rm=TRUE), "\n")
