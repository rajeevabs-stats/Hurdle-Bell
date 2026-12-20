# Writes LaTeX table bodies from saved results, so no number is retyped by hand.
dir.create("tex", showWarnings = FALSE)
f <- function(x, d = 4) { s <- formatC(x, format = "f", digits = d); sub("^-", "$-$", s) }
P <- c("\\(\\gamma_0\\)", "\\(\\gamma_1\\)", "\\(\\gamma_2\\)", "\\(\\beta_0\\)", "\\(\\beta_1\\)", "\\(\\beta_2\\)")

# ---- recovery: two designs side by side ----
Rec <- readRDS("sim_recovery.rds")
Pair <- function(d1, d2, file) {
  L <- c()
  for (n in c(100, 300, 500, 1000)) {
    a <- Rec[[paste(d1, n)]]; b <- Rec[[paste(d2, n)]]
    for (j in 1:6) {
      L <- c(L, sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\",
        if (j == 1) sprintf("\\multirow{6}{*}{%d}", n) else "", P[j],
        f(a$tab$bias[j]), f(a$tab$mse[j]), f(a$tab$cov[j], 3),
        f(b$tab$bias[j]), f(b$tab$mse[j]), f(b$tab$cov[j], 3)))
    }
    L <- c(L, sprintf("\\multicolumn{8}{@{}l}{\\footnotesize Accepted fits: %s %d/1000, %s %d/1000} \\\\", d1, a$accepted, d2, b$accepted))
    if (n != 1000) L <- c(L, "\\midrule")
  }
  writeLines(L, file.path("tex", file))
}
Pair("A", "B", "recAB.tex"); Pair("C", "D", "recCD.tex")

# ---- design summary ----
DS <- sapply(c("A", "B", "C", "D"), function(d) rowMeans(sapply(c(100, 300, 500, 1000), function(n) { r <- Rec[[paste(d, n)]]; c(100 * r$zeros, 100 * r$parentzero, 100 * r$od) })))
writeLines(sprintf("%s & %.1f & %.1f & %.1f \\\\", colnames(DS), DS[1, ], DS[2, ], DS[3, ]), "tex/designs.tex")

# ---- misspecification ----
S1 <- readRDS("sim_compare.rds"); S2 <- readRDS("sim_heavy.rds"); S <- c(S1, S2)
Lab <- c(HB = "Hurdle Bell (Design C)", HNB = "Hurdle NB2, size 2", ZINB = "ZINB, size 2",
         NB2 = "NB2, size 1.5", HNBheavy = "Hurdle NB2, size 0.8")
Mods <- c("HP", "HB", "ZIB", "NB2", "ZINB", "HNB")
sg <- function(x) sub("^-", "$-$", sprintf("%.1f", x))
L <- c()
for (t in names(Lab)) {
  s <- S[[t]]
  L <- c(L, sprintf("%s & AIC (\\%%) & %s \\\\", Lab[t], paste(sprintf("%.1f", s$Sel["AIC", Mods]), collapse = " & ")))
  L <- c(L, sprintf("{\\footnotesize zeros %.1f\\%%, var/mean %.2f} & BIC (\\%%) & %s \\\\", 100 * s$zeros, s$vm,
                    paste(sprintf("%.1f", s$Sel["BIC", Mods]), collapse = " & ")))
  L <- c(L, sprintf(" & Mean \\(\\Delta\\)AIC & %s \\\\", paste(ifelse(Mods == "HB", "0", sg(s$dAIC_HB[Mods])), collapse = " & ")))
  if (t != "HNBheavy") L <- c(L, "\\midrule")
}
writeLines(L, "tex/misspec.tex")

# ---- application tables ----
C <- readRDS("compare.rds"); CV <- readRDS("cv.rds")$Summary
Tab <- C$Tab
Nm <- c(Poisson = "Poisson", Bell = "Bell", NB2 = "NB2", ZIP = "ZIP", ZIB = "Zero-inflated Bell",
        ZINB = "ZINB", HP = "Hurdle Poisson", HB = "Hurdle Bell", HNB = "Hurdle NB2")
writeLines(sprintf("%s & %d & %s & %.2f & %.2f & %.1f \\\\", Nm[Tab$Model], Tab$K, f(Tab$LogLik, 2), Tab$AIC, Tab$BIC, Tab$ExpZeros), "tex/fit9.tex")
FT <- C$FreqTab; Cols <- c("Observed", "Bell", "NB2", "ZIB", "ZINB", "HP", "HB", "HNB")
L <- sprintf("%s & %s \\\\", rownames(FT), apply(FT[, Cols], 1, function(r) paste(c(sprintf("%d", as.integer(r[1])), sprintf("%.1f", r[-1])), collapse = " & ")))
L <- c(L, "\\midrule", sprintf("Pearson & -- & %s \\\\", paste(sprintf("%.2f", C$Chi[Cols[-1]]), collapse = " & ")))
writeLines(L, "tex/freq.tex")
V <- C$V; Ord <- c("Poisson", "Bell", "ZIP", "ZIB", "HP", "NB2", "HNB", "ZINB")
rownames(CV) <- CV$Model
pf <- function(p) if (p < 0.001) "\\(<0.001\\)" else sprintf("%.3f", p)
writeLines(sprintf("%s & %s & %s & %s & %s & %d/20 \\\\", Nm[Ord], f(V[Ord, "z"], 2), sapply(V[Ord, "p"], pf),
                   f(CV[Ord, "MeanLogScore"], 1), sub("^([0-9])", "+\\1", f(CV[Ord, "DiffVsHB"], 1)),
                   as.integer(round(CV[Ord, "HBwinsPct"] / 5))), "tex/vuongcv.tex")
cat(sprintf("HB CV log score %.1f (SD %.1f)\n", CV["HB", "MeanLogScore"], CV["HB", "SD"]))
cat("done\n")

# ---- Doctor visits ----
DV <- readRDS("dv_compare.rds"); DVCV <- readRDS("dv_cv.rds")$Summary; rownames(DVCV) <- DVCV$Model
T2 <- DV$Tab
writeLines(sprintf("%s & %d & %s & %.2f & %.2f & %.1f \\\\", Nm[T2$Model], T2$K, f(T2$LogLik, 2), T2$AIC, T2$BIC, T2$ExpZeros), "tex/dv_fit9.tex")
FT2 <- DV$FreqTab
L <- sprintf("%s & %s \\\\", rownames(FT2), apply(FT2[, Cols], 1, function(r) paste(c(sprintf("%d", as.integer(r[1])), sprintf("%.1f", r[-1])), collapse = " & ")))
L <- c(L, "\\midrule", sprintf("Pearson & -- & %s \\\\", paste(sprintf("%.2f", DV$Chi[Cols[-1]]), collapse = " & ")))
writeLines(L, "tex/dv_freq.tex")
V2 <- DV$V
writeLines(sprintf("%s & %s & %s & %s & %s & %d/10 \\\\", Nm[Ord], f(V2[Ord, "z"], 2), sapply(V2[Ord, "p"], pf),
                   f(DVCV[Ord, "MeanLogScore"], 1), sub("^([0-9])", "+\\1", f(DVCV[Ord, "DiffVsHB"], 1)),
                   as.integer(round(DVCV[Ord, "HBwinsPct"] / 10))), "tex/dv_vuongcv.tex")
cat(sprintf("DV HB CV %.1f (SD %.1f)\n", DVCV["HB", "MeanLogScore"], DVCV["HB", "SD"]))

# ---- 3 x 3 grid: AIC and CV log score, both data sets ----
G <- function(Tab, CVS) {
  a <- setNames(Tab$AIC, Tab$Model); s <- setNames(CVS$MeanLogScore, CVS$Model)
  rows <- list(c("Poisson", "Bell", "NB2"), c("ZIP", "ZIB", "ZINB"), c("HP", "HB", "HNB"))
  lab <- c("None", "Zero-inflated", "Hurdle")
  bestA <- names(which.min(a)); bestS <- names(which.max(s))
  cell <- function(m) sprintf("%s%.1f%s\\,(%s%s%s)", if (m == bestA) "\\textbf{" else "", a[m], if (m == bestA) "}" else "",
                              if (m == bestS) "\\textbf{" else "", sub("^-", "\\textminus ", sprintf("%.1f", s[m])), if (m == bestS) "}" else "")
  sapply(1:3, function(i) paste(lab[i], "&", paste(sapply(rows[[i]], cell), collapse = " & "), "\\\\"))
}
Gb <- G(Tab, readRDS("cv.rds")$Summary); Gd <- G(T2, readRDS("dv_cv.rds")$Summary)
writeLines(c("\\multicolumn{4}{@{}l}{\\textit{Biochemists} (\\(n=915\\))} \\\\", Gb, "\\midrule",
             "\\multicolumn{4}{@{}l}{\\textit{Doctor visits} (\\(n=5190\\))} \\\\", Gd), "tex/grid.tex")
