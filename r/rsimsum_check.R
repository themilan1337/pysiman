# Computes the same performance measures with the R package rsimsum (CRAN, Gasparini and White),
# on the same two public data sets, so the Python port can be compared with an independent implementation.
# Run from the project folder:  Rscript r/rsimsum_check.R
# Needs: install.packages("rsimsum")   (the run recorded in results/ used rsimsum 0.13.1, R 4.6.2)
lib <- Sys.getenv("RSIMSUM_LIB", unset = "")  # optional: a private library folder
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(rsimsum))

tidy_out <- function(s) {
  out <- summary(s, level = 0.95)$summ   # one row per stat x method x by-group, with est and mcse
  out
}

# 1. simcheck: 3 dgms x 3 methods, 1,000 repetitions, true value 0, t-based intervals where df exists
d1 <- read.csv("data/cache/simcheck.csv")
# df is missing for Full and CCA: simsum treats a missing df as a normal interval, so use Inf here
# (with NA, rsimsum 0.13.1 returned 0% coverage for those methods)
d1$df[is.na(d1$df)] <- Inf
d1$method <- factor(d1$method, levels = c("Full", "CCA", "MI"))
s1 <- simsum(data = d1, estvarname = "b", true = 0, se = "se", methodvar = "method", ref = "Full",
             by = "dgm", df = "df", x = FALSE)
write.csv(tidy_out(s1), "results/rsimsum_simcheck.csv", row.names = FALSE)

# 2. extendedtestdata: 12 dgms x 3 targets x 3 methods, true value depends on beta and target
d2 <- read.csv("data/cache/extendedtestdata.csv")
d2$method <- factor(d2$method, levels = c("CCA", "MeanImp", "Noadj"))
s2 <- simsum(data = d2, estvarname = "b", true = "true", se = "se", methodvar = "method", ref = "CCA",
             by = c("beta", "pmiss", "mech", "estimand"), x = FALSE)
write.csv(tidy_out(s2), "results/rsimsum_extended.csv", row.names = FALSE)
cat("rsimsum", as.character(packageVersion("rsimsum")), "on", R.version.string, "\n")
