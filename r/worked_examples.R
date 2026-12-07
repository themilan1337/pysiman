# R worked examples: pysiman's performance measures checked against R, number by number.
# Run from the project folder:  Rscript r/worked_examples.R
# Needs: install.packages("rsimsum")  (the run recorded in results/ used rsimsum 0.13.1, R 4.6.2);
#        data/cache/simcheck.csv from  uv run python scripts/export_csv.py
# Writes: results/r_by_hand_simcheck.csv, results/r_session_info.txt
# Then compare with pysiman:  uv run python scripts/compare_rsimsum.py
#
# Part A uses base R only. Every measure is a few lines, so the definitions are visible.
# Part B asks rsimsum for the same numbers and prints the largest difference to Part A.
# Part C explains the one place where rsimsum and siman differ: power with a per-repetition df.
lib <- Sys.getenv("RSIMSUM_LIB", unset = "")  # optional: a private library folder
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(rsimsum))

d <- read.csv("data/cache/simcheck.csv")   # dgm, rep, method, b (estimate), se, df; true value is 0
d$df[is.na(d$df)] <- Inf                   # Full and CCA have no df: Inf gives the normal quantile
true <- 0

# ---- Part A: by hand, base R only ---------------------------------------------------------------
by_hand <- function(x) {
  n <- nrow(x); e <- x$b - true
  empse <- sd(x$b)
  se2 <- x$se^2
  crit <- qt(0.975, x$df)                  # each repetition's own critical value (siman's rule)
  cover <- mean(abs(e) < crit * x$se)      # the interval b +- crit * se contains the true value
  power_df <- mean(abs(e / x$se) > crit)   # power with each repetition's df (siman, pysiman)
  power_norm <- mean(abs(e / x$se) > qnorm(0.975))  # power with normal quantiles (rsimsum 0.13.1)
  pm <- function(p) 100 * sqrt(p * (1 - p) / n)     # Monte Carlo SE of a proportion, in percent
  data.frame(
    measure = c("bias", "empse", "modelse", "cover", "power_per_rep_df", "power_normal"),
    r_by_hand = c(mean(e), empse, sqrt(mean(se2)), 100 * cover, 100 * power_df, 100 * power_norm),
    mcse = c(empse / sqrt(n),                          # bias: empse / sqrt(n)
             empse / sqrt(2 * (n - 1)),                # empse
             sqrt(var(se2) / (4 * n * mean(se2))),     # modelse (delta method on the mean of se^2)
             pm(cover), pm(power_df), pm(power_norm))
  )
}
parts <- split(d, list(d$dgm, d$method), drop = TRUE)
byh <- do.call(rbind, lapply(names(parts), function(k) {
  x <- parts[[k]]
  cbind(dgm = x$dgm[1], method = x$method[1], by_hand(x))
}))
rownames(byh) <- NULL
dir.create("results", showWarnings = FALSE)
write.csv(byh, "results/r_by_hand_simcheck.csv", row.names = FALSE)
cat("Part A: by-hand values for", nrow(byh), "dgm x method x measure cells\n")
print(subset(byh, dgm == "MAR" & method == "MI"), digits = 7)

# ---- Part B: the same measures from rsimsum ------------------------------------------------------
d$method <- factor(d$method, levels = c("Full", "CCA", "MI"))
s <- simsum(data = d, estvarname = "b", true = true, se = "se", methodvar = "method", ref = "Full",
            by = "dgm", df = "df", x = FALSE)
r <- summary(s, level = 0.95)$summ
pick <- function(stat, scale = 1) {
  x <- r[r$stat == stat, c("dgm", "method", "est", "mcse")]
  x$est <- x$est * scale; x$mcse <- x$mcse * scale; x
}
cmp <- list(bias = pick("bias"), empse = pick("empse"), modelse = pick("modelse"),
            cover = pick("cover", 100), power_normal = pick("power", 100))
worst <- sapply(names(cmp), function(m) {
  a <- merge(cmp[[m]], byh[byh$measure == m, ], by = c("dgm", "method"))
  stopifnot(nrow(a) == 9)
  max(abs(a$est - a$r_by_hand))
})
cat("\nPart B: largest |rsimsum - by hand| over 9 dgm x method cells\n")
print(signif(worst, 3))
stopifnot(all(worst < 1e-9))

# ---- Part C: the one real difference -------------------------------------------------------------
# rsimsum's power takes ONE df for all repetitions (control$power_df), so it cannot use the df
# column. siman and pysiman use each repetition's df. For Full and CCA the df is infinite, so both
# agree. For MI the df varies from about 10 to about 2 million, the critical value is larger than
# 1.96 in some repetitions, and the per-repetition power is lower (5.6 against 5.8 for MAR).
mi <- byh[byh$method == "MI" & byh$measure %in% c("power_per_rep_df", "power_normal"), ]
cat("\nPart C: MI power in percent, by hand with per-repetition df (siman, pysiman) and with normal quantiles (rsimsum)\n")
print(reshape(mi[, c("dgm", "measure", "r_by_hand")], idvar = "dgm", timevar = "measure", direction = "wide"),
      digits = 3, row.names = FALSE)

# ---- Part D: session --------------------------------------------------------------------------------
line <- paste("R", paste(R.version$major, R.version$minor, sep = "."), "| rsimsum", as.character(packageVersion("rsimsum")))
writeLines(c(line, R.version.string), "results/r_session_info.txt")
cat("\n", line, "\n")
