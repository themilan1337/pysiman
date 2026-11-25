# R worked example for the lollyplot: the Monte Carlo intervals that pysiman draws as brackets, by hand in base R.
# Run from the project folder:  Rscript r/lollyplot_check.R
# Needs: data/cache/simcheck.csv from  uv run python scripts/export_csv.py   (no package beyond base R)
# Writes: results/r_lollyplot_simcheck.csv
# Then compare with pysiman:  uv run python scripts/compare_rsimsum.py
#
# siman lollyplot draws each performance measure with a Monte Carlo interval, estimate +- z * MCSE, at level mclevel (95).
# With the logit option, power and coverage get their interval on the logit scale (delta method), so it stays inside 0 to 100:
#   logit(p) +- z * mcse / (est * (1 - est / 100)),  p = est / 100,  mapped back with 100 * invlogit().
# Here that is written out for bias, empirical SE, coverage and power on simcheck.dta, where the true value is 0.
d <- read.csv("data/cache/simcheck.csv")
d$df[is.na(d$df)] <- Inf
z <- qnorm(0.975)
invlogit <- function(x) 1 / (1 + exp(-x))

one <- function(x) {
  n <- nrow(x); e <- x$b
  crit <- qt(0.975, x$df)
  est <- c(bias = mean(e), empse = sd(x$b),
           cover = 100 * mean(abs(e) < crit * x$se), power = 100 * mean(abs(e / x$se) > crit))
  mcse <- c(bias = sd(e) / sqrt(n), empse = sd(x$b) / sqrt(2 * (n - 1)),
            cover = sqrt(est[["cover"]] * (100 - est[["cover"]]) / n), power = sqrt(est[["power"]] * (100 - est[["power"]]) / n))
  lci <- est - z * mcse; uci <- est + z * mcse
  lci_logit <- lci; uci_logit <- uci              # bias and empirical SE keep the normal interval
  for (m in c("cover", "power")) {
    step <- z * mcse[[m]] / (est[[m]] * (1 - est[[m]] / 100))
    lci_logit[[m]] <- 100 * invlogit(qlogis(est[[m]] / 100) - step)
    uci_logit[[m]] <- 100 * invlogit(qlogis(est[[m]] / 100) + step)
  }
  data.frame(measure = names(est), estimate = unname(est), mcse = unname(mcse), lci = unname(lci), uci = unname(uci),
             lci_logit = unname(lci_logit), uci_logit = unname(uci_logit))
}
parts <- split(d, list(d$dgm, d$method), drop = TRUE)
out <- do.call(rbind, lapply(parts, function(x) cbind(dgm = x$dgm[1], method = x$method[1], one(x))))
rownames(out) <- NULL
dir.create("results", showWarnings = FALSE)
write.csv(out, "results/r_lollyplot_simcheck.csv", row.names = FALSE)
cat("MI, MAR: Monte Carlo intervals by hand\n")
print(subset(out, dgm == "MAR" & method == "MI"), digits = 5, row.names = FALSE)
