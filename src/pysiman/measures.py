"""Performance-measure names, as in `help siman analyse` (UCL/siman v1.1, 18 Dec 2025)."""

# siman code -> description (order is the order siman analyse reports them)
SIMAN_MEASURES = {
    "estreps": "Non-missing point estimates",
    "sereps": "Non-missing standard errors",
    "bias": "Bias in point estimate",
    "pctbias": "% bias in point estimate",
    "mean": "Average point estimate",
    "empse": "Empirical standard error",
    "relprec": "% precision gain relative to the reference method",
    "mse": "Mean squared error",
    "rmse": "Root mean squared error",
    "modelse": "RMS model-based standard error",
    "ciwidth": "Mean confidence interval width",
    "relerror": "Relative % error in standard error",
    "cover": "% coverage of nominal confidence interval",
    "power": "% power of the test of the null",
}

# siman uses estreps/sereps where simsum (Stata) uses bsims/sesims.
SIMSUM_ALIASES = {"bsims": "estreps", "sesims": "sereps"}

# siman code -> stat name in the R package rsimsum (summary()/tidy() output).
# None means rsimsum has no such statistic. rsimsum reports cover, power and rbias as proportions.
RSIMSUM_NAMES = {
    "estreps": "nsim",
    "sereps": None,
    "bias": "bias",
    "pctbias": "rbias",  # a proportion in rsimsum, a percentage in siman
    "mean": "thetamean",
    "empse": "empse",
    "relprec": "relprec",
    "mse": "mse",
    "rmse": None,
    "modelse": "modelse",
    "ciwidth": None,
    "relerror": "relerror",
    "cover": "cover",
    "power": "power",
}

NEEDS_TRUE = {"bias", "pctbias", "mse", "rmse", "cover"}
NEEDS_SE = {"sereps", "modelse", "relerror", "cover", "power", "ciwidth"}

RSIMSUM_PCT = {"cover", "power", "pctbias"}  # siman codes that rsimsum reports as proportions, not percentages
