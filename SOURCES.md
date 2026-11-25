# Sources

| What | URL | Used for |
| --- | --- | --- |
| siman repository (UCL), v1.1, 18 Dec 2025 | https://github.com/UCL/siman | help files `siman_analyse.sthlp`, `siman_zipplot.sthlp`, `siman_nestloop.sthlp`, `nestloop.sthlp`; `siman_zipplot.ado`, `siman_nestloop.ado`, `nestloop.ado` for behaviour (ranking, layout); `siman_examples.do` and `.log` |
| Stata output of siman | https://github.com/UCL/siman/blob/master/testing/test_table.log | the oracle: every measure and MC standard error on simcheck, 3 x 3 cells |
| Test data | https://github.com/UCL/siman/tree/master/testing/data (`simcheck.dta`, `extendedtestdata.dta`) | data for every result |
| simsum (Stata, SSC) | http://fmwww.bc.edu/repec/bocode/s/simsum.ado and `simsum.sthlp` | exact formulas, missing-value rules and MC standard errors (relprec uses the pairwise correlation, modelse the root mean of squared SEs, cover uses t with df where present) |
| rsimsum 0.13.1 (CRAN) | https://cran.r-project.org/package=rsimsum | second independent implementation, run in R 4.6.2 |
| rsimsum 0.13.1 run (R 4.6.2), 7 Dec 2026 | https://cran.r-project.org/web/packages/rsimsum/index.html | `r/worked_examples.R` and `r/rsimsum_check.R`; difference tables in `results/diff_*.csv` |
| rsimsum issue 35, 'Passing a column of p-values for calculating power' | https://github.com/ellessenne/rsimsum/issues/35 | the per-repetition df power request; the example from this repository is posted there |
| Gasparini 2018, rsimsum, JOSS 3(26):739, doi:10.21105/joss.00739 | https://doi.org/10.21105/joss.00739 | how rsimsum was described as software |
| Morris, White, Crowther 2019, Stat Med 38:2074, doi:10.1002/sim.8086 | https://doi.org/10.1002/sim.8086 | measure definitions, zip plot |
| Rücker, Schwarzer 2014, BMC Med Res Methodol 14:129, doi:10.1186/1471-2288-14-129 | https://doi.org/10.1186/1471-2288-14-129 | nested loop plot |
| White 2010, Stata J 10:369, doi:10.1177/1536867x1001000305 | https://doi.org/10.1177/1536867x1001000305 | simsum |
| White, Marley-Zagar, Morris 2026, siman, Stata J, doi:10.1177/1536867X261477504 | https://doi.org/10.1177/1536867X261477504 | the article that describes siman |
