# Sources

| What | URL | Used for | How verified |
|---|---|---|---|
| siman repository (UCL), v1.1, 18 Dec 2025 | https://github.com/UCL/siman | help files `siman_analyse.sthlp`, `siman_zipplot.sthlp`, `siman_nestloop.sthlp`, `nestloop.sthlp`; `siman_zipplot.ado`, `siman_nestloop.ado`, `nestloop.ado` for behaviour (ranking, layout); `siman_examples.do` and `.log` | downloaded and read 10 Nov 2026 |
| Stata output of siman | https://github.com/UCL/siman/blob/master/testing/test_table.log | the oracle: every measure and MC standard error on simcheck, 3 x 3 cells | parsed by `tests/stata_log.py`, compared in `tests/test_analyse.py` |
| Test data | https://github.com/UCL/siman/tree/master/testing/data (`simcheck.dta`, `extendedtestdata.dta`) | data for every result | fetched at run time by `scripts/fetch_data.py`, not committed |
| simsum (Stata, SSC) | http://fmwww.bc.edu/repec/bocode/s/simsum.ado and `simsum.sthlp` | exact formulas, missing-value rules and MC standard errors (relprec uses the pairwise correlation, modelse the root mean of squared SEs, cover uses t with df where present) | read 10 Nov; numbers checked against Stata's output |
| rsimsum 0.13.1 (CRAN) | https://cran.r-project.org/package=rsimsum | second independent implementation, run in R 4.6.2 | `r/rsimsum_check.R`; CRAN has no package `simsum` or `nestloop` (pages return 404, 10 Nov) |
| Morris, White, Crowther 2019, Stat Med 38:2074, doi:10.1002/sim.8086 | https://doi.org/10.1002/sim.8086 | measure definitions, zip plot | exists in OpenAlex (W2775363893), authors checked (10 Nov 2026) |
| Rücker, Schwarzer 2014, BMC Med Res Methodol 14:129, doi:10.1186/1471-2288-14-129 | https://doi.org/10.1186/1471-2288-14-129 | nested loop plot | exists in OpenAlex (W2145019571) |
| White 2010, Stata J 10:369, doi:10.1177/1536867x1001000305 | https://doi.org/10.1177/1536867x1001000305 | simsum | exists in OpenAlex (W1566984036) |
| White, Marley-Zagar, Morris 2026, siman, Stata J, doi:10.1177/1536867X261477504 | https://doi.org/10.1177/1536867X261477504 | the article named in White's email signature | exists in OpenAlex (W7206182089); the article text was not read |

Every fact comes from the primary files listed above.
