# pysiman

A Python port of pieces of [siman](https://github.com/UCL/siman) by Ian White and colleagues (UCL), with thanks to Ian White for his comments. siman is a Stata package to explore, visualize and analyze the output of simulation studies (White, Marley-Zagar and Morris, Stata Journal 2026). pysiman is not an official UCL or siman project.

Written by Milan Gorislavets, with Kamilya Mukh. Licence: GPL-3.0-or-later, as siman.

## Install

Python 3.12 or newer. With [uv](https://docs.astral.sh/uv/):

```
git clone https://github.com/themilan1337/pysiman
cd pysiman
uv sync
```

or with pip: `pip install .` (dependencies: numpy, pandas, scipy, matplotlib).

## Usage

```python
import pysiman as ps

sim = ps.setup(
    df, rep="rep", dgm=["beta", "pmiss", "mech"], target="estimand", method="method", est="b", se="se", true="true"
)  # SimResults
perf = ps.analyse(sim)  # PerformanceMeasures (long table: estimate, mcse)
perf.table("empse", target="effect")  # dgm rows by method columns
ps.zipplot(sim)
ps.nestloop(perf, "empse", target="effect", stagger=0.05)
```

`df` is a long pandas data frame: one row per repetition, data-generating mechanism (dgm), target and method. A runnable example is `examples/quickstart.py`; `r/rsimsum_check.R` is an R script that runs rsimsum on the same data for comparison.

## What is ported

| Piece | File | siman counterpart |
|---|---|---|
| Simulation-results object | `src/pysiman/simdata.py` (`SimResults`, `setup`) | `siman setup` (rep, dgm, target, method, estimate, se, df, lci, uci, p, true) |
| Performance-measures object | `src/pysiman/analyse.py` (`PerformanceMeasures`, `analyse`) | `siman analyse`: all 14 measures with siman's codes (`estreps`, `sereps`, `bias`, `pctbias`, `mean`, `empse`, `relprec`, `mse`, `rmse`, `modelse`, `ciwidth`, `relerror`, `cover`, `power`), each with its Monte Carlo standard error except the two counts `estreps` and `sereps` (and `pctbias` where the true value is 0); `bsims` and `sesims` are accepted as aliases |
| Zip plot | `src/pysiman/zipplot.py` | `siman zipplot` (level, coverlevel, ymin, by) |
| Nested loop plot | `src/pysiman/nestloop.py` | `siman nestloop` / `nestloop` (dgmorder with `-` for descending, stagger, connect stairstep or ascending, descriptor panel, reference lines, true line for `mean`) |
| rsimsum reader | `src/pysiman/rsimsum_io.py` | reads the R package rsimsum's tidy output into siman's names and units |

pysiman follows siman's performance-measure names, which differ slightly from simsum's (`help siman analyse`).

## What is not ported

- `swarm`, `scatter`, `lollyplot`, `blandaltman`, `comparemethodsscatter`, `table`, `describe` and `import`. Data must already be long; siman's wide-format import is not ported.
- simsum's `robust` Monte Carlo standard errors (`modelsemethod`, `level`, `ref` and `null` are ported). The `true` value must be constant within a dgm and target. `if` is a boolean mask or a function (`where=`), not Stata syntax.
- Levels of `method` and `dgm` are sorted (or kept in the order of a pandas categorical); siman's `encode` order may differ in tables, never in values.
- The nested loop plot is not pixel-identical to Stata's: its layout constants (descriptor-panel size, label position) follow the Stata help and source.

## How results were checked against siman

pysiman was written from the siman and simsum help files, the published formulas (Morris, White and Crowther 2019, Table 6) and by reading the `.ado` source for behaviour. Checks, all reproducible with `uv run python scripts/run_all.py` and `uv run pytest -q`:

1. **Stata's own output.** `testing/test_table.log` in UCL/siman holds the output of `siman analyse` and `siman table` on `simcheck.dta` (3 missing-data mechanisms x 3 methods, 1,000 repetitions). The Python values match all 126 measure-by-cell entries, estimates and Monte Carlo standard errors, with a largest relative difference of 2.4e-05 for estimates and 4.1e-05 for Monte Carlo standard errors (Stata prints 7 digits and holds derived variables as floats; 117 estimates and 99 standard errors are numbers, the rest are missing in both). Per-measure table: `results/check_vs_stata.csv`.
2. **rsimsum.** On `extendedtestdata.dta` (12 dgms x 3 targets x 3 methods) all 1,188 values agree with rsimsum 0.13.1 (R 4.6.2) to 1e-06 or better, and so do the 960 Monte Carlo standard errors rsimsum reports. The same holds on `simcheck.dta` except for power of the MI method. rsimsum computes power with Gaussian critical values unless a single `power_df` is given (documented in `?simsum`, and an open feature request, rsimsum issue 35), while siman uses each repetition's df. MI power is 5.8, 5.5 and 6.8 per cent in rsimsum and 5.6, 5.3 and 6.6 in siman (MAR, MCAR, MNAR); Stata's printed table has 5.6, 5.3 and 6.6, so pysiman follows siman. For coverage on `simcheck.dta`, missing `df` is set to `Inf` for rsimsum, which otherwise counts a repetition with a missing df as not covering.
3. **The zip plot finds the errors siman's example inserts.** `siman_examples.do` in UCL/siman changes the data on purpose: a third of the MI standard errors halved, and the MNAR repetitions after the first 100 repeated. Reproducing that, MI coverage falls from 94.7, 94.4 and 93.4 per cent (MCAR, MAR, MNAR) to 85.4, 84.2 and 84.5, and the relative error in the model standard error goes to -17.2, -16.0 and -18.2 per cent. See `results/zipplot_simcheck_with_inserted_errors.png` next to `results/zipplot_simcheck.png`.

Only `simcheck.dta` has Stata's numbers to check against. The nested loop plot was not compared with a Stata drawing: its test checks that the lines drawn are the analysed values in the right scenario order and that the descriptor staircases change where the dgm variables change.

`results/` holds the output of the last run: performance tables as CSV, `rsimsum_*.csv` (rsimsum's output, written by `r/rsimsum_check.R`), the zip plot and the nested loop plots.

## Tests and data

```
uv run pytest -q                      # 13 tests
uv run python scripts/run_all.py      # recomputes everything in results/ (the R step runs only if Rscript is found)
```

The tests and `run_all.py` download `simcheck.dta`, `extendedtestdata.dta` and `test_table.log` from github.com/UCL/siman into `data/raw/` on first use (about 5 MB, git-ignored; the siman test data are not copied into this repository). The R step needs `install.packages("rsimsum")`.

## Sources

`SOURCES.md` lists every source and how it was verified.

## Licence

GPL-3.0-or-later; see `LICENSE`.
