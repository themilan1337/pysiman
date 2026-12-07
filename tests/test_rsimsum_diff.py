"""The committed R-versus-pysiman difference tables (results/diff_*.csv): read-only, no network, no R needed.

They are written by scripts/compare_rsimsum.py, which asserts the same things when it runs.
"""

from pathlib import Path

import pandas as pd
import pytest

RES = Path(__file__).resolve().parent.parent / "results"
COMPARABLE = {"estreps", "mean", "bias", "pctbias", "empse", "mse", "relprec", "modelse", "relerror", "cover", "power"}


@pytest.fixture(scope="module")
def tables():
    return {k: pd.read_csv(RES / f"diff_rsimsum_{k}.csv") for k in ("simcheck", "extended")}


@pytest.mark.parametrize("name,cells", [("simcheck", 9), ("extended", 108)])
def test_every_comparable_measure_is_present(tables, name, cells):
    t = tables[name]
    counts = t.groupby("perfmeascode").size()
    assert COMPARABLE | {"rmse"} == set(counts.index)
    assert (counts == cells).all()


def test_everything_agrees_except_mi_power_on_simcheck(tables):
    for name, t in tables.items():
        ok = ~((t.perfmeascode == "power") & (t.method == "MI") & (name == "simcheck"))
        d = t[ok & t.r_estimate.abs().ge(1e-8)]
        assert d.rel_diff.max() < 1e-6, name
        assert t[ok].abs_diff.max() < 1e-9, name
        m = t[ok & t.r_mcse.notna()]
        assert m.mcse_abs_diff.max() < 1e-6, name
    assert tables["extended"].r_mcse.notna().sum() == 960  # 1,188 values minus 108 means and 108 counts, no MCSE in R


def test_mi_power_differs_from_rsimsum_and_equals_r_by_hand_with_per_repetition_df(tables):
    p = pd.read_csv(RES / "diff_power_mi.csv").set_index("dgm")
    assert (p.rsimsum - p.pysiman).round(6).eq(0.2).all()  # 5.8 v 5.6, 5.5 v 5.3, 6.8 v 6.6
    assert (p.pysiman - p.r_by_hand_per_rep_df).abs().max() < 1e-9
    assert (p.rsimsum - p.r_by_hand_normal).abs().max() < 1e-9
    assert (p.pysiman - p.stata_printed).abs().max() < 0.05  # Stata prints one decimal
    s = tables["simcheck"]
    power = s[s.perfmeascode == "power"]
    assert (power[power.method != "MI"].abs_diff == 0).all()  # non-MI power cells are identical
    assert (power[power.method == "MI"].abs_diff > 0.1).all()
