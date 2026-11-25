"""analyse(): a hand-computed toy case, then two independent oracles (Stata's printed output, R's rsimsum)."""

import math
import statistics
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import stata_log

import pysiman as ps

ROOT = Path(__file__).resolve().parent.parent
RTOL, ATOL = 2e-5, 1e-6  # Stata printed 7 significant digits and computes derived variables in float


def toy():
    est = [1.0, 2.0, 3.0, 4.0]
    rows = [(i + 1, "A", e, 0.5) for i, e in enumerate(est)]
    rows += [(i + 1, "B", e + 1, 0.4) for i, e in enumerate(est)]
    return pd.DataFrame(rows, columns=["rep", "method", "b", "se"])


def test_toy_matches_hand_calculation():
    sim = ps.setup(toy(), rep="rep", method="method", est="b", se="se", true=2.0)
    t = ps.analyse(sim).data.set_index(["method", "perfmeascode"])
    a = lambda code: t.loc[("A", code)]
    sd = statistics.stdev([1, 2, 3, 4])
    assert a("estreps").estimate == 4
    assert a("bias").estimate == pytest.approx(0.5)
    assert a("bias").mcse == pytest.approx(sd / 2)
    assert a("pctbias").estimate == pytest.approx(25.0)
    assert a("empse").estimate == pytest.approx(sd)
    assert a("empse").mcse == pytest.approx(sd / math.sqrt(2 * 3))
    assert a("mse").estimate == pytest.approx((1 + 0 + 1 + 4) / 4)
    assert a("rmse").estimate == pytest.approx(math.sqrt(1.5))
    assert a("modelse").estimate == pytest.approx(0.5)  # RMS of identical SEs
    assert a("ciwidth").estimate == pytest.approx(2 * 1.959963984540054 * 0.5)
    assert a("relerror").estimate == pytest.approx(100 * (0.5 / sd - 1))
    assert a("cover").estimate == pytest.approx(25.0)  # only the estimate 2 covers 2 with half-width 0.98
    assert a("cover").mcse == pytest.approx(math.sqrt(25 * 75 / 4))
    assert a("power").estimate == pytest.approx(100.0)  # |est| >= 0.98 for all four
    # B has the same spread, so relative precision against ref A is 0; ref is A itself
    assert t.loc[("A", "relprec")].estimate == 0
    assert t.loc[("B", "relprec")].estimate == pytest.approx(0.0, abs=1e-9)


def test_missing_se_drops_the_estimate_and_counts_differ():
    d = toy()
    d.loc[0, "se"] = np.nan  # rep 1, method A
    t = ps.analyse(ps.setup(d, rep="rep", method="method", est="b", se="se", true=2.0)).data
    t = t.set_index(["method", "perfmeascode"]).estimate
    assert t[("A", "estreps")] == 3 and t[("A", "sereps")] == 3 and t[("B", "estreps")] == 4
    assert t[("A", "bias")] == pytest.approx(statistics.mean([2, 3, 4]) - 2)


def test_pctbias_is_missing_when_true_is_zero_and_names_follow_siman():
    sim = ps.setup(toy(), rep="rep", method="method", est="b", se="se", true=0)
    t = ps.analyse(sim, ["bsims", "sesims", "pctbias", "bias"]).data
    assert sorted(t.perfmeascode.unique()) == ["bias", "estreps", "pctbias", "sereps"]  # bsims -> estreps
    assert t[t.perfmeascode == "pctbias"].estimate.isna().all()


def test_measure_that_needs_a_missing_column_is_refused():
    sim = ps.setup(toy().drop(columns="se"), rep="rep", method="method", est="b")
    assert "cover" not in ps.analyse(sim).measures
    with pytest.raises(ValueError, match="cannot compute"):
        ps.analyse(sim, ["bias"])  # no true value either


def test_matches_stata_output_on_simcheck(simcheck):
    """All 14 measures x 9 cells x (estimate, MC standard error) against Stata's own printed numbers."""
    from fetch_data import fetch

    oracle = stata_log.parse(fetch("test_table.log"))
    sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
    mine = ps.analyse(sim).data.copy()
    mine["method"] = mine["method"].astype(str)
    m = oracle.merge(mine, on=["dgm", "method", "perfmeascode"], suffixes=("_stata", "_py"))
    assert len(m) == 126 == len(oracle)
    for kind in ("estimate", "mcse"):
        s, p = m[f"{kind}_stata"].to_numpy(), m[f"{kind}_py"].to_numpy()
        assert (np.isnan(s) == np.isnan(p)).all(), f"{kind}: missing values differ"
        ok = ~np.isnan(s)
        np.testing.assert_allclose(p[ok], s[ok], rtol=RTOL, atol=ATOL, err_msg=kind)


def _compare_rsimsum(py, r, by):
    py = py.copy()
    py["method"] = py["method"].astype(str)
    for c in by:  # float32 columns such as pmiss come back from R as 0.200000002980232
        if r[c].dtype.kind == "f" or py[c].dtype.kind == "f":
            r[c], py[c] = r[c].astype(float).round(3), py[c].astype(float).round(3)
    m = r.merge(py, on=[*by, "method", "perfmeascode"], suffixes=("_r", "_py"))
    assert len(m) == len(r)
    return m


def test_matches_rsimsum_on_extendedtestdata(extended):
    """1,188 measure values (12 dgms x 3 targets x 3 methods, 11 measures) against R's rsimsum 0.13.1."""
    by = ["beta", "pmiss", "mech", "estimand"]
    e = extended.copy()
    for c in e.select_dtypes("float32"):
        e[c] = e[c].astype("float64")
    sim = ps.setup(e, rep="rep", dgm=by[:3], target="estimand", method="method", est="b", se="se", true="true")
    r = ps.from_rsimsum(pd.read_csv(ROOT / "results" / "rsimsum_extended.csv"), by)
    m = _compare_rsimsum(ps.analyse(sim).data, r, by)
    assert len(m) == 1188
    a, b = m["estimate_r"].to_numpy(), m["estimate_py"].to_numpy()
    assert (np.isnan(a) == np.isnan(b)).all()  # same cells are undefined (pctbias with a true value of 0)
    np.testing.assert_allclose(b[~np.isnan(a)], a[~np.isnan(a)], rtol=1e-6, atol=1e-6)
    a, b = m["mcse_r"].to_numpy(), m["mcse_py"].to_numpy()
    ok = ~np.isnan(a)  # rsimsum gives no MC standard error for the mean, so only compare where it has one
    assert ok.sum() == 960  # 1,188 values minus the 108 means and 108 estreps counts, which have no MCSE in rsimsum
    np.testing.assert_allclose(b[ok], a[ok], rtol=1e-6, atol=1e-6)


def test_rsimsum_power_uses_normal_quantiles_so_it_differs_only_where_df_exists(simcheck):
    """rsimsum's power ignores the per-row df (control$power_df); siman/simsum use it. Stata's output agrees with us."""
    sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
    r = ps.from_rsimsum(pd.read_csv(ROOT / "results" / "rsimsum_simcheck.csv"), ["dgm"])
    m = _compare_rsimsum(ps.analyse(sim).data, r, ["dgm"])
    power = m[m.perfmeascode == "power"]
    assert (power[power.method != "MI"].estimate_r == power[power.method != "MI"].estimate_py).all()
    assert (power[power.method == "MI"].estimate_r > power[power.method == "MI"].estimate_py).all()
    rest = m[m.perfmeascode != "power"]
    np.testing.assert_allclose(rest.estimate_py, rest.estimate_r, rtol=1e-6, atol=1e-9)
