"""zipplot and nestloop: the numbers behind the pictures, and that the pictures draw what the numbers say."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd
import pytest

import pysiman as ps
from pysiman.nestloop import scenario_order
from pysiman.zipplot import zip_data


def test_zip_data_ranks_non_coverers_on_top_and_matches_coverage():
    # 4 intervals with true 0 and SE 1: estimates 0, 0.5, 3 (misses), -4 (misses)
    d = pd.DataFrame({"rep": [1, 2, 3, 4], "method": "A", "b": [0, 0.5, 3, -4], "se": 1.0})
    sim = ps.setup(d, rep="rep", method="method", est="b", se="se", true=0)
    z = zip_data(sim, sim.data, level=95, coverlevel=95)
    assert list(z["est"]) == [-4, 3, 0.5, 0]  # most extreme z first
    assert list(z["covers"]) == [False, False, True, True]
    assert list(z["rank"]) == [75, 50, 25, 0]  # 100 * (1 - i/N)
    assert z["cover_pct"] == 50
    half = 1.959963984540054 * np.sqrt(0.25 / 4)
    assert z["cov_lb"] == pytest.approx(100 * (0.5 - half)) and z["cov_ub"] == pytest.approx(100 * (0.5 + half))


def test_zipplot_has_a_panel_per_cell_and_reports_the_same_coverage_as_analyse(simcheck):
    sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
    fig = zipplot_fig(sim)
    panels = [a for a in fig.axes if a.get_visible()]
    assert len(panels) == 9
    cover = ps.analyse(sim, ["cover"]).data.set_index(["dgm", "method"]).estimate
    for ax in panels:
        dgm, method = ax.get_title().split(" | ")
        text = next(t.get_text() for t in ax.texts)
        assert text == f"coverage {cover[(dgm, method)]:.1f}%"


def zipplot_fig(sim, **kw):
    return ps.zipplot(sim, **kw)


def test_scenario_order_slowest_first_and_descending_with_minus():
    t = pd.DataFrame({"a": [1, 1, 2, 2], "b": [10, 20, 10, 20]})
    assert scenario_order(t, ["a", "b"])[["a", "b"]].values.tolist() == [[1, 10], [1, 20], [2, 10], [2, 20]]
    assert scenario_order(t, ["-a", "b"])[["a", "b"]].values.tolist() == [[2, 10], [2, 20], [1, 10], [1, 20]]
    assert scenario_order(t, ["b", "a"])[["a", "b"]].values.tolist() == [[1, 10], [2, 10], [1, 20], [2, 20]]


def _step_values(fig):
    ax = fig.axes[0]
    return [p.get_data().values for p in ax.patches]


def test_nestloop_draws_the_analysed_values_in_scenario_order(extended):
    sim = ps.setup(extended, rep="rep", dgm=["beta", "pmiss", "mech"], target="estimand", method="method",
                   est="b", se="se", true="true")  # fmt: skip
    perf = ps.analyse(sim, ["empse"])
    fig = ps.nestloop(perf, "empse", target="effect")
    sc = fig.pysiman_scenarios
    assert len(sc) == 12 and sc.iloc[0].to_dict()["beta"] == 0 and sc.iloc[-1].to_dict()["beta"] == pytest.approx(0.5)
    steps = _step_values(fig)
    methods = ["CCA", "MeanImp", "Noadj"]
    assert [p.get_label() for p in fig.axes[0].patches[:3]] == methods
    d = perf.data[perf.data.estimand == "effect"].merge(sc, on=["beta", "pmiss", "mech"])
    for vals, m in zip(steps[:3], methods, strict=True):
        want = d[d.method == m].sort_values("_scenario").estimate.to_numpy()
        np.testing.assert_allclose(vals, want)
    # descriptor lines: 3 variables, each a staircase; the slowest (beta) changes at scenarios 5 and 9
    beta_line = steps[3]  # descriptors are drawn in dgm order: beta (slowest, bottom), pmiss, mech
    changes = np.flatnonzero(np.diff(beta_line)) + 2
    assert list(changes) == [5, 9]


def test_nestloop_refuses_one_dgm_and_ambiguous_targets(extended):
    sim = ps.setup(extended, rep="rep", dgm=["beta", "pmiss", "mech"], target="estimand", method="method",
                   est="b", se="se", true="true")  # fmt: skip
    perf = ps.analyse(sim, ["bias"])
    with pytest.raises(ValueError, match="one plot per target"):
        ps.nestloop(perf, "bias")
    with pytest.raises(ValueError, match="at least 2"):
        ps.nestloop(perf, "bias", target="effect", where=lambda d: (d.beta == 0) & (d.pmiss < 0.3) & (d.mech == "MCAR"))


def test_nestloop_refuses_unknown_dgmorder_variable(extended):
    sim = ps.setup(extended, rep="rep", dgm=["beta", "pmiss", "mech"], target="estimand", method="method",
                   est="b", se="se", true="true")  # fmt: skip
    with pytest.raises(ValueError, match="surplus"):
        ps.nestloop(ps.analyse(sim, ["bias"]), "bias", target="effect", dgmorder=["nope"])
