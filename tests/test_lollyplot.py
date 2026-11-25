"""lollyplot: the numbers behind the picture (against Stata's printed output and a hand calculation), then the picture."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd
import pytest
import stata_log
from scipy.special import expit, logit
from scipy.stats import norm

import pysiman as ps
from pysiman.lollyplot import lolly_data

Z = norm.isf(0.025)


@pytest.fixture(scope="module")
def perf(simcheck):
    sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
    return ps.analyse(sim)


def test_default_measures_follow_siman(perf):
    assert list(lolly_data(perf).perfmeascode.unique()) == ["bias", "empse", "cover"]
    toy = pd.DataFrame({"rep": [1, 2, 3, 4] * 2, "method": ["A"] * 4 + ["B"] * 4, "b": [1.0, 2, 3, 5] * 2, "se": 0.5})
    no_true = ps.analyse(ps.setup(toy, rep="rep", method="method", est="b", se="se"))
    assert list(lolly_data(no_true).perfmeascode.unique()) == ["mean", "empse", "relerror"]
    no_se = ps.analyse(ps.setup(toy.drop(columns="se"), rep="rep", method="method", est="b", true=2))
    with pytest.raises(ValueError, match="requires se"):
        lolly_data(no_se)


def test_interval_is_estimate_plus_minus_z_mcse_of_stata_output(perf):
    """Stata's printed estimate and MCSE (7 digits) give the same brackets as pysiman's."""
    stata = stata_log.parse(stata_log.Path(__file__).resolve().parent.parent / "data/raw/test_table.log")
    d = lolly_data(perf, ["bias", "empse", "cover", "power", "relerror"])
    m = d.merge(stata, on=["dgm", "method", "perfmeascode"], suffixes=("", "_stata"))
    assert len(m) == len(d) == 45
    assert np.allclose(m.lci, m.estimate_stata - Z * m.mcse_stata, rtol=1e-4, atol=1e-5)
    assert np.allclose(m.uci, m.estimate_stata + Z * m.mcse_stata, rtol=1e-4, atol=1e-5)


def test_mclevel_changes_the_width(perf):
    d90 = lolly_data(perf, ["bias"], mclevel=90)
    assert np.allclose(d90.uci - d90.estimate, norm.isf(0.05) * d90.mcse)


def test_reference_values(perf):
    d = lolly_data(perf, ["bias", "empse", "cover", "power", "mean"], refpower=5)
    ref = d.groupby("perfmeascode").ref.agg(["min", "max"])
    assert ref.loc["bias"].tolist() == [0, 0]
    assert ref.loc["cover"].tolist() == [95, 95]
    assert ref.loc["power"].tolist() == [5, 5]
    assert ref.loc["mean"].tolist() == [0, 0]  # true value is 0 in simcheck
    assert d[d.perfmeascode == "empse"].ref.isna().all()  # no reference line for empirical SE
    assert lolly_data(perf, ["power"]).ref.isna().all()  # refpower defaults to off


def test_logit_interval_matches_hand_calculation_and_stays_inside_0_100(perf):
    d = lolly_data(perf, ["cover", "power"], logit=True)
    r = d[(d.perfmeascode == "power") & (d.dgm == "MAR") & (d.method == "MI")].iloc[0]
    p, se = r.estimate / 100, r.mcse / 100  # 5.6 and 0.727 per cent
    sd_logit = se / (p * (1 - p))  # delta method
    assert r.lci == pytest.approx(100 * expit(logit(p) - Z * sd_logit))
    assert r.uci == pytest.approx(100 * expit(logit(p) + Z * sd_logit))
    assert d.lci.min() > 0 and d.uci.max() < 100
    plain = lolly_data(perf, ["power"])
    assert (d[d.perfmeascode == "power"].lci.to_numpy() > plain.lci.to_numpy()).all()  # logit lifts the lower end


def test_logit_leaves_0_and_100_alone():
    d = pd.DataFrame({"rep": range(1, 6), "method": "A", "b": [1.0, 2.0, -1.0, 0.5, 3.0], "se": 0.001})
    perf = ps.analyse(ps.setup(d, rep="rep", method="method", est="b", se="se", true=0))
    r = lolly_data(perf, ["power"], logit=True).iloc[0]
    assert r.estimate == 100
    assert r.lci == r.uci == r.estimate


def test_reference_method_has_zero_relprec_and_counts_have_no_brackets(perf):
    d = lolly_data(perf, ["relprec", "estreps"])
    ref_method = d[(d.perfmeascode == "relprec") & (d.method == "Full")]
    assert (ref_method.estimate == 0).all()
    assert d[d.perfmeascode == "estreps"].lci.isna().all()


def test_where_subsets_dgms_and_non_varying_dgm_variables_are_dropped(extended):
    sim = ps.setup(extended, rep="rep", dgm=["beta", "pmiss", "mech"], target="estimand", method="method",
                   est="b", se="se", true="true")  # fmt: skip
    perf = ps.analyse(sim, ["bias", "cover"])
    with pytest.raises(ValueError, match="one plot per target"):
        lolly_data(perf)
    d = lolly_data(perf, target="effect", where=lambda t: (t.beta == 0) & (t.mech == "MCAR"))
    assert d.attrs["dgm"] == ["pmiss"]  # beta and mech no longer vary
    assert sorted(d._dgm.unique()) == sorted({f"{v:g}" for v in extended.pmiss.unique()})
    with pytest.raises(ValueError, match="no observations"):
        lolly_data(perf, target="effect", where=lambda t: t.beta == 99)


def test_figure_draws_the_analysed_values(perf):
    fig = ps.lollyplot(perf, ["bias", "empse", "cover"])
    panels = [a for a in fig.axes if a.get_visible() and a.get_subplotspec() is not None]
    assert len(panels) == 9  # 3 measures x 3 dgms
    d = fig.pysiman_data
    for i, code in enumerate(["bias", "empse", "cover"]):
        for j, dgm in enumerate(["MAR", "MCAR", "MNAR"]):
            ax = fig.axes[i * 3 + j]
            g = d[(d.perfmeascode == code) & (d.dgm == dgm)].set_index("method").loc[["Full", "CCA", "MI"]]
            markers = [ln for ln in ax.lines if ln.get_marker() == "o"]
            assert [ln.get_xdata()[0] for ln in markers] == pytest.approx(g.estimate.tolist())
            assert [ln.get_ydata()[0] for ln in markers] == [0, 1, 2]
            brackets = [t.get_position()[0] for t in ax.texts if t.get_text() in "()"]
            assert sorted(brackets) == pytest.approx(sorted([*g.lci, *g.uci]))
    assert fig.axes[0].get_title() == "dgm=MAR" and fig.axes[0].get_ylabel() == "Bias"


def test_labformat_none_removes_the_marker_labels(perf):
    with_labels = ps.lollyplot(perf, ["bias"])
    without = ps.lollyplot(perf, ["bias"], labformat="none")
    count = lambda f: sum(len(a.texts) for a in f.axes)
    assert count(with_labels) - count(without) == 9
