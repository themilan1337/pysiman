"""`siman lollyplot`: lollipop plot of performance measures with Monte Carlo confidence intervals.

Follows `help siman lollyplot` and `siman_lollyplot.ado` (UCL/siman v1.1, 18 Dec 2025): one row of panels per
performance measure, one column per dgm, one line per method, a stem from the reference value to the estimate,
and the Monte Carlo interval drawn as parentheses around the marker.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from scipy import stats

from .analyse import PerformanceMeasures
from .nestloop import METHOD_COLORS, YLABELS

# siman's three label formats (Stata %12.4g, %6.1f, %6.0f) as Python format strings
LABFORMAT = ("{:.4g}", "{:.1f}", "{:.0f}")
PCT_LABELS = {"pctbias", "relprec", "power", "cover"}  # the ado lists "relerr", so relerror gets the numeric format
COUNT_LABELS = {"estreps", "sereps"}
REF_ZERO = {"bias", "pctbias", "relerror", "relprec"}


def default_measures(perf: PerformanceMeasures) -> list[str]:
    """bias, empse and cover; mean, empse and relerror without a true value; cover and relerror need se."""
    sim = perf.sim
    has_se = sim.se is not None
    if sim.true is not None:
        want = ["bias", "empse"] + ([] if not has_se else ["cover"])
    else:
        want = ["mean", "empse"] + ([] if not has_se else ["relerror"])
    return [m for m in want if m in perf.measures]


def lolly_data(
    perf: PerformanceMeasures,
    measures: list[str] | None = None,
    *,
    target=None,
    where=None,
    mclevel: float = 95.0,
    logit: bool = False,
    refpower: float | None = None,
    dgmshow: bool = False,
) -> pd.DataFrame:
    """The numbers behind the lollyplot: estimate, Monte Carlo interval (lci, uci) and reference value per
    dgm x method x measure, for one target. Pure pandas, tested."""
    sim = perf.sim
    measures = list(measures) if measures else default_measures(perf)
    bad = [m for m in measures if m not in perf.measures]
    if bad:
        raise ValueError(f"performance measures not computed: {bad}; have {perf.measures}")
    if sim.se is None:
        raise ValueError("lollyplot requires se in setup")
    if target is None:
        if len(sim.targets) > 1:
            raise ValueError(f"one plot per target: pass target= one of {sim.targets}")
        target = sim.targets[0]
    d = perf.data[perf.data[sim.target] == target]
    if where is not None:
        d = d[where(d) if callable(where) else where]
    if d.empty:
        raise ValueError("no observations: `where` may use only dgm, target and method variables")
    d = d[d.perfmeascode.isin(measures)].copy()
    d["_pm"] = d.perfmeascode.map({m: i for i, m in enumerate(measures)})
    dgm = list(sim.dgm) if dgmshow else [c for c in sim.dgm if d[c].nunique() > 1]
    d["_dgm"] = list(zip(*(d[c] for c in dgm))) if dgm else [()] * len(d)
    d["_dgm"] = d["_dgm"].map(
        lambda t: " ".join(f"{v:g}" if isinstance(v, int | float | np.number) else str(v) for v in t)
    )
    levels = d[dgm].drop_duplicates().sort_values(dgm) if dgm else d[[]].drop_duplicates()
    order = {k: i for i, k in enumerate(d.loc[levels.index, "_dgm"])}
    d["_col"] = d["_dgm"].map(order) if dgm else 0

    est = d.estimate.where((d.perfmeascode != "relprec") | d.estimate.notna(), 0.0)  # reference method: 0
    d["estimate"] = est
    z = stats.norm.isf((1 - mclevel / 100) / 2)
    d["lci"], d["uci"] = d.estimate - z * d.mcse, d.estimate + z * d.mcse
    if logit:  # power and coverage on the logit scale, so the interval stays inside 0 to 100
        e, s = d.estimate, d.mcse
        lg = d.perfmeascode.isin(["power", "cover"]) & (e > 0) & (e < 100)
        ei, si = e.where(lg), s.where(lg)  # only 0 < estimate < 100 has a logit
        step = z * si / (ei * (1 - ei / 100))
        base = np.log((ei / 100) / (1 - ei / 100))
        d.loc[lg, "lci"] = (100 / (1 + np.exp(-(base - step))))[lg]
        d.loc[lg, "uci"] = (100 / (1 + np.exp(-(base + step))))[lg]
        edge = d.perfmeascode.isin(["power", "cover"]) & e.isin([0, 100])
        d.loc[edge, ["lci", "uci"]] = np.column_stack([e[edge], e[edge]])

    ref = pd.Series(np.nan, index=d.index)
    ref[d.perfmeascode.isin(REF_ZERO)] = 0.0
    ref[d.perfmeascode == "cover"] = perf.level
    if refpower is not None:
        ref[d.perfmeascode == "power"] = refpower
    if (d.perfmeascode == "mean").any() and sim.true is not None:
        ref[d.perfmeascode == "mean"] = d.loc[d.perfmeascode == "mean", "true"]
    d["ref"] = ref
    keep = [*dgm, sim.method, "perfmeascode", "estimate", "mcse", "lci", "uci", "ref", "_pm", "_col", "_dgm"]
    out = d[keep].sort_values(["_pm", "_col", sim.method], kind="stable").reset_index(drop=True)
    out.attrs["target"] = target
    out.attrs["dgm"] = dgm  # the dgm variables that vary, which label the columns
    return out


def _label(code: str, value: float, fmt) -> str:
    kind = 1 if code in PCT_LABELS else 2 if code in COUNT_LABELS else 0
    return fmt[kind].format(value)


def lollyplot(
    perf: PerformanceMeasures,
    measures: list[str] | None = None,
    *,
    target=None,
    where=None,
    mclevel: float = 95.0,
    logit: bool = False,
    refpower: float | None = None,
    labformat: tuple[str, str, str] | str = LABFORMAT,
    colors: list[str] | None = None,
    dgmshow: bool = False,
    figsize: tuple[float, float] | None = None,
):
    """One figure for one target: a row of panels per measure, a column per dgm, a line per method.

    `labformat` is three Python format strings (numeric, percentage and count measures) or "none".
    The figure keeps its numbers in `fig.pysiman_data`.
    """
    sim = perf.sim
    d = lolly_data(perf, measures, target=target, where=where, mclevel=mclevel, logit=logit, refpower=refpower,
                   dgmshow=dgmshow)  # fmt: skip
    pms = [perf_code for _, perf_code in sorted(d[["_pm", "perfmeascode"]].drop_duplicates().itertuples(index=False))]
    cols = d[["_col", "_dgm"]].drop_duplicates().sort_values("_col")
    methods = [m for m in sim.methods if m in set(d[sim.method])]
    nm, nr, nc = len(methods), len(pms), len(cols)
    colors = colors or METHOD_COLORS
    fmt = labformat
    dgm_vars = d.attrs["dgm"]
    fig, axes = plt.subplots(
        nr, nc, figsize=figsize or (2.9 * nc + 1.6, 1.5 * nr + 1.0), squeeze=False, constrained_layout=True
    )
    for i, code in enumerate(pms):
        for j, dgm_label in zip(cols._col, cols._dgm, strict=True):
            ax = axes[i, j]
            g = d[(d.perfmeascode == code) & (d._col == j)]
            vals = np.concatenate([g.estimate, g.lci, g.uci, g.ref.dropna()])
            vals = vals[~np.isnan(vals)]
            lo, hi = (vals.min(), vals.max()) if len(vals) else (0.0, 1.0)
            pad = (hi - lo) * 0.14 or 0.5
            if g.ref.notna().any():
                ax.axvline(g.ref.dropna().iloc[0], color="0.6", lw=0.9, ls="--", zorder=0)
            for k, m in enumerate(methods):
                r = g[g[sim.method] == m]
                if r.empty:
                    continue
                r = r.iloc[0]
                c = colors[k % len(colors)]
                if not np.isnan(r.ref):
                    ax.hlines(k, r.ref, r.estimate, color=c, lw=1.4, zorder=2)
                ax.plot(r.estimate, k, "o", mfc="white", mec=c, mew=1.4, ms=6, zorder=3)
                if not np.isnan(r.lci):
                    ax.text(r.lci, k, "(", color=c, ha="center", va="center", fontsize=9)
                    ax.text(r.uci, k, ")", color=c, ha="center", va="center", fontsize=9)
                if fmt != "none" and not np.isnan(r.estimate):
                    ax.text(r.estimate, k - 0.22, _label(code, r.estimate, fmt), color=c, ha="center", va="bottom",
                            fontsize=7)  # fmt: skip
            ax.set_xlim(lo - pad, hi + pad)
            ax.set_ylim(nm - 1 + 0.6, -0.6)  # first method at the top, as siman reverses the y scale
            ax.set_yticks([])
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(labelsize=7)
            if i == 0:
                ax.set_title(f"{dgm_vars[0]}={dgm_label}" if len(dgm_vars) == 1 else dgm_label, fontsize=9)
            if j == 0:
                ax.set_ylabel(YLABELS.get(code, code), fontsize=9)
    handles = [
        plt.Line2D([], [], marker="o", ls="-", mfc="white", mec=colors[k % len(colors)], color=colors[k % len(colors)])
        for k in range(nm)
    ]
    fig.legend(handles, [str(m) for m in methods], loc="outside right center", frameon=False, fontsize=8)
    which = f"Target {d.attrs['target']}; " if len(sim.targets) > 1 else ""
    fig.suptitle(f"{which}brackets are {mclevel:g}% Monte Carlo intervals", fontsize=8, x=0.01, ha="left")
    fig.pysiman_data = d
    return fig
