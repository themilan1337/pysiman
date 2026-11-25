"""`siman nestloop`: nested loop plot of one performance measure (Rücker & Schwarzer 2014)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .analyse import PerformanceMeasures

YLABELS = {
    "estreps": "Est. reps", "sereps": "SE reps", "bias": "Bias", "pctbias": "% bias", "mean": "Mean",
    "empse": "Empirical SE", "relprec": "% precision gain", "mse": "MSE", "rmse": "RMSE",
    "modelse": "Model SE", "ciwidth": "CI width", "relerror": "% error in SE", "cover": "Coverage", "power": "Power",
}  # fmt: skip
METHOD_COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]
REFLINE = {"bias": 0, "pctbias": 0, "relprec": 0, "relerror": 0}


def scenario_order(dgm_table: pd.DataFrame, dgmorder: list[str]) -> pd.DataFrame:
    """Rank dgm combinations: the first variable changes slowest; a leading '-' sorts it descending."""
    cols = [c.lstrip("-") for c in dgmorder]
    asc = [not c.startswith("-") for c in dgmorder]
    out = dgm_table.drop_duplicates().sort_values(cols, ascending=asc, kind="stable").reset_index(drop=True)
    out["_scenario"] = np.arange(1, len(out) + 1)
    return out


def nestloop(
    perf: PerformanceMeasures,
    measure: str | None = None,
    *,
    target=None,
    where=None,
    dgmorder: list[str] | None = None,
    stagger: float = 0.0,
    connect: str = "stairstep",
    refline: bool = True,
    dgsize: float = 0.35,
    dggap: float = 0.0,
    dginnergap: float = 3.0,
    dgreverse: bool = False,
    figsize: tuple[float, float] = (8.5, 5.2),
):
    """One nested loop plot: `measure` against the dgm scenarios, one line per method.

    Defaults follow siman nestloop: bias if a true value was set up, otherwise mean; stairstep joins;
    descriptor panel below the main panel with the slowest-changing dgm variable at the bottom.
    """
    sim = perf.sim
    measure = measure or ("bias" if sim.true else "mean")
    if measure not in perf.measures:
        raise ValueError(f"{measure!r} was not computed; have {perf.measures}")
    if not 0 < dgsize < 1 or not 0 <= dggap < 1:
        raise ValueError("dgsize must be in (0,1) and dggap in [0,1)")
    if target is None:
        if len(sim.targets) > 1:
            raise ValueError(f"one plot per target: pass target= one of {sim.targets}")
        target = sim.targets[0]
    d = perf.data[(perf.data.perfmeascode == measure) & (perf.data[sim.target] == target)]
    if where is not None:
        d = d[where(d) if callable(where) else where]
    order = list(dgmorder or sim.dgm)
    unknown = {c.lstrip("-") for c in order} - set(sim.dgm)
    if unknown:
        raise ValueError(f"surplus variables in dgmorder: {sorted(unknown)}")
    order += [c for c in sim.dgm if c not in {o.lstrip("-") for o in order}]  # left-out variables change fastest
    sc = scenario_order(d[sim.dgm], order)
    n_sc = len(sc)
    if n_sc < 2:
        raise ValueError("nestloop needs at least 2 dgms")
    d = d.merge(sc, on=sim.dgm)
    methods = [m for m in sim.methods if m in set(d[sim.method])]
    nm = len(methods)
    if nm == 1 and stagger:
        stagger = 0.0

    y = {
        m: d[d[sim.method] == m].set_index("_scenario")["estimate"].reindex(range(1, n_sc + 1)).to_numpy()
        for m in methods
    }
    allv = np.concatenate(list(y.values()))
    true_line = None
    if measure == "mean" and sim.true:
        true_line = d.drop_duplicates("_scenario").set_index("_scenario")["true"].reindex(range(1, n_sc + 1)).to_numpy()
        allv = np.concatenate([allv, true_line])
    ymin, ymax = np.nanmin(allv), np.nanmax(allv)
    if ymax <= ymin:
        ymin, ymax = ymin - 1, ymax + 1

    desc_vars = [c for c in order if d[c.lstrip("-")].nunique() > 1]
    desc_vars = [c.lstrip("-") for c in desc_vars]
    nd = len(desc_vars)
    frac = dgsize + dggap
    lmin = (ymin - frac * ymax) / (1 - frac)
    lmax = ymin - dggap * (ymax - lmin)
    step = (lmax - lmin) / ((dginnergap + 1) * max(nd, 1))

    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)
    edges = np.arange(n_sc + 1) + 0.5  # scenario i covers [i-0.5, i+0.5]
    xs = np.arange(1, n_sc + 1)

    def draw(vals, x_shift, **kw):
        if connect == "stairstep":
            ax.stairs(vals, edges + x_shift, baseline=None, **kw)
        else:
            ax.plot(xs + x_shift, vals, **kw)

    ref = REFLINE.get(measure, perf.level if measure == "cover" else None) if refline else None
    if ref is not None:
        ax.axhline(ref, color="0.75", lw=0.8, zorder=0)
    if true_line is not None:
        draw(true_line, 0, color="0.6", lw=3, label="True", zorder=1)
    for k, m in enumerate(methods, start=1):
        shift = stagger * (2 * k - 1 - nm) / (nm - 1) if stagger and nm > 1 else 0.0
        draw(y[m], shift, color=METHOD_COLORS[(k - 1) % len(METHOD_COLORS)], lw=1.4, label=str(m), zorder=2)

    text_x = 0.55
    for j, var in enumerate(desc_vars):
        jj = nd - 1 - j if dgreverse else j  # slowest-changing variable at the bottom unless reversed
        lv = sorted(d[var].unique())
        pos = {v: i for i, v in enumerate(lv)}
        per_sc = d.drop_duplicates("_scenario").set_index("_scenario")[var].reindex(xs)
        yy = (per_sc.map(pos).to_numpy() / (len(lv) - 1) + (dginnergap + 1) * jj) * step + lmin
        draw(yy, 0, color="0.25", lw=1.0, zorder=2)
        seen = list(dict.fromkeys(per_sc))
        label = f"{var} ({', '.join(f'{v:g}' if isinstance(v, int | float | np.number) else str(v) for v in seen)})"
        ax.text(
            text_x, ((dginnergap + 1) * jj + 2.2) * step + lmin, label, fontsize=7, va="bottom", ha="left", color="0.25"
        )

    ax.set_ylabel(YLABELS.get(measure, measure))
    ax.set_xlim(0.5, n_sc + 0.5)
    ax.set_xticks([])
    yt = [t for t in ax.get_yticks() if ymin - 1e-9 <= t <= ymax + 1e-9]
    ax.set_yticks(yt)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=nm + (true_line is not None), frameon=False, fontsize=8
    )
    ax.set_title(f"{YLABELS.get(measure, measure)}, target {target}", fontsize=10, loc="left")
    fig.pysiman_scenarios = sc  # kept so tests and callers can see the scenario order
    return fig
