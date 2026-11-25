"""`siman zipplot`: zip plot of confidence-interval coverage (Morris, White & Crowther 2019)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from .analyse import _crit
from .simdata import SimResults

COVERS, NONCOVERS = "#0072B2", "#D55E00"  # Okabe-Ito blue and vermillion


def zip_data(sim: SimResults, g, level: float, coverlevel: float, ymin: float = 0.0):
    """Per-panel arrays: ranked intervals, coverage indicator, MC interval for coverage. Pure numpy, tested."""
    est = g[sim.est].to_numpy(float)
    if sim.lci:
        lci, uci = g[sim.lci].to_numpy(float), g[sim.uci].to_numpy(float)
    else:
        crit = _crit(g[sim.df].to_numpy(float) if sim.df else np.full(len(g), np.nan), level)
        se = g[sim.se].to_numpy(float)
        lci, uci = est - se * crit, est + se * crit
    true = g[sim.true].to_numpy(float)
    covers = (lci <= true) & (true <= uci)
    if sim.se:
        z = -np.abs(est - true) / g[sim.se].to_numpy(float)
    else:
        z = -np.abs(est - true) / np.abs(uci - lci)
    order = np.argsort(z, kind="stable")  # most extreme first, as Stata's sort
    n = len(g)
    rank = 100 * (1 - np.arange(1, n + 1) / n)
    cov = covers.mean()
    zc = stats.norm.isf((1 - coverlevel / 100) / 2)
    half = zc * np.sqrt(cov * (1 - cov) / n)
    return {
        "est": est[order], "lci": lci[order], "uci": uci[order], "covers": covers[order], "rank": rank,
        "true": float(true[0]), "cover_pct": 100 * cov, "cov_lb": 100 * (cov - half), "cov_ub": 100 * (cov + half),
    }  # fmt: skip


def zipplot(
    sim: SimResults,
    *,
    by: list[str] | None = None,
    where=None,
    level: float = 95.0,
    coverlevel: float = 95.0,
    ymin: float = 0.0,
    ncols: int | None = None,
    figsize: tuple[float, float] | None = None,
):
    """Draw one panel per dgm x target x method that varies in the data (siman's default `by`).

    `where` is a boolean mask or a callable on sim.data, applied before drawing (siman's `if`).
    """
    if sim.true is None or (sim.se is None and sim.lci is None):
        raise ValueError("zipplot needs true plus either se or lci and uci in setup")
    d = sim.data
    if where is not None:
        d = d[where(d) if callable(where) else where]
    d = d.dropna(subset=[sim.est])
    if by is None:
        by = [c for c in [*sim.dgm, sim.target, sim.method] if d[c].nunique() > 1]
    groups = list(d.groupby(by, sort=False, observed=True)) if by else [((), d)]
    n = len(groups)
    # layout: method across when it is the last `by`, else wrap at 3 columns
    ncols = ncols or (d[sim.method].nunique() if by and by[-1] == sim.method and n > 1 else min(n, 3))
    nrows = -(-n // ncols)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=figsize or (3.4 * ncols, 3.3 * nrows), squeeze=False, constrained_layout=True
    )
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax, (key, g) in zip(axes.flat, groups, strict=False):
        z = zip_data(sim, g, level, coverlevel, ymin)
        keep = z["rank"] >= ymin
        for cov_flag, color in ((False, NONCOVERS), (True, COVERS)):
            sel = keep & (z["covers"] == cov_flag)
            ax.hlines(z["rank"][sel], z["lci"][sel], z["uci"][sel], color=color, lw=1.2, alpha=0.35)
        ax.plot(z["est"][keep], z["rank"][keep], ".", ms=1.5, color="white", alpha=0.5)
        ax.plot([z["true"]] * 2, [ymin, 100], color="0.2", lw=0.8)
        xmin, xmax = np.nanmin(z["lci"][keep]), np.nanmax(z["uci"][keep])
        for y in (z["cov_lb"], z["cov_ub"]):
            ax.hlines(y, xmin, xmax, color="0.2", lw=0.8)
        ax.set_ylim(ymin, 100)
        ticks = [t for t in (5, 50, 75, 95) if t >= ymin]
        ax.set_yticks(ticks)
        ax.grid(axis="y", color="0.9")
        key = key if isinstance(key, tuple) else (key,)
        ax.set_title(" | ".join(map(str, key)) or "all", fontsize=9)
        ax.annotate(f"coverage {z['cover_pct']:.1f}%", (0.98, 0.02), xycoords="axes fraction", ha="right", fontsize=7.5)
        ax.set_xlabel(f"{level:g}% confidence intervals", fontsize=8)
        ax.set_ylabel("Centile", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.spines[["top", "right"]].set_visible(False)
    from matplotlib.lines import Line2D

    fig.legend(
        handles=[Line2D([], [], color=NONCOVERS, lw=2), Line2D([], [], color=COVERS, lw=2)],
        labels=["Non-coverers", "Coverers"], loc="outside lower center", ncol=2, frameon=False, fontsize=8,
    )  # fmt: skip
    return fig
