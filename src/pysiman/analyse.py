"""`siman analyse`: performance measures and their Monte Carlo standard errors.

Formulas follow Morris, White & Crowther (2019, Stat Med 38:2074) Table 6 and the way
simsum (White 2010, Stata J 10:369) computes them, including its handling of missing values.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from .measures import (
    NEEDS_SE,
    NEEDS_TRUE,
    SIMAN_MEASURES,
    SIMSUM_ALIASES,
)
from .simdata import SimResults


@dataclass
class PerformanceMeasures:
    """Long table of performance measures: one row per dgm x target x method x measure."""

    data: pd.DataFrame  # dgm cols, target, method, true, perfmeascode, estimate, mcse
    sim: SimResults
    measures: list[str]
    level: float
    ref: object
    null: float

    def table(self, code: str, target=None) -> pd.DataFrame:
        """Estimates of one measure, dgm rows by method columns."""
        d = self.data[self.data.perfmeascode == code]
        if target is not None:
            d = d[d[self.sim.target] == target]
        idx = [*self.sim.dgm] + ([self.sim.target] if len(self.sim.targets) > 1 and target is None else [])
        t = d.pivot_table(index=idx, columns=self.sim.method, values="estimate", observed=True, dropna=False)
        return t.reindex(columns=[m for m in self.sim.methods if m in t.columns])


def _crit(df, level: float) -> np.ndarray:
    a = (1 - level / 100) / 2
    out = np.full(len(df), stats.norm.isf(a))
    ok = ~np.isnan(df)
    out[ok] = stats.t.isf(a, df[ok])  # missing df gives a normal interval, as in simsum
    return out


def _sd(x: np.ndarray) -> float:
    x = x[~np.isnan(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def _mean(x: np.ndarray) -> float:
    x = x[~np.isnan(x)]
    return float(x.mean()) if len(x) else np.nan


def available_measures(sim: SimResults) -> list[str]:
    has_ci = sim.lci is not None
    out = []
    for m in SIMAN_MEASURES:
        if m in NEEDS_TRUE and sim.true is None:
            continue
        if m in NEEDS_SE and sim.se is None and not (has_ci and m in {"cover", "power", "ciwidth"}):
            continue
        if m == "power" and sim.se is None and sim.p is None and not has_ci:
            continue
        if m in {"sereps", "modelse", "relerror"} and sim.se is None:
            continue
        out.append(m)
    return out


def analyse(
    sim: SimResults,
    measures: list[str] | None = None,
    *,
    level: float = 95.0,
    ref=None,
    modelsemethod: str = "rmse",
    null: float = 0.0,
) -> PerformanceMeasures:
    """Compute performance measures for every dgm x target x method.

    `measures=None` means all that the columns allow (siman's default). `ref` is the reference
    method for relprec (default: the first method). `level` is for cover, power and ciwidth.
    """
    avail = available_measures(sim)
    if measures is None:
        measures = avail
    else:
        measures = [SIMSUM_ALIASES.get(m, m) for m in measures]
        bad = [m for m in measures if m not in SIMAN_MEASURES]
        if bad:
            raise ValueError(f"unknown performance measures: {bad}")
        missing = [m for m in measures if m not in avail]
        if missing:
            raise ValueError(f"cannot compute {missing}: needs true() or se()/lci()+uci() in setup")
        measures = [m for m in SIMAN_MEASURES if m in measures]  # siman's order
    if modelsemethod not in {"rmse", "mean"}:
        raise ValueError("modelsemethod must be 'rmse' or 'mean'")
    ref = sim.methods[0] if ref is None else ref
    if ref not in sim.methods:
        raise ValueError(f"ref {ref!r} is not a method")

    d = sim.data
    rows = []
    for key, g in d.groupby([*sim.dgm, sim.target], sort=False, observed=True):
        key = key if isinstance(key, tuple) else (key,)
        true = np.nan
        if sim.true is not None:
            tv = g[sim.true].dropna().unique()
            if len(tv) > 1:
                raise ValueError(f"true value varies within dgm/target {key}: {list(tv)}")
            true = float(tv[0]) if len(tv) else np.nan
        per = {}
        for m, gm in g.groupby(sim.method, sort=False, observed=True):
            per[m] = _one_method(sim, gm, true, measures, level, modelsemethod, null)
        if "relprec" in measures:
            _add_relprec(sim, g, per, ref)
        for m, res in per.items():
            for code in measures:
                est, mcse = res[code]
                rows.append((*key, m, true, code, est, mcse))
    cols = [*sim.dgm, sim.target, sim.method, "true", "perfmeascode", "estimate", "mcse"]
    out = pd.DataFrame(rows, columns=cols)
    out[sim.method] = pd.Categorical(out[sim.method], categories=sim.methods, ordered=True)
    return PerformanceMeasures(out, sim, measures, level, ref, null)


def _one_method(sim, g, true, measures, level, modelsemethod, null):
    est = g[sim.est].to_numpy(float)
    se = g[sim.se].to_numpy(float) if sim.se else None
    if se is not None:  # simsum: an estimate with a missing SE is treated as missing
        est = np.where(np.isnan(se), np.nan, est)
    ok = ~np.isnan(est)
    n = int(ok.sum())
    dfv = g[sim.df].to_numpy(float) if sim.df else np.full(len(g), np.nan)
    crit = _crit(dfv, level)
    lci = g[sim.lci].to_numpy(float) if sim.lci else None
    uci = g[sim.uci].to_numpy(float) if sim.uci else None
    r: dict[str, tuple[float, float]] = {"estreps": (float(n), np.nan)}
    nan = np.nan
    if "sereps" in measures:
        r["sereps"] = (float(np.sum(~np.isnan(se))), nan)
    e = est[ok]
    if "bias" in measures or "pctbias" in measures:
        b = e - true
        r["bias"] = (b.mean(), _sd(b) / np.sqrt(n))
        # true == 0 divides by zero: simsum leaves pctbias missing
        r["pctbias"] = (100 * b.mean() / true, 100 * _sd(b) / np.sqrt(n) / abs(true)) if true != 0 else (nan, nan)
    if "mean" in measures:
        r["mean"] = (e.mean(), _sd(e) / np.sqrt(n))
    empse = _sd(est)
    r["empse"] = (empse, empse / np.sqrt(2 * (n - 1)) if n > 1 else nan)
    if "mse" in measures or "rmse" in measures:
        sq = (e - true) ** 2
        mse = sq.mean()
        r["mse"] = (mse, _sd(sq) / np.sqrt(n))
        r["rmse"] = (np.sqrt(mse), _sd(sq) / (2 * np.sqrt(n) * np.sqrt(mse)))
    if se is not None and ("modelse" in measures or "relerror" in measures):
        var = se**2
        nse = int(np.sum(~np.isnan(se)))
        if modelsemethod == "rmse":
            vm = _mean(var)
            mse_ = (np.sqrt(vm), _sd(var) / np.sqrt(4 * nse * vm))
        else:
            mse_ = (_mean(se), _sd(se) / np.sqrt(nse))
        r["modelse"] = mse_
        ratio = mse_[0] / empse
        r["relerror"] = (
            100 * (ratio - 1),
            100 * ratio * np.sqrt((mse_[1] / mse_[0]) ** 2 + (r["empse"][1] / empse) ** 2),
        )
    if "ciwidth" in measures:
        w = (uci - lci) if lci is not None else 2 * crit * se
        r["ciwidth"] = (_mean(w), _sd(w) / np.sqrt(n))
    for code in ("cover", "power"):
        if code not in measures:
            continue
        if code == "cover":
            if lci is not None:
                ind = np.where(np.isnan(lci) | np.isnan(uci), np.nan, ((lci <= true) & (true <= uci)).astype(float))
            else:
                ind = np.where(np.isnan(est) | np.isnan(se), np.nan, (np.abs(est - true) < crit * se).astype(float))
        elif sim.p is not None:
            p = g[sim.p].to_numpy(float)
            ind = np.where(np.isnan(p), np.nan, (p < 1 - level / 100).astype(float))
        elif lci is not None:
            ind = np.where(np.isnan(lci) | np.isnan(uci), np.nan, ((lci > null) | (null > uci)).astype(float))
        else:
            ind = np.where(np.isnan(est) | np.isnan(se), np.nan, (np.abs(est - null) >= crit * se).astype(float))
        k = int(np.sum(~np.isnan(ind)))
        pct = 100 * _mean(ind)
        r[code] = (pct, np.sqrt(pct * (100 - pct) / k) if k > 1 else nan)
    return r


def _add_relprec(sim, g, per, ref):
    """relprec needs the pairs of estimates (same repetition) for the MC standard error."""
    wide = g.pivot(index=sim.rep, columns=sim.method, values=sim.est)
    for m, res in per.items():
        if m == ref:
            res["relprec"] = (0.0, 0.0)
            continue
        ratio2 = per[ref]["empse"][0] / res["empse"][0]
        pair = wide[[ref, m]].dropna()
        corr = np.corrcoef(pair[ref], pair[m])[0, 1] if len(pair) > 2 else np.nan
        mcse = 200 * ratio2**2 * np.sqrt((1 - corr**2) / (len(pair) - 1))
        res["relprec"] = (100 * (ratio2**2 - 1), mcse)
