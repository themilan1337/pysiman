"""Difference tables: pysiman against R's rsimsum (and against R written by hand), on siman's two test files.

Run after `Rscript r/rsimsum_check.R` and `Rscript r/worked_examples.R`:  uv run python scripts/compare_rsimsum.py
Writes results/diff_rsimsum_simcheck.csv, diff_rsimsum_extended.csv, diff_rsimsum_summary.csv, diff_power_mi.csv,
diff_lollyplot_simcheck.csv (needs `Rscript r/lollyplot_check.R` too).
Agreement means |pysiman - R| <= 1e-9 + 1e-6 * |R| for estimates and <= 1e-6 + 1e-6 * |R| for Monte Carlo SEs,
the tolerances of tests/test_analyse.py. Relative differences are left empty where |R| < 1e-8 (the reference
method's relative precision is 0 by definition, and R returns 2e-14 or so).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "tests"))
from fetch_data import fetch
from stata_log import parse

import pysiman as ps
from pysiman.lollyplot import lolly_data

RES = ROOT / "results"
RTOL, ATOL, ATOL_MCSE = 1e-6, 1e-9, 1e-6
NOT_IN_RSIMSUM = ["sereps", "ciwidth"]  # pctbias exists in rsimsum but is undefined where the true value is 0
POWER_NOTE = "explained: rsimsum power uses normal quantiles, siman uses each repetition's df"


def agree(r, p, atol=ATOL):
    """True where both are undefined or the values are within tolerance."""
    return (np.isnan(r) & np.isnan(p)) | (np.abs(p - r) <= atol + RTOL * np.abs(r))


def diff_table(py, r, by):
    py = py.copy()
    py["method"] = py["method"].astype(str)
    for c in by:  # float32 columns such as pmiss come back from R as 0.200000002980232
        if r[c].dtype.kind == "f" or py[c].dtype.kind == "f":
            r[c], py[c] = r[c].astype(float).round(3), py[c].astype(float).round(3)
    m = r.merge(py, on=[*by, "method", "perfmeascode"], suffixes=("_r", "_py"), how="left", validate="1:1")
    assert m.estimate_py.notna().sum() >= m.estimate_r.notna().sum()
    out = m[[*by, "method", "perfmeascode"]].copy()
    out["r_estimate"], out["py_estimate"] = m.estimate_r, m.estimate_py
    out["abs_diff"] = (m.estimate_py - m.estimate_r).abs()
    out["rel_diff"] = out.abs_diff / m.estimate_r.abs().where(m.estimate_r.abs() >= 1e-8)
    out.loc[out.abs_diff == 0, "rel_diff"] = 0.0
    out["r_mcse"], out["py_mcse"] = m.mcse_r, m.mcse_py
    out["mcse_abs_diff"] = (m.mcse_py - m.mcse_r).abs().where(m.mcse_r.notna())
    out["agrees"] = agree(m.estimate_r.to_numpy(), m.estimate_py.to_numpy())
    out["mcse_agrees"] = agree(m.mcse_r.to_numpy(), m.mcse_py.to_numpy(), ATOL_MCSE) | m.mcse_r.isna().to_numpy()
    return out


def with_rmse(r):
    """rsimsum has no rmse; derive it as sqrt(mse) (no MCSE)."""
    x = r[r.perfmeascode == "mse"].copy()
    x["perfmeascode"], x["estimate"], x["mcse"] = "rmse", np.sqrt(x.estimate), np.nan
    return pd.concat([r, x], ignore_index=True)


def summarise(name, t):
    rows = []
    for code, g in t.groupby("perfmeascode", sort=False):
        ok = g[g.agrees]
        bad = g[~g.agrees]
        has_mcse = g.r_mcse.notna()
        status = "agrees to 1e-6 relative"
        if ok.r_estimate.isna().all():
            status = "undefined in both (the true value is 0)"
        if len(bad):
            status = POWER_NOTE if code == "power" else "DIFFERS: not explained"
        rows.append(
            {
                "dataset": name, "measure": code, "cells": len(g), "cells_agree": len(ok), "cells_explained": len(bad),
                "max_abs_diff": ok.abs_diff.max(), "max_rel_diff": ok.rel_diff.max(),
                "mcse_cells": int(has_mcse.sum()), "max_mcse_abs_diff": g[g.mcse_agrees].mcse_abs_diff.max(), "status": status,
            }
        )  # fmt: skip
    return pd.DataFrame(rows)


# ---- simcheck.dta ----------------------------------------------------------------------------------
simcheck = pd.read_stata(fetch("simcheck.dta"))
sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
py1 = ps.analyse(sim).data
r1 = with_rmse(ps.from_rsimsum(pd.read_csv(RES / "rsimsum_simcheck.csv"), ["dgm"]))
t1 = diff_table(py1, r1, ["dgm"])

# ---- extendedtestdata.dta ----------------------------------------------------------------------------
by2 = ["beta", "pmiss", "mech", "estimand"]
e = pd.read_stata(fetch("extendedtestdata.dta"))
for c in e.select_dtypes("float32"):
    e[c] = e[c].astype("float64")
sim2 = ps.setup(e, rep="rep", dgm=by2[:3], target="estimand", method="method", est="b", se="se", true="true")
py2 = ps.analyse(sim2).data
r2 = with_rmse(ps.from_rsimsum(pd.read_csv(RES / "rsimsum_extended.csv"), by2))
t2 = diff_table(py2, r2, by2)

# ---- the one real difference: MI power -------------------------------------------------------------
byh = pd.read_csv(RES / "r_by_hand_simcheck.csv")
byh = byh[byh.method == "MI"].pivot(index="dgm", columns="measure", values=["r_by_hand", "mcse"])
stata = parse(fetch("test_table.log"))
stata = stata[(stata.perfmeascode == "power") & (stata.method == "MI")].set_index("dgm")
p = t1[(t1.perfmeascode == "power") & (t1.method == "MI")].set_index("dgm")
power_mi = pd.DataFrame(
    {
        "rsimsum": p.r_estimate, "pysiman": p.py_estimate, "stata_printed": stata.estimate,
        "r_by_hand_per_rep_df": byh[("r_by_hand", "power_per_rep_df")],
        "r_by_hand_normal": byh[("r_by_hand", "power_normal")],
        "rsimsum_mcse": p.r_mcse, "pysiman_mcse": p.py_mcse,
        "r_by_hand_per_rep_df_mcse": byh[("mcse", "power_per_rep_df")],
        "r_by_hand_normal_mcse": byh[("mcse", "power_normal")],
    }
).loc[["MCAR", "MAR", "MNAR"]]  # fmt: skip
# the explanation is checked here, not asserted in prose
assert (power_mi.pysiman - power_mi.r_by_hand_per_rep_df).abs().max() < 1e-9
assert (power_mi.rsimsum - power_mi.r_by_hand_normal).abs().max() < 1e-9
assert (power_mi.pysiman - power_mi.stata_printed).abs().max() < 0.05  # Stata prints one decimal
assert set(t1[~t1.agrees].method) == {"MI"} and set(t1[~t1.agrees].perfmeascode) == {"power"}
assert len(t1[~t1.agrees]) == 3 and len(t1[~t1.mcse_agrees]) == 3 and t2.agrees.all() and t2.mcse_agrees.all()
power_mi.reset_index().to_csv(RES / "diff_power_mi.csv", index=False)

# ---- lollyplot: the Monte Carlo intervals against R written by hand (r/lollyplot_check.R) -------------
rl = pd.read_csv(RES / "r_lollyplot_simcheck.csv").rename(columns={"measure": "perfmeascode"})
perf1 = ps.analyse(sim, ["bias", "empse", "cover", "power"])
parts = []
for logit in (False, True):
    py = lolly_data(perf1, ["bias", "empse", "cover", "power"], logit=logit)
    py["method"] = py["method"].astype(str)
    r = rl.rename(columns={"lci_logit": "r_lci", "uci_logit": "r_uci"} if logit else {"lci": "r_lci", "uci": "r_uci"})
    r = r[["dgm", "method", "perfmeascode", "estimate", "r_lci", "r_uci"]]
    m = r.merge(py, on=["dgm", "method", "perfmeascode"], validate="1:1")
    assert len(m) == 36  # 3 dgms x 3 methods x 4 measures
    t = pd.DataFrame(
        {
            "dgm": m.dgm, "method": m.method, "measure": m.perfmeascode, "logit": logit,
            "r_estimate": m.estimate_x, "py_estimate": m.estimate_y, "r_lci": m.r_lci, "py_lci": m.lci,
            "r_uci": m.r_uci, "py_uci": m.uci,
        }
    )  # fmt: skip
    t["max_abs_diff"] = t[["r_lci", "r_uci"]].sub(t[["py_lci", "py_uci"]].to_numpy()).abs().max(axis=1)
    parts.append(t)
lolly = pd.concat(parts, ignore_index=True)
assert lolly.max_abs_diff.max() < 1e-9 and (lolly.r_estimate - lolly.py_estimate).abs().max() < 1e-9
lolly.to_csv(RES / "diff_lollyplot_simcheck.csv", index=False)

# ---- write ---------------------------------------------------------------------------------------------
cols = [c for c in t1.columns if c not in ("agrees", "mcse_agrees")]
t1[cols].to_csv(RES / "diff_rsimsum_simcheck.csv", index=False)
t2[[c for c in t2.columns if c not in ("agrees", "mcse_agrees")]].to_csv(RES / "diff_rsimsum_extended.csv", index=False)
s = pd.concat([summarise("simcheck.dta", t1), summarise("extendedtestdata.dta", t2)], ignore_index=True)
missing = [
    {"dataset": d, "measure": m, "cells": 0, "cells_agree": 0, "cells_explained": 0, "mcse_cells": 0,
         "status": "not in rsimsum"}
    for d in ("simcheck.dta", "extendedtestdata.dta") for m in NOT_IN_RSIMSUM
]  # fmt: skip
s = pd.concat([s, pd.DataFrame(missing)], ignore_index=True)
s.to_csv(RES / "diff_rsimsum_summary.csv", index=False)

pd.set_option("display.width", 200)
print(s.to_string(index=False, float_format=lambda x: f"{x:.2e}"))
print()
print(power_mi.to_string(float_format=lambda x: f"{x:.3f}"))
print(f"\nlollyplot intervals vs R by hand: {len(lolly)} rows, largest difference {lolly.max_abs_diff.max():.1e}")
print(
    f"\nsimcheck: {len(t1)} cells, {int(t1.agrees.sum())} agree; extended: {len(t2)} cells, {int(t2.agrees.sum())} agree"
)
print(f"extended MCSE values compared: {int(t2.r_mcse.notna().sum())}, all agree: {bool(t2.mcse_agrees.all())}")
print(
    f"simcheck MCSE values compared: {int(t1.r_mcse.notna().sum())}, agree: {int((t1.r_mcse.notna() & t1.mcse_agrees).sum())}"
)
