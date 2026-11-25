"""One command from a clean checkout:  uv run python scripts/run_all.py

Downloads the public siman test data, computes every performance measure, draws the charts into results/,
and writes the comparisons against Stata's printed output and against rsimsum there too.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests"))
from fetch_data import fetch
from stata_log import parse

import pysiman as ps

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RES.mkdir(exist_ok=True)

simcheck = pd.read_stata(fetch("simcheck.dta"))
ext = pd.read_stata(fetch("extendedtestdata.dta"))
for c in ext.select_dtypes("float32"):
    ext[c] = ext[c].astype("float64")  # exact widening

# 1. simcheck (3 missing-data mechanisms x 3 methods, 1,000 repetitions, true value 0)
sim = ps.setup(simcheck, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
perf = ps.analyse(sim)
perf.data.to_csv(RES / "simcheck_performance.csv", index=False)
ps.zipplot(sim).savefig(RES / "zipplot_simcheck.png", dpi=130)
ps.lollyplot(perf, ["bias", "empse", "cover", "power"], refpower=5, logit=True).savefig(
    RES / "lollyplot_simcheck.png", dpi=130
)

# 2. the same data with the two errors that siman_examples.do (UCL/siman) inserts on purpose
bad = simcheck.copy()
for c in ("b", "se", "df"):
    bad[c] = bad[c].astype("float64")
mnar = (bad.dgm == "MNAR") & (bad.rep > 100)
for c in ("b", "se", "df"):  # Stata copies from 300 rows up, in order, so rep r > 100 repeats rep ((r-1) mod 100)+1
    src = bad[(bad.dgm == "MNAR") & (bad.rep <= 100)].set_index(["rep", "method"])[c]
    keys = pd.MultiIndex.from_frame(bad.loc[mnar, ["rep", "method"]].assign(rep=lambda d: (d.rep - 1) % 100 + 1))
    bad.loc[mnar, c] = src.reindex(keys).to_numpy()
small = (bad.method == "MI") & (bad.rep % 3 == 0)
bad.loc[small, "se"] = bad.loc[small, "se"] / 2  # one in three SEs too small for MI
sim_bad = ps.setup(bad, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
perf_bad = ps.analyse(sim_bad, ["estreps", "bias", "empse", "modelse", "relerror", "cover"])
perf_bad.data.to_csv(RES / "simcheck_with_inserted_errors_performance.csv", index=False)
ps.zipplot(sim_bad).savefig(RES / "zipplot_simcheck_with_inserted_errors.png", dpi=130)

# 3. extendedtestdata (12 dgms x 3 targets x 3 methods): nested loop plots for the treatment effect
by = ["beta", "pmiss", "mech"]
sim2 = ps.setup(ext, rep="rep", dgm=by, target="estimand", method="method", est="b", se="se", true="true")
perf2 = ps.analyse(sim2)
perf2.data.to_csv(RES / "extended_performance.csv", index=False)
for m in ("empse", "bias", "cover", "relerror"):
    fig = ps.nestloop(perf2, m, target="effect", stagger=0.05 if m != "cover" else 0.0)
    fig.savefig(RES / f"nestloop_extended_effect_{m}.png", dpi=130)
perf2_small = ps.analyse(
    sim2, ["bias", "empse", "cover"]
)  # MNAR with 40% missing: the 3 effect sizes (beta) x 3 methods
ps.lollyplot(perf2_small, target="effect", where=lambda t: (t.mech == "MNAR") & (t.pmiss > 0.3)).savefig(
    RES / "lollyplot_extended_effect.png", dpi=130
)

# 4. checks: Stata's printed output and rsimsum (R) on the same data
oracle = parse(fetch("test_table.log"))
mine = perf.data.assign(method=perf.data.method.astype(str))
m = oracle.merge(mine, on=["dgm", "method", "perfmeascode"], suffixes=("_stata", "_py"))
assert len(m) == 126
rows = []
for code, g in m.groupby("perfmeascode", sort=False):
    ok = g.estimate_stata.notna()
    rel = (g.estimate_py - g.estimate_stata).abs()[ok] / g.estimate_stata.abs()[ok].clip(lower=1e-3)
    okm = g.mcse_stata.notna()
    relm = (g.mcse_py - g.mcse_stata).abs()[okm] / g.mcse_stata.abs()[okm].clip(lower=1e-3)
    rows.append(
        (code, int(ok.sum()), rel.max() if ok.any() else np.nan, int(okm.sum()), relm.max() if okm.any() else np.nan)
    )
stata = pd.DataFrame(
    rows, columns=["measure", "cells_compared", "max_rel_diff_estimate", "mcse_cells", "max_rel_diff_mcse"]
)
stata.to_csv(RES / "check_vs_stata.csv", index=False)

subprocess.run([sys.executable, str(ROOT / "scripts" / "export_csv.py")], check=True, cwd=ROOT)
if shutil.which("Rscript"):
    r_ok = subprocess.run(
        ["Rscript", str(ROOT / "r" / "rsimsum_check.R")], cwd=ROOT, capture_output=True, text=True, check=False
    )
    r_line = (
        r_ok.stdout.strip().splitlines()[-1]
        if r_ok.returncode == 0
        else f"R step not run here: {r_ok.stderr.strip()[-200:]}"
    )
    if r_ok.returncode == 0:  # worked examples by hand in R, then the difference tables against pysiman
        for script in ("worked_examples.R", "lollyplot_check.R"):
            subprocess.run(["Rscript", str(ROOT / "r" / script)], cwd=ROOT, check=True, capture_output=True)
        subprocess.run([sys.executable, str(ROOT / "scripts" / "compare_rsimsum.py")], cwd=ROOT, check=True)
else:
    r_line = "R step not run here: Rscript not found"
summary = {
    "stata_cells": len(m),
    "stata_max_rel_diff_estimate": float(stata.max_rel_diff_estimate.max()),
    "stata_max_rel_diff_mcse": float(stata.max_rel_diff_mcse.max()),
    "r_step": r_line,
    "mi_cover_clean": perf.data.query("perfmeascode=='cover' and method=='MI'").set_index("dgm").estimate.round(1).to_dict(),
    "mi_cover_with_errors": perf_bad.data.query("perfmeascode=='cover' and method=='MI'").set_index("dgm").estimate.round(1).to_dict(),
    "mi_relerror_with_errors": perf_bad.data.query("perfmeascode=='relerror' and method=='MI'").set_index("dgm").estimate.round(1).to_dict(),
}  # fmt: skip
(RES / "summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
print(stata.to_string(index=False))
