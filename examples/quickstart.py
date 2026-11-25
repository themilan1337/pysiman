"""Minimal use of pysiman on the public siman test data.  Run from the repository root:

    uv run python examples/quickstart.py

Downloads simcheck.dta (194 kB) from github.com/UCL/siman once, then analyses it and writes
results/example_zipplot.png.
"""

import sys
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from fetch_data import fetch

import pysiman as ps

df = pd.read_stata(fetch("simcheck.dta"))
sim = ps.setup(df, rep="rep", dgm="dgm", method="method", est="b", se="se", df="df", true=0)
perf = ps.analyse(sim)  # all 14 siman measures, each with its Monte Carlo standard error
print(perf.table("cover"))  # coverage (%), one row per dgm, one column per method
ps.zipplot(sim).savefig(ROOT / "results" / "example_zipplot.png", dpi=130)
