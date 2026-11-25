"""Read the R package rsimsum's tidy output into siman's names and units.

rsimsum (CRAN, Gasparini and White) is the R side of simsum. Its stat names differ from siman's
(`thetamean` for `mean`, `nsim` for `estreps`, `rbias` for `pctbias`) and it reports coverage,
power and relative bias as proportions. This turns `summary(simsum(...))$summ` (written to CSV in R)
into the same long layout as pysiman's PerformanceMeasures.data: one row per by-group x method x measure.
"""

from __future__ import annotations

import pandas as pd

from .measures import RSIMSUM_NAMES, RSIMSUM_PCT


def from_rsimsum(tidy: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    back = {v: k for k, v in RSIMSUM_NAMES.items() if v}
    d = tidy[tidy["stat"].isin(back)].copy()
    d["perfmeascode"] = d["stat"].map(back)
    pct = d["perfmeascode"].isin(RSIMSUM_PCT)
    d.loc[pct, ["est", "mcse"]] = d.loc[pct, ["est", "mcse"]] * 100
    return d.rename(columns={"est": "estimate"})[[*by, "method", "perfmeascode", "estimate", "mcse"]]
