"""The simulation-results object: what `siman setup` records about a long estimates data set."""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

TARGET_COL = "_target"
SINGLE_TARGET = "1"


@dataclass
class SimResults:
    """Repetition-level results in long format, one row per repetition x dgm x target x method.

    `data` holds the original columns plus `_target` (always present). Column names of the
    roles are kept so that analyse() and the plots never guess.
    """

    data: pd.DataFrame
    rep: str
    dgm: list[str]
    method: str
    est: str
    target: str = TARGET_COL
    se: str | None = None
    df: str | None = None
    lci: str | None = None
    uci: str | None = None
    p: str | None = None
    true: str | None = None
    methods: list = field(default_factory=list)  # method levels in reporting order
    targets: list = field(default_factory=list)

    def dgm_table(self) -> pd.DataFrame:
        return self.data[self.dgm].drop_duplicates().reset_index(drop=True)


def _levels(s: pd.Series) -> list:
    if isinstance(s.dtype, pd.CategoricalDtype):
        return [c for c in s.cat.categories if (s == c).any()]
    return sorted(s.dropna().unique())


def setup(
    data: pd.DataFrame,
    *,
    rep: str,
    method: str,
    est: str,
    dgm: str | list[str] | None = None,
    target: str | None = None,
    se: str | None = None,
    df: str | None = None,
    lci: str | None = None,
    uci: str | None = None,
    p: str | None = None,
    true: str | float | None = None,
) -> SimResults:
    """Describe a long data set, like `siman setup, rep() dgm() target() method() estimate() se() true()`.

    `true` may be a column name or a number (siman's true(0)); a number becomes a `_true` column.
    A missing `dgm` is one dgm; a missing `target` is one target called "1".
    """
    d = data.copy()
    dgms = [dgm] if isinstance(dgm, str) else list(dgm or [])
    if not dgms:
        d["_dgm"] = 1
        dgms = ["_dgm"]
    if target is None:
        d[TARGET_COL] = SINGLE_TARGET
        target_col = TARGET_COL
    else:
        target_col = target
    if isinstance(true, (int, float)):
        d["_true"] = float(true)
        true = "_true"
    roles = [rep, method, est, *dgms, target_col, se, df, lci, uci, p, true]
    for c in roles:
        if c is not None and c not in d.columns:
            raise ValueError(f"column {c!r} is not in the data")
    if (lci is None) != (uci is None):
        raise ValueError("give both lci and uci, or neither")
    if d.duplicated([rep, method, target_col, *dgms]).any():
        raise ValueError("rep x dgm x target x method does not identify rows uniquely")
    out = SimResults(d, rep, dgms, method, est, target_col, se, df, lci, uci, p, true)
    out.methods = _levels(d[method])
    out.targets = _levels(d[target_col])
    return out
