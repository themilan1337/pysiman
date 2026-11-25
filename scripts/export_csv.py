"""Write the two .dta files as CSV (full float precision) for the R check. Output goes to data/cache/ (git-ignored)."""

from pathlib import Path

import pandas as pd
from fetch_data import fetch

CACHE = Path(__file__).resolve().parent.parent / "data" / "cache"

if __name__ == "__main__":
    CACHE.mkdir(parents=True, exist_ok=True)
    for name in ("simcheck", "extendedtestdata"):
        d = pd.read_stata(fetch(f"{name}.dta"))
        for c in d.select_dtypes("float32"):
            d[c] = d[c].astype("float64")  # exact widening, so R sees the same numbers as Python
        d.to_csv(CACHE / f"{name}.csv", index=False, float_format="%.17g")
        print(CACHE / f"{name}.csv", d.shape)
