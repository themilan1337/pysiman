"""Parse the real Stata output in UCL/siman's testing/test_table.log (public file, fetched by scripts/fetch_data.py).

Only the first `siman table, col(method dgm) table` block is read: every performance measure for
simcheck.dta, 3 methods x 3 dgms, 7 significant digits, with Monte Carlo standard errors.
"""

from pathlib import Path

import pandas as pd

METHODS = ["Full", "CCA", "MI"]
DGMS = ["MCAR", "MAR", "MNAR"]
# label in the Stata table -> siman code
LABELS = {
    "Estreps": "estreps", "SEreps": "sereps", "Bias": "bias", "Pctbias": "pctbias", "Mean": "mean",
    "Empse": "empse", "Relprec": "relprec", "MSE": "mse", "RMSE": "rmse", "Modelse": "modelse",
    "CIwidth": "ciwidth", "Relerror": "relerror", "Cover": "cover", "Power": "power",
}  # fmt: skip


def parse(path: Path) -> pd.DataFrame:
    lines = path.read_text().splitlines()
    start = next(
        i
        for i, ln in enumerate(lines)
        if ln.startswith(". ") is False and ln.startswith("siman table, col(method dgm) table")
    )
    out, code, kind = [], None, None
    for ln in lines[start + 1 :]:
        if ln.startswith("Note:"):
            break
        if "|" not in ln:
            continue
        head, _, rest = ln.partition("|")
        head = head.strip()
        if head in LABELS:
            code = LABELS[head]
        elif head in ("Estimate", "MCSE"):
            vals = rest.split()
            if len(vals) != 9:
                raise ValueError(f"expected 9 values, got {vals}")
            nums = [float("nan") if v == "." else float(v) for v in vals]
            kind = "estimate" if head == "Estimate" else "mcse"
            for j, v in enumerate(nums):
                out.append((DGMS[j % 3], METHODS[j // 3], code, kind, v))
    d = pd.DataFrame(out, columns=["dgm", "method", "perfmeascode", "kind", "value"])
    return d.pivot_table(
        index=["dgm", "method", "perfmeascode"], columns="kind", values="value", dropna=False
    ).reset_index()
