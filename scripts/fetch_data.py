"""Download the public siman test files into data/raw/ (never committed). Idempotent, retries 5 times."""

import sys
import time
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/UCL/siman/HEAD/"
FILES = {
    "simcheck.dta": "testing/data/simcheck.dta",  # 194 kB, 9 dgm x method cells, 1,000 reps
    "extendedtestdata.dta": "testing/data/extendedtestdata.dta",  # 4.7 MB, 12 dgms x 3 targets x 3 methods
    "test_table.log": "testing/test_table.log",  # Stata output of siman analyse + siman table on simcheck
}
RAW = Path(__file__).resolve().parent.parent / "data" / "raw"


def fetch(name: str, retries: int = 5) -> Path:
    dest = RAW / name
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    RAW.mkdir(parents=True, exist_ok=True)
    for i in range(retries):
        try:
            with urllib.request.urlopen(BASE + FILES[name], timeout=60) as r:
                dest.write_bytes(r.read())
            return dest
        except Exception as e:  # network errors are retried, the last one is raised
            if i == retries - 1:
                raise
            print(f"retry {name}: {e}", file=sys.stderr)
            time.sleep(2 * (i + 1))
    raise AssertionError


if __name__ == "__main__":
    for n in FILES:
        print(fetch(n))
