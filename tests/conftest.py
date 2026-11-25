import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))


@pytest.fixture(scope="session")
def simcheck():
    import pandas as pd
    from fetch_data import fetch

    return pd.read_stata(fetch("simcheck.dta"))


@pytest.fixture(scope="session")
def extended():
    import pandas as pd
    from fetch_data import fetch

    return pd.read_stata(fetch("extendedtestdata.dta"))
