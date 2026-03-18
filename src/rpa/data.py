"""Data loading and return computation."""

from pathlib import Path

import pandas as pd

ANN_FACTOR = 252


def load_prices(data_dir: str | Path = "../../data") -> pd.DataFrame:
    """Load the most recent ``etf_prices_*.csv`` from *data_dir*."""
    data_dir = Path(data_dir)
    price_files = sorted(data_dir.glob("etf_prices_*.csv"))
    assert price_files, f"Keine etf_prices_*.csv in {data_dir} gefunden!"
    csv_path = price_files[-1]
    print(f"Lade: {csv_path.name}")
    return pd.read_csv(csv_path, index_col=0, parse_dates=True)


def compute_returns(df_prices: pd.DataFrame) -> pd.DataFrame:
    """Simple daily percentage returns, dropping leading NaN row."""
    return df_prices.pct_change().dropna()


def parse_yearly(
    rets: pd.DataFrame,
    etf_names: list[str],
    min_days: int = 100,
) -> dict[int, pd.DataFrame]:
    """Split *rets* into per-year sub-frames (min *min_days* rows each)."""
    tmp = rets.copy()
    tmp["year"] = tmp.index.year
    year_data: dict[int, pd.DataFrame] = {}
    for y in sorted(tmp["year"].dropna().unique()):
        r_y = tmp.loc[tmp["year"] == y, etf_names].dropna()
        if len(r_y) >= min_days:
            year_data[int(y)] = r_y
    return year_data
