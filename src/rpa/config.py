"""Load household configuration from TOML file."""

import tomllib
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
_LOCAL = _REPO_ROOT / "config.local.toml"
_EXAMPLE = _REPO_ROOT / "config.example.toml"


def load_housing_config(path: str | Path | None = None) -> dict:
    """Load HOUSING_CONFIG from a TOML file.

    Lookup order:
      1. Explicit *path* argument
      2. config.local.toml  (gitignored — real values)
      3. config.example.toml (committed — dummy values, fallback)

    Returns a flat dict with the same keys used by the housing notebooks.
    """
    if path is not None:
        p = Path(path)
    elif _LOCAL.exists():
        p = _LOCAL
    else:
        p = _EXAMPLE

    with open(p, "rb") as f:
        raw = tomllib.load(f)

    # Flatten the nested TOML sections into the dict the notebooks expect.
    cfg = {}

    # [property]
    prop = raw["property"]
    cfg["purchase_price"] = prop["purchase_price"]
    cfg["area_sqm"] = prop["area_sqm"]

    # [mortgage]
    mort = raw["mortgage"]
    cfg["mortgage_balance"] = mort["mortgage_balance"]
    cfg["interest_rate_pa"] = mort.get("interest_rate_pa", 0.015)
    cfg["monthly_payment"] = mort.get("monthly_payment", 1_600)
    cfg["fixed_rate_years_remaining"] = mort.get("fixed_rate_years_remaining", 15)
    cfg["transaction_cost_pct"] = mort.get("transaction_cost_pct", 0.10)

    # [running_costs]
    rc = raw["running_costs"]
    cfg["maintenance_eur_sqm_pa"] = rc["maintenance_eur_sqm_pa"]
    cfg["property_tax_pa"] = rc["property_tax_pa"]
    cfg["insurance_pa"] = rc["insurance_pa"]

    # [imputed_rent]
    cfg["comparable_rent_cold_pm"] = raw["imputed_rent"]["comparable_rent_cold_pm"]

    # [portfolio]
    port = raw["portfolio"]
    cfg["cash_savings"] = port["cash_savings"]
    cfg["etf_positions_eur"] = dict(port["etf_positions_eur"])

    return cfg
