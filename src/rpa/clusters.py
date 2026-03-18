"""Cluster definitions (Ward linkage, k=3) from NB02."""

# --- Cluster labels ---
CL1 = "EU Bonds"
CL2 = "US & Friends"
CL3 = "Regional Diversifiers"

# --- Asset → cluster mapping ---
ASSET_CLASS: dict[str, str] = {
    "IBCS": CL1,
    "EUNH": CL1,
    "SXR8": CL2,
    "EXXY": CL2,
    "IQQ6": CL2,
    "4BRZ": CL2,
    "CSCA": CL2,
    "SXRT": CL3,
    "3SUD": CL3,
    "NDIA": CL3,
    "SAUS": CL3,
    "CSJP": CL3,
}

# --- Default risk budgets per cluster ---
RISK_BUDGET: dict[str, float] = {CL1: 0.2, CL2: 0.25, CL3: 0.55}
