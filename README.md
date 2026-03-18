# Retail Portfolio Analysis

> **⚠️ Disclaimer:** This is experimental, private research code — not
> financial advice. The analysis reflects one person's exploration of
> portfolio construction ideas. Use at your own risk. Past performance
> does not predict future results.

A quantitative analysis of how to structure a retail ETF portfolio, from
raw data acquisition to risk-budgeted allocation.  Born from my own
investment research, published so that other quant-curious retail
investors don't have to reinvent the wheel every time.

## Quickstart

```bash
# Clone and install (requires uv — https://docs.astral.sh/uv/)
git clone https://github.com/fredjendrzejewski/retail-portfolio-analysis.git
cd retail-portfolio-analysis
uv sync

# Launch Jupyter
uv run jupyter lab

# Open notebooks/etf/01_data.ipynb and run from there
```

## ETF Universe

12 iShares ETFs across asset classes, all converted to EUR:

| Ticker | Asset class | Currency | Name |
|--------|------------|:--------:|------|
| IBCS | EUR corporate bonds | EUR | iShares Euro Corp Bond Large Cap |
| EUNH | EUR government bonds | EUR | iShares Core Euro Government Bond |
| SXR8 | US equities | USD→EUR | iShares Core S&P 500 (Acc) |
| SXRT | EU equities | EUR | iShares Core EURO STOXX 50 (Acc) |
| EXXY | Commodities | EUR | iShares Diversified Commodity Swap (DE) |
| IQQ6 | Real estate | USD→EUR | iShares Developed Markets Property Yield |
| 3SUD | EM bonds | USD→EUR | iShares J.P. Morgan EM Bond |
| 4BRZ | Brazil equities | USD→EUR | iShares MSCI Brazil |
| NDIA | India equities | USD→EUR | iShares MSCI India |
| SAUS | Australia equities | USD→EUR | iShares MSCI Australia |
| CSJP | Japan equities | USD→EUR | iShares MSCI Japan |
| CSCA | Canada equities | USD→EUR | iShares MSCI Canada |

## Notebooks

The analysis is split into 8 notebooks. Notebooks marked *OPTIONAL* are
deep dives that support the main analysis but can be skipped.

| # | Notebook | Topic | Key result |
|---|----------|-------|------------|
| 01 | `01_data` | Data acquisition | Downloads iShares XLS, converts USD→EUR via ECB rates, exports `etf_prices_*.csv` |
| 02 | `02_analyse` | Return & correlation analysis | Bootstrap statistics, Ward-linkage clustering → **3 clusters**, PCA validation |
| 02b | `02b_risk_premium` *(opt.)* | Bayesian return shrinkage | Empirical Bayes shrinkage of expected returns towards cluster means (Jorion 1986) |
| 03 | `03_markowitz` *(opt.)* | Markowitz optimisation | Efficient frontier, max-Sharpe portfolio, bootstrap uncertainty bands |
| 04 | `04_markowitz_yearly` *(opt.)* | Year-by-year Markowitz | Shows extreme instability of optimal weights across calendar years |
| 05 | `05_robuste_allokation` *(opt.)* | Robust allocation | Compares 1/N, HRP (López de Prado 2016), MinVar-LW — bootstrap + walk-forward |
| 06 | `06_risk_budgeting` | Risk budgeting | Adds Risk Parity (Qian 2005) and Risk Budget (Roncalli 2013) — the main result |
| 07 | `07_risikoanalyse` | Risk analysis | Risk decomposition, VaR/CVaR, crisis stress tests (Corona, Ukraine, Trump tariffs) |

### Data-driven clusters (from NB02)

Ward linkage on bootstrapped median correlation, k=3:

| Cluster | ETFs | Rationale |
|---------|------|-----------|
| **EU Bonds** | IBCS, EUNH | EUR fixed income, high intra-correlation |
| **US & Friends** | SXR8, EXXY, IQQ6, 4BRZ, CSCA | Growth-sensitive, cyclical assets |
| **Regional Diversifiers** | SXRT, 3SUD, NDIA, SAUS, CSJP | Regional / idiosyncratic diversifiers |

### Main conclusions

1. **Markowitz is an error maximiser** (NB03/04): Max-Sharpe weights are
   extremely unstable across years and bootstrap samples because expected
   returns cannot be reliably estimated from historical data.

2. **Covariance-only methods are robust but bond-heavy** (NB05): MinVar-LW
   and HRP allocate 80–90% to bonds, yielding ~0% return. They ignore the
   equity risk premium.

3. **Risk budgeting offers the best trade-off** (NB06): Risk Parity
   equalises risk contributions; Risk Budget allows explicit control via
   cluster-level budgets. Both capture equity upside while managing risk
   concentration.

4. **Weight ≠ risk contribution** (NB07): Even a 25% equity allocation can
   dominate portfolio risk. The user portfolio's risk is concentrated in
   equities despite bond-heavy weights.

## Shared package: `src/rpa/`

Common code extracted from the notebooks into an installable package
(automatically installed by `uv sync`):

| Module | Contents |
|--------|----------|
| `rpa.data` | `load_prices()`, `compute_returns()`, `parse_yearly()`, `ANN_FACTOR` |
| `rpa.clusters` | Cluster labels, `ASSET_CLASS` mapping, `RISK_BUDGET` defaults |
| `rpa.allocation` | `equal_weight()`, `min_variance_lw()`, `risk_parity()`, `risk_budget()`, `hrp()` |
| `rpa.optimization` | `min_variance_portfolio()`, `efficient_frontier()`, `max_sharpe_portfolio()` |

## Development

```bash
# Lint + format (ruff — from Astral, same team as uv)
uv run ruff check src/
uv run ruff format src/

# Refresh data (re-run NB01)
uv run jupyter lab notebooks/etf/01_data.ipynb
```

## Project structure

```
retail-portfolio-analysis/
├── data/                  # ETF prices & FX rates (CSV)
├── notebooks/etf/         # Analysis notebooks (01–07)
├── src/rpa/               # Shared Python package
│   ├── allocation.py      # 1/N, MinVar-LW, Risk Parity, Risk Budget, HRP
│   ├── clusters.py        # 3-cluster definitions
│   ├── data.py            # Data loading helpers
│   └── optimization.py    # Markowitz (efficient frontier, max Sharpe)
├── pyproject.toml         # Project config (hatchling + ruff)
└── LICENSE                # WTFPL
```

## References

- DeMiguel, Garlappi & Uppal (2009): *Optimal Versus Naive Diversification*
- Jorion (1986): *Bayes-Stein Estimation for Portfolio Analysis*
- Ledoit & Wolf (2004): *Honey, I Shrunk the Sample Covariance Matrix*
- López de Prado (2016): *Building Diversified Portfolios that Outperform Out-of-Sample*
- Michaud (1989): *The Markowitz Optimization Enigma: Is Optimized Optimal?*
- Qian (2005): *Risk Parity Portfolios*
- Roncalli (2013): *Introduction to Risk Parity and Budgeting*

## License

[WTFPL](LICENSE) — Do What The F*** You Want To Public License.
