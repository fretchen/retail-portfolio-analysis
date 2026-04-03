# Retail Portfolio Analysis

> **⚠️ Disclaimer:** This is experimental, private research code — not
> financial advice. The analysis reflects one person's exploration of
> portfolio construction ideas. Use at your own risk. Past performance
> does not predict future results.

A quantitative analysis of how to structure a retail portfolio that
includes both liquid ETFs **and** owner-occupied housing. Born from my
own investment research, published so that other quant-curious retail
investors don't have to reinvent the wheel every time.

**Part 1 (ETFs)** builds a risk-budgeted ETF allocation from scratch.
**Part 2 (Housing)** asks: *what happens to household risk when the
biggest "position" is a flat you live in?*

## Quickstart

```bash
# Clone and install (requires uv — https://docs.astral.sh/uv/)
git clone https://github.com/fredjendrzejewski/retail-portfolio-analysis.git
cd retail-portfolio-analysis
uv sync

# Housing analysis: copy the example config and fill in your values
cp config.example.toml config.local.toml   # then edit

# Launch Jupyter
uv run jupyter lab

# ETF track:     notebooks/etf/01_data.ipynb
# Housing track:  notebooks/housing/00_literature.ipynb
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

## Part 1 — ETF Notebooks

The ETF analysis is split into 8 notebooks. Notebooks marked *OPTIONAL* are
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

### Main conclusions (ETF)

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

## Part 2 — Housing Notebooks

What changes when the household's biggest position is an owner-occupied
flat?  This track uses the [GREIX index](https://www.greix.de/) (German
Real Estate Index) for Frankfurt apartment prices and German rents.

**Setup:** Copy `config.example.toml` → `config.local.toml` and enter
your balance-sheet data (property value, mortgage, ETF positions, cash).
The local config is gitignored and never committed.

| # | Notebook | Topic | Key result |
|---|----------|-------|------------|
| 00 | `00_literature` | Literature review | Three papers: background risk (Cocco 2005), tenure choice (Yao & Zhang 2005), rent hedge (Sinai & Souleles 2005) |
| 02 | `02_housing_data` | GREIX data & returns | Capital + rental-yield returns for Frankfurt apartments, 1990–present |
| 03 | `03_korrelation` | Correlation & clustering | 13×13 bootstrap correlation (12 ETFs + Housing), updated Ward dendrogram |
| 04 | `04_riskbudget` | Housing-aware risk budgeting | Re-optimise ETF allocation with housing as a fixed, illiquid block |
| 05 | `05_risiko` | Total portfolio risk | Balance-sheet CtV decomposition, VaR/CVaR Monte Carlo, crisis scenarios |
| 06 | `06_rent_vs_buy` | Buy vs. Rent Monte Carlo | 20-year cash-flow simulation (50k paths) comparing buy vs. rent outcomes |
| 06b | `06b_risiko_hedge` | Rent-hedge risk adjustment | Parametric variance swap: how much housing risk remains after the rent hedge? |
| 06c | `06c_utility_rent_vs_buy` | Utility-based rent vs. buy | CRRA utility over terminal wealth: crossover γ*, floor sensitivity, conditional CEW |

### Main conclusions (Housing)

1. **Housing dominates household risk** (NB05): Even with a moderate LTV
   the property's CtV contribution exceeds all ETFs combined.

2. **Owner-occupiers have a natural rent hedge** (NB06b, Sinai & Souleles
   2005): Owning eliminates rent uncertainty. The effective housing
   volatility — after the hedge — is substantially lower than mark-to-market.

3. **True risk lies between two bounds** (NB05 vs NB06b): Mark-to-market CtV
   is the upper bound; hedge-adjusted CtV is the lower bound. The household's
   actual risk exposure depends on the intended holding period.

4. **ETF allocation should compensate** (NB04, Cocco 2005): Given a large
   illiquid real-asset position, tilt the liquid portfolio towards assets
   with low housing correlation — bonds and international equities.

## Shared package: `src/rpa/`

Common code extracted from the notebooks into an installable package
(automatically installed by `uv sync`):

| Module | Contents |
|--------|----------|
| `rpa.data` | `load_prices()`, `compute_returns()`, `parse_yearly()`, `ANN_FACTOR` |
| `rpa.clusters` | Cluster labels, `ASSET_CLASS` mapping, `RISK_BUDGET` defaults |
| `rpa.allocation` | `equal_weight()`, `min_variance_lw()`, `risk_parity()`, `risk_budget()`, `hrp()` |
| `rpa.optimization` | `min_variance_portfolio()`, `efficient_frontier()`, `max_sharpe_portfolio()` |
| `rpa.config` | `load_housing_config()` — reads `config.local.toml` with fallback to `config.example.toml` |

## Development

```bash
# Lint + format (ruff — from Astral, same team as uv)
uv run ruff check src/
uv run ruff format src/

# Refresh ETF data (re-run NB01)
uv run jupyter lab notebooks/etf/01_data.ipynb

# Notebook outputs are auto-stripped on commit (nbstripout)
uv run nbstripout --install          # one-time setup
```

## Project structure

```
retail-portfolio-analysis/
├── config.example.toml        # Housing balance-sheet template (copy → config.local.toml)
├── data/
│   ├── etf_prices_*.csv       # ETF prices & FX rates
│   └── housing/               # GREIX Excel files (Frankfurt ETW + Deutschland Miete)
├── notebooks/
│   ├── etf/                   # ETF analysis (01–07)
│   └── housing/               # Housing analysis (00–06c)
├── papers/                    # Literature summaries (.md only; PDFs gitignored)
├── src/rpa/                   # Shared Python package
│   ├── allocation.py          # 1/N, MinVar-LW, Risk Parity, Risk Budget, HRP
│   ├── clusters.py            # 3-cluster definitions
│   ├── config.py              # Housing config loader (TOML)
│   ├── data.py                # Data loading helpers
│   └── optimization.py        # Markowitz (efficient frontier, max Sharpe)
├── pyproject.toml             # Project config (hatchling + ruff)
└── LICENSE                    # WTFPL
```

## References

### ETF & Portfolio Theory
- DeMiguel, Garlappi & Uppal (2009): *Optimal Versus Naive Diversification*
- Jorion (1986): *Bayes-Stein Estimation for Portfolio Analysis*
- Ledoit & Wolf (2004): *Honey, I Shrunk the Sample Covariance Matrix*
- López de Prado (2016): *Building Diversified Portfolios that Outperform Out-of-Sample*
- Michaud (1989): *The Markowitz Optimization Enigma: Is Optimized Optimal?*
- Qian (2005): *Risk Parity Portfolios*
- Roncalli (2013): *Introduction to Risk Parity and Budgeting*

### Housing & Portfolio Choice
- Cocco (2005): *Portfolio Choice in the Presence of Housing* — background risk & crowding-out
- Sinai & Souleles (2005): *Owner-Occupied Housing as a Hedge Against Rent Risk* — the rent-hedge argument
- Yao & Zhang (2005): *Optimal Consumption and Portfolio Choices with Risky Housing and Borrowing Constraints* — tenure choice model
- Gomes, Haliassos & Ramadorai (2021): *Household Finance* — survey of the field

### Data
- [GREIX](https://www.greix.de/) — German Real Estate Index (transaction-based, quarterly)

## License

[WTFPL](LICENSE) — Do What The F*** You Want To Public License.
