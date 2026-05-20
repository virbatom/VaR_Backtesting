# Backtesting Value at Risk: GARCH vs EGARCH During the COVID-19 Crisis
 
![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![rugarch](https://img.shields.io/badge/rugarch-GARCH%20%2F%20EGARCH-3D5A80)
![quantmod](https://img.shields.io/badge/quantmod-Yahoo%20Finance-1F77B4)
![tseries](https://img.shields.io/badge/tseries-ADF%20%2F%20diagnostics-3D5A80)
![ggplot2](https://img.shields.io/badge/ggplot2-visualization-CC0000)
![RMarkdown](https://img.shields.io/badge/RMarkdown-paper-15B8E6)
 
An empirical study comparing the predictive accuracy of symmetric
**GARCH(1,1)** and asymmetric **EGARCH(1,1,1)** models for one-day Value at
Risk (VaR) and Expected Shortfall (ES) estimation across the COVID-19 market
crash. Models are backtested using the **Dynamic Quantile (DQ) test** of
Engle & Manganelli (2004), which evaluates conditional coverage rather than
just unconditional failure rates. Covering the full empirical workflow: data
acquisition from Yahoo Finance, stationarity and ARCH-effect diagnostics,
asymmetry pre-screening via the Sign Bias test, GARCH and EGARCH estimation
with Student-t innovations, and out-of-sample VaR/ES backtesting on four
S&P 500 assets.
 
> **Author:** Tomáš Virba — Econometrics & Operations Research, Prague
> University of Economics and Business (VŠE)
 
---
 
## Project at a Glance
 
| Detail | Value |
|---|---|
| **Assets** | AAPL, JPM, AMD, XOM (Tech, Banking, Semiconductors, Energy) |
| **Data source** | Yahoo Finance via `quantmod::getSymbols()` |
| **Full sample** | Jan 4, 2010 – Jan 1, 2023 (~3,272 obs per asset) |
| **In-sample (estimation)** | Jan 2010 – Feb 10, 2020 |
| **Out-of-sample (backtest)** | Feb 10, 2020 – Jan 2023 (covers COVID crash + 2022 energy shock) |
| **Models** | GARCH(1,1), EGARCH(1,1,1), both with Student-t innovations |
| **Confidence level** | 95% (α = 0.05) for VaR and ES |
| **Backtest** | Engle & Manganelli (2004) Dynamic Quantile (DQ) test |
| **Headline finding** | EGARCH passes DQ for **4/4** assets; GARCH fails for **2/4** — exactly the leverage-prone ones |
 
---
 
## Objective
 
Test whether accounting for the leverage effect improves risk forecasting
during extreme market stress, with three concrete sub-goals:
 
1. **Pre-screen for asymmetry** using the Sign Bias test (Engle & Ng, 1993)
   to form a prior about which assets actually need an asymmetric model
2. **Estimate** GARCH(1,1) and EGARCH(1,1,1) with Student-t innovations and
   compute one-day 95% VaR and ES out-of-sample
3. **Backtest** using the Dynamic Quantile test — chosen specifically because
   it detects **clustered** violations, not just the total failure rate.
   During a crisis, the *timing* of breaches matters as much as the count
---
 
## Repository Structure
 
```
VaR_Backtesting/
├── GARCH.R                 # Standalone R script (full pipeline)
├── GARCH.Rmd               # R Markdown source (paper + embedded code)
├── GARCH.html              # Rendered HTML version of the paper
├── GARCH.pdf               # Final paper (PDF)
└── README.md
```
 
No static data folder is required — all price series are pulled live from
Yahoo Finance at runtime via `quantmod`.
 
---
 
## Data
 
Daily closing prices for four S&P 500 components, chosen to span four
distinct sectors:
 
| Ticker | Company | Sector | Why it's interesting |
|---|---|---|---|
| **AAPL** | Apple Inc. | Technology | Mega-cap tech, COVID-era beneficiary |
| **JPM** | JPMorgan Chase | Banking | Sensitive to credit-cycle stress |
| **AMD** | Advanced Micro Devices | Semiconductors | High idiosyncratic volatility (kurtosis ≈ 12.9 pre-crisis) |
| **XOM** | Exxon Mobil | Energy | Hit twice — COVID demand collapse + 2022 energy crisis |
 
### Returns and stationarity
 
Log returns are computed as `rₜ = ln(Pₜ / Pₜ₋₁)`. Three preliminary
diagnostics validate GARCH-type modelling:
 
- **ADF test** — rejects unit root for all four series (p < 0.01), confirming
  stationarity
- **ARCH-LM test** — p < 2.2e-16 for all four assets, confirming
  conditional heteroscedasticity
- **Leptokurtosis** — kurtosis ranges from 8.34 (AAPL) to 12.89 (AMD),
  rejecting normality and pointing to fat-tailed innovations (Student-t
  chosen for both models)
### Sample split
 
- **In-sample:** 2010-01-04 to 2020-02-10 — used for parameter estimation
- **Out-of-sample:** 2020-02-10 to 2023-01-01 — used for VaR/ES backtesting,
  deliberately containing the COVID-19 crash, the 2021 recovery, and the
  2022 inflation/energy-crisis volatility
---
 
## Methodology
 
### 1. Stylized-facts diagnostics
- ADF for stationarity, ARCH-LM for heteroscedasticity, skewness/kurtosis
  decomposition pre- and post-2020 (SD of JPM returns rose from 1.80% to
  2.42% across the regime change)
- ACF of returns and squared returns to confirm volatility clustering
### 2. Sign Bias test (asymmetry pre-screening)
Engle & Ng (1993) test for whether the sign of past shocks influences
current volatility:
 
| Ticker | Sign Bias p-value | Verdict |
|---|---|---|
| **AAPL** | 0.0271 | **Asymmetry — leverage effect present** |
| **JPM** | 0.0057 | **Asymmetry — leverage effect present** |
| AMD | 0.6509 | Symmetric |
| XOM | 0.1750 | Symmetric |
 
This forms a clear prior: GARCH should fail for AAPL and JPM, and be
sufficient for AMD and XOM. The DQ test results below confirm this exactly.
 
### 3. GARCH(1,1) model
Classical symmetric specification:
 
```
σ²ₜ = ω + α·e²ₜ₋₁ + β·σ²ₜ₋₁
```
 
Covariance stationarity requires α + β < 1. The News Impact Curve is
symmetric — positive and negative shocks of equal magnitude produce
identical volatility responses.
 
### 4. EGARCH(1,1,1) model
Nelson (1991) log-variance specification:
 
```
ln(σ²ₜ) = ω + β·ln(σ²ₜ₋₁) + α·(|zₜ₋₁| − E|zₜ₋₁|) + γ·zₜ₋₁
```
 
The key parameter is **γ**: when γ < 0, negative shocks raise volatility more
than positive shocks of the same magnitude — i.e. the leverage effect.
Modelling log-variance also removes the positivity constraints on
parameters.
 
### 5. VaR and Expected Shortfall
- **VaR(α)** — α-quantile of the conditional loss distribution
- **ES(α)** — conditional expected loss given a VaR breach
- Both reported; **DQ test applied formally to VaR only** (ES is assessed via
  descriptive breach counts and MSE/RMSE, as standard ES backtests remain
  contested in the literature)
### 6. Dynamic Quantile (DQ) test
The hit sequence is defined as:
 
```
Hitₜ(α) = 1{eₜ < VaRₜ(α)} − α
```
 
Under correct conditional coverage, `Hitₜ` is i.i.d. with zero mean. The DQ
test regresses `Hitₜ` on its own lags and on lagged VaR estimates; rejection
implies that violations are **clustered in time** — the failure mode
unconditional tests (Kupiec) cannot detect.
 
---
 
## Results
 
### DQ test — the headline result
 
| Ticker | Model | AIC | **DQ p-value** | VaR Breaches | ES Breaches | RMSE |
|---|---|---|---|---|---|---|
| AAPL | GARCH | -5.4289 | **0.0140 — REJECT** | 54 | 2 | 0.0159 |
| AAPL | EGARCH | -5.4501 | **0.1025 — PASS** | 51 | 4 | 0.0156 |
| JPM | GARCH | -5.5801 | **0.0000 — REJECT** | 56 | 3 | 0.0159 |
| JPM | EGARCH | -5.6049 | **0.1507 — PASS** | 48 | 3 | 0.0153 |
| AMD | GARCH | -4.0754 | 0.3257 — pass | 41 | 1 | 0.0261 |
| AMD | EGARCH | -4.0858 | 0.5834 — pass | 39 | 1 | 0.0258 |
| XOM | GARCH | -5.8705 | 0.2530 — pass | 46 | 6 | 0.0169 |
| XOM | EGARCH | -5.8772 | 0.1926 — pass | 49 | 8 | 0.0164 |
 
The result lines up exactly with the Sign Bias pre-screen: GARCH fails the
DQ test for AAPL and JPM (the two leverage-prone assets), and passes for AMD
and XOM. EGARCH passes for all four.
 
### The mechanism — News Impact Curves
 
The reason is visible in the News Impact Curves: GARCH NICs are perfectly
symmetric parabolas, while EGARCH NICs for AAPL and JPM steepen sharply for
negative shocks. During the March 2020 crash, GARCH's symmetry constraint
*systematically* under-predicted the volatility spike, producing clustered
VaR breaches in a narrow window — exactly what the DQ test is designed to
catch and Kupiec is not.
 
### Why DQ beats Kupiec here
 
Both models produce roughly the right *number* of VaR breaches at the 5%
level (51–56 over ~735 days ≈ 7%, slightly elevated but close). A simple
failure-rate test would conclude "both models are fine." The DQ test
disagrees: for JPM, GARCH's 56 breaches are bunched in the COVID window,
not spread across the three-year out-of-sample period — clustering the DQ
test detects (p < 0.001) and Kupiec misses.
 
---
 
## Tech Stack
 
- **R 4.x**
- **quantmod** — programmatic access to Yahoo Finance price data
- **rugarch** — GARCH and EGARCH estimation (`ugarchspec`, `ugarchfit`,
  `ugarchroll`); Sign Bias test and News Impact Curve helpers
- **tseries** — Augmented Dickey-Fuller stationarity test
- **FinTS** / **aTSA** — ARCH-LM Lagrange Multiplier test
- **ggplot2** — return distributions, volatility paths, NIC plots,
  VaR/ES overlays
- **knitr**, **R Markdown** — reproducible paper
---
 
## How to Run
 
### Option 1 — read the paper (no setup)
Open [`GARCH.pdf`](GARCH.pdf) or [`GARCH.html`](GARCH.html).
 
### Option 2 — reproduce the analysis locally
 
```r
# 1. Clone the repository
# git clone https://github.com/virbatom/VaR_Backtesting.git
 
# 2. Install the required R packages
install.packages(c(
  "rugarch", "quantmod", "tseries", "FinTS",
  "ggplot2", "knitr", "xts", "zoo"
))
 
# 3a. Run the full pipeline as a script:
source("GARCH.R")
 
# 3b. Or knit the paper end-to-end:
rmarkdown::render("GARCH.Rmd")
```
 
Yahoo Finance is queried live, so an internet connection is required on the
first run. The out-of-sample VaR backtesting uses a rolling re-estimation
window (`ugarchroll`) and can take a few minutes per asset.
 
---
 
## Key Takeaways
 
1. **The Sign Bias test is an excellent pre-screen.** It correctly predicted
   which assets would need an asymmetric model. AAPL and JPM both showed
   significant Sign Bias and both subsequently broke GARCH at the DQ test.
   AMD and XOM showed no asymmetry and GARCH was sufficient for both.
2. **Complex models are not always better.** EGARCH added no statistical
   benefit for AMD and XOM. The principle of parsimony holds: don't
   introduce an extra parameter unless the data demands it.
3. **DQ ≫ Kupiec for crisis evaluation.** Both models hit roughly the right
   total breach count, but GARCH bunches its breaches inside the March 2020
   window. Only a conditional-coverage test like DQ catches this.
4. **Leverage effect is sector-specific.** Found in Tech (AAPL) and Banking
   (JPM); absent in Semiconductors (AMD) and Energy (XOM). The classic story
   that "bad news raises volatility more" is not universal — it depends on
   the asset's exposure structure.
5. **Distributional choice matters too.** The Student-t QQ plots are clean
   in the bulk but fan out in the tails (especially below -3 σ) for all
   four assets, suggesting that even t-innovations under-state extreme tail
   risk. A skew-Student-t or empirical distribution might tighten the fit
   further.
### Practical implications for risk management
 
- **Always run Sign Bias before selecting a volatility specification.** It
  costs one test and prevents a misspecified VaR model from getting through
  to capital calculations.
- **Backtest with DQ, not just Kupiec.** Breach clustering is the failure
  mode that hurts during a crisis — exactly when capital adequacy matters
  most.
- **Future work** should formalise ES backtesting using methods like the
  Acerbi & Székely (2014) or Du & Escanciano (2017) tests, which the DQ
  framework does not cover.
---
 
## Contact
 
Built by **Tomáš Virba**
 
- GitHub: [@virbatom](https://github.com/virbatom)
If you find issues or have suggestions, feel free to open an Issue or PR.
 
---
 
*This project was developed for academic and portfolio purposes. The
results illustrate methodology and should not be used directly for capital
calculations or trading decisions without further validation against
internal risk frameworks.*
