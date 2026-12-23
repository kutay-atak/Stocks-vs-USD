# Is the Turkish stock market just the dollar in disguise?

In the long run mostly yes, in the short run no.

- **Long run:** when the dollar rises 1%, the BIST 100 ends up about 1.08% higher. The tests do not fully agree on this relation (see Limits).
- **Short run:** when the dollar rises 10%, the BIST falls 5.2% in the same month. It is back at zero after about 6 months.
- **Forecasting:** no model beats a random walk with drift, not even the one that uses the dollar.

![BIST 100 and USD/TRY since 2005](figures/growth.png)

The BIST went up 40 times and the dollar 38 times, so in dollars the index gained only 6% in 22 years, without dividends.

## Data

Month-end values from January 2005 to November 2026 (263 months), in `BIST_USD.txt`.

| Series | What it is | EVDS code |
|---|---|---|
| BIST | BIST 100 price index, in lira | TP.MK.F.BILESIK |
| USD | Lira per US dollar | TP.DK.USD.A |

Source: Central Bank of the Republic of Türkiye (CBRT), [EVDS](https://evds3.tcmb.gov.tr). The rights to the data stay with its owners.

## Method

1. **Univariate:** unit root tests, a SARIMA grid search, and GARCH(1,1) since volatility comes in waves.
2. **Forecast comparison:** expanding window at 1 and 12 months, with the mean absolute error and the Diebold-Mariano test.
3. **Multivariate:** Granger causality, Engle-Granger and Johansen cointegration tests, and a VECM with impulse responses.

## How the BIST reacts to the dollar

![Response of the BIST 100 to a 10% rise of the dollar](figures/irf.png)

The band is a 95% bootstrap band with 1000 runs. The fall in the first month is significant, and the rise is significant from month 11. This assumes that the dollar moves first within a month, which the data cannot test.

![Distance of the BIST from its long-run dollar level](figures/gap.png)

The BIST closes about 5% of the gap each month and the dollar does not react. In November 2026 the BIST was a third below its long-run level.

## Limits

- **The two cointegration tests disagree.** Johansen finds one relation (22.66 > 17.95) and Engle-Granger finds none (-2.67 > -3.41).
- **The relation depends on the period.** Johansen finds it in the full sample with 2 to 6 lags, but not in any of the four shorter periods I tried. Shorter samples also make the test weaker, so this does not prove that the relation is absent.

| Period | Trace statistic (5% critical value 17.95) | Long-run effect of a 1% dollar rise |
|---|---|---|
| 2005-2026 | 22.66 | 1.08% |
| 2005-2017 | 15.17 | 1.26% |
| 2005-2020 | 13.69 | 0.75% |
| 2010-2026 | 11.98 | 1.05% |
| 2015-2026 | 10.67 | 1.12% |

- **Inflation is not in the model.** Both series include Turkish inflation, so they may move together because of prices. Adding the CPI is the next step.
- **No dividends**, so the return of an investor is higher than the index shows.

## Run it

Open R in this folder:

```r
install.packages(c("CADFtest", "forecast", "vars", "urca", "fGarch"))
source("ATSA_BIST_USD.R", echo = TRUE)   # the full analysis, under a minute
source("robustness.R", echo = TRUE)      # number of lags, periods and 1000 bootstrap runs
```

Tested with R 4.3.3, CADFtest 0.3.3, forecast 8.21.1, vars 1.6.1, urca 1.3.3 and fGarch 4032.91.

Section 5.3 of `ATSA_BIST_USD.R` shocks the dollar alone, so that response starts at zero. The chart above and the end of the script order the dollar first, so the same-month fall is included.

## Files

| File | What it is |
|---|---|
| `ATSA_BIST_USD.R` | the analysis, and the charts of the slides |
| `robustness.R` | extra checks, made after the course project |
| `BIST_USD.txt` | the data |
| `slides.pdf` | the presentation |

Kutay Atak. Project for Advanced Time Series Analysis, KU Leuven, 2026.
