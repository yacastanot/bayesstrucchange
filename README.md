# bayesstrucchange

<!-- badges: start -->
<!-- badges: end -->

`bayesstrucchange` fits Bayesian two-regime regression models with a single
unknown changepoint, for cross-sectional/time-series data and for
longitudinal (panel) data. It implements the five estimation algorithms
developed in Castano's MSc thesis *"Modelos lineales con cambio
estructural: Una perspectiva Bayesiana"* (Universidad Nacional de
Colombia):

| # | Function | Model | Thesis section |
|---|----------|-------|-----------------|
| 1 | `bsc_constant()` | Linear regression, one changepoint, constant variance per regime | 3.1 |
| 2 | `bsc_heterogeneous()` | Linear regression, one changepoint, variance driven by covariates per regime | 3.2 |
| 3 | `bsc_longitudinal_cs()` | Longitudinal, one changepoint, compound-symmetry covariance | 3.3 |
| 4 | `bsc_longitudinal_ar1()` | Longitudinal, one changepoint, AR(1) covariance | 3.3 |
| 5 | `bsc_longitudinal_arma11()` | Longitudinal, one changepoint, ARMA(1,1) covariance | 3.4 |

Every model is estimated with a Metropolis-within-Gibbs sampler: regression
coefficients (and, where the model allows it, the residual variance) are
drawn from conjugate full conditional distributions, any variance or
correlation parameter without a closed form is updated with a
Metropolis-Hastings step, and the changepoint itself is updated with a
bounded random-walk Metropolis step.

## Installation

```r
# install.packages("remotes")
remotes::install_local("path/to/bayesstrucchange")
```

## Quick start: constant-variance model

```r
library(bayesstrucchange)

set.seed(1)
y <- c(rnorm(60, mean = 5, sd = 1), rnorm(60, mean = 12, sd = 1))

fit <- bsc_constant(y, n_burn = 5000, n_iter = 20000, thin = 2)
print(fit)
plot(fit, which = "trace")
changepoint(fit)
```

## Quick start: heterogeneous-variance model

Use a variance design `z` with a time trend to let the variance evolve
*within* a regime (not just differ between regimes), e.g. to detect a
volatility build-up before a crash in a financial series:

```r
n <- length(y)
t_std <- scale(seq_len(n))[, 1]

fit <- bsc_heterogeneous(y, z = cbind(1, t_std),
                          n_burn = 5000, n_iter = 20000, thin = 2)
summary(fit)
```

## Quick start: longitudinal models

The three longitudinal models share the same balanced-panel data layout: a
`t x n` matrix of responses (`y_array`, one column per subject) and a
`t x p x n` array of covariates (`x_array`).

```r
n <- 20; t <- 8; tau <- 4
x_t <- cbind(1, seq_len(t))
y_array <- matrix(NA_real_, t, n)
x_array <- array(x_t, dim = c(t, 2, n))

block1 <- cov_ar1(sigma = 3, rho = 0.5, n_time = tau)
block2 <- cov_ar1(sigma = 1.5, rho = 0.7, n_time = t - tau)
for (i in seq_len(n)) {
  y_array[1:tau, i]     <- mvtnorm::rmvnorm(1, x_t[1:tau, ] %*% c(30, 5), block1)
  y_array[(tau+1):t, i] <- mvtnorm::rmvnorm(1, x_t[(tau+1):t, ] %*% c(90, -5), block2)
}

fit <- bsc_longitudinal_ar1(y_array, x_array, n_burn = 2000, n_iter = 18000, thin = 5)
print(fit)
```

`bsc_longitudinal_cs()` and `bsc_longitudinal_arma11()` take the same
`y_array` / `x_array` arguments; see their help pages for the extra
`rho`/`gamma` prior arguments specific to each covariance structure.

## Real-data applications included with the package

Five real-data applications ship as package datasets, ready to use with
`data()`. Two come from the thesis (Chapter 4, Section 4.2); the other
three are classic benchmark series widely used across changepoint-
detection packages and papers (`strucchange`, `bcp`, `changepoint`, TCPD),
included so the package's examples and vignette are self-contained and
reproducible offline:

- **`copper`** (n = 236) -- coefficient of thermal expansion of copper vs.
  temperature (NIST "Hahn1" reference dataset), used with `bsc_constant()`.
- **`glucose_tolerance`** (20 patients x 8 time points) -- inorganic plasma
  phosphate levels in obese patients after a glucose dose (Chi & Reinsel,
  1989), used with `bsc_longitudinal_cs()`, `bsc_longitudinal_ar1()` and
  `bsc_longitudinal_arma11()`.
- **`nile_flow`** (n = 100) -- annual flow of the river Nile at Aswan,
  1871-1970, a tidy copy of base R's `Nile`. The textbook single-
  changepoint benchmark (Cobb, 1978), used with `bsc_constant()`.
- **`btc_usd_returns`** (n = 1201) -- daily BTC-USD log-returns,
  2014-09-18 to 2017-12-31, chosen for containing a single well-identified
  regime change. Used with `bsc_heterogeneous()`.
- **`apple_stock`** (n = 623) -- daily split-adjusted AAPL close price,
  1996-12-12 to 2004-05-14, replicating the "apple" dataset from the
  Turing Change Point Dataset (TCPD) benchmark. Used with
  `bsc_heterogeneous()`.

```r
data(copper)
x <- cbind(1, copper$temperature_kelvin, copper$temperature_kelvin^2)
fit_copper <- bsc_constant(copper$thermal_expansion, x = x, tau_init = 100)
changepoint(fit_copper)  # thesis: tau ~ 100.8 (~227 K)

data(glucose_tolerance)
n <- length(unique(glucose_tolerance$patient_id))
t <- length(unique(glucose_tolerance$hours))
y_array <- matrix(glucose_tolerance$phosphate, nrow = t, ncol = n)
x_array <- array(cbind(1, glucose_tolerance$hours[1:t]), dim = c(t, 2, n))
fit_glucose <- bsc_longitudinal_ar1(y_array, x_array, tau_init = 5)
changepoint(fit_glucose)  # thesis: tau = 5 (structural change at hour 3)

data(nile_flow)
fit_nile <- bsc_constant(nile_flow$flow)
changepoint(fit_nile)  # tau lands right at 1898 (Aswan dam construction)

data(btc_usd_returns)
tau0 <- changepoint_sic_scan(btc_usd_returns$log_return)
fit_btc <- bsc_heterogeneous(btc_usd_returns$log_return, tau_init = tau0, delta = 15)
changepoint(fit_btc)  # mid-2017: acceleration into the late-2017 bubble

data(apple_stock)
window <- apple_stock[apple_stock$date >= as.Date("2000-01-01") &
                         apple_stock$date <= as.Date("2001-09-30"), ]
t_std <- scale(seq_len(nrow(window)))[, 1]
fit_apple <- bsc_heterogeneous(window$close, z = cbind(1, t_std), tau_init = 60, delta = 10)
changepoint(fit_apple)  # lands within a day or two of the 2000-09-28 crash
```

See `?copper`, `?glucose_tolerance`, `?nile_flow`, `?btc_usd_returns` and
`?apple_stock` for full details and sources. The `vignette("applications")`
walks through all five with plots and commentary.

## Covariance-structure helpers

The building blocks used internally by the longitudinal models are also
exported, in case you want to build a covariance matrix directly or verify
the parameter region for which ARMA(1,1) is valid:

```r
cov_compound_symmetry(sigma = 2, rho = 0.5, n_time = 4)
cov_ar1(sigma = 1, rho = 0.6, n_time = 4)
cov_arma11(sigma = 1, rho = 0.65, gamma = 0.95, n_time = 4)
is_positive_definite(cov_arma11(1, 0.9, 0.6, 5))  # FALSE: an invalid (rho, gamma) pair
```

## Methods available on every fit

Every `bsc_*()` function returns an object of class `"bsc_fit"` with:

- `print()` -- call, acceptance rates, posterior summary, changepoint estimate.
- `summary()` -- posterior summary augmented with effective sample size and
  Geweke's convergence diagnostic (via \pkg{coda}).
- `plot(x, which = c("trace", "histogram"))` -- a grid of trace plots or
  histograms for every parameter.
- `changepoint(x)` -- posterior median, 95% credible interval and full
  posterior sample of `tau`.

## References

Castano, Y. (2019). *Modelos lineales con cambio estructural: Una
perspectiva Bayesiana* (MSc thesis). Universidad Nacional de Colombia.
