#' Copper thermal expansion (NIST Hahn1 reference dataset)
#'
#' The result of a NIST study on the thermal expansion of copper: the
#' coefficient of thermal expansion as a function of temperature. This is
#' the dataset used in the thesis application of [bsc_constant()] (Section
#' 4.2.1, "Aplicacion: Datos de expansion termica del cobre"), where a
#' visible change in curvature around 227 K motivates a two-regime,
#' quadratic-then-linear model with a single changepoint and constant
#' variance in each regime:
#' \deqn{y_i = \beta_{01} + \beta_{11} x_i + \beta_{21} x_i^2 + \epsilon_{1i}, \quad i = 1, \dots, \tau}
#' \deqn{y_i = \beta_{02} + \beta_{12} x_i + \epsilon_{2i}, \quad i = \tau+1, \dots, n}
#' The thesis reports a posterior changepoint estimate of
#' \eqn{\hat{\tau} = 100.79} (\eqn{\approx} 227 K).
#'
#' @format A data frame with 236 rows and 2 variables:
#' \describe{
#'   \item{temperature_kelvin}{Temperature, in degrees Kelvin (predictor).}
#'   \item{thermal_expansion}{Coefficient of thermal expansion (response).}
#' }
#'
#' @source NIST Information Technology Laboratory, Statistical Reference
#'   Datasets (StRD), Nonlinear Regression, dataset "Hahn1":
#'   <https://www.itl.nist.gov/div898/strd/nls/data/hahn1.shtml>.
#'
#' @references
#' Hahn, T. NIST. *Copper Thermal Expansion Study*.
#'
#' Castano, Y. (2019). *Modelos lineales con cambio estructural: Una
#' perspectiva Bayesiana* (MSc thesis). Universidad Nacional de Colombia.
#' Chapter 4, Section 4.2.1.
#'
#' @examples
#' data(copper)
#' plot(copper$temperature_kelvin, copper$thermal_expansion,
#'      xlab = "Temperature (K)", ylab = "Thermal expansion coefficient")
#'
#' \donttest{
#' x <- cbind(1, copper$temperature_kelvin, copper$temperature_kelvin^2)
#' fit <- bsc_constant(copper$thermal_expansion, x = x,
#'                      tau_init = 100, n_burn = 2000, n_iter = 8000, thin = 2)
#' print(fit)
#' }
"copper"

#' Insulin tolerance in obese patients (Chi & Reinsel, 1989)
#'
#' Inorganic plasma phosphate levels (mg/dl) for 20 obese patients, measured
#' at 0, 0.5, 1, 1.5, 2, 3, 4 and 5 hours after a standard dose of glucose,
#' as part of a study on the association between hyperglycemia and
#' hyperinsulinemia at the Department of Pediatrics, University of Colorado
#' School of Medicine. This is the dataset used in the thesis application of
#' [bsc_longitudinal_cs()], [bsc_longitudinal_ar1()] and
#' [bsc_longitudinal_arma11()] (Section 4.2.3, "Aplicacion: Datos de
#' tolerancia a la insulina en pacientes obesos"), which fits
#' \deqn{y_{ij} = \beta_{01} + \beta_{11} t_{ij} + \epsilon_{ij1}, \quad j = 1, \dots, \tau}
#' \deqn{y_{ij} = \beta_{02} + \beta_{12} t_{ij} + \epsilon_{ij2}, \quad j = \tau+1, \dots, 8}
#' with `t_ij` the measurement time in hours. Under all three covariance
#' structures the thesis finds \eqn{\hat{\tau} = 5}, i.e. the structural
#' change begins at the 3-hour measurement; the AR(1) structure gives the
#' best fit (lowest AIC/BIC among the three).
#'
#' @format A data frame with 160 rows (20 patients x 8 time points) and 3
#'   variables, in long format:
#' \describe{
#'   \item{patient_id}{Integer patient identifier, `1` to `20`.}
#'   \item{hours}{Time of measurement, in hours after the glucose dose
#'     (`0, 0.5, 1, 1.5, 2, 3, 4, 5`).}
#'   \item{phosphate}{Inorganic plasma phosphate level, in mg/dl.}
#' }
#'
#' @source Chi, E. M. and Reinsel, G. C. (1989). Models for longitudinal
#'   data with random effects and AR(1) errors. *Journal of the American
#'   Statistical Association*, 84(406), 452-459.
#'
#' @references
#' Castano, Y. (2019). *Modelos lineales con cambio estructural: Una
#' perspectiva Bayesiana* (MSc thesis). Universidad Nacional de Colombia.
#' Chapter 4, Section 4.2.3.
#'
#' @examples
#' data(glucose_tolerance)
#'
#' ## Reshape from long format into the t x n / t x p x n layout required by
#' ## bsc_longitudinal_cs()/bsc_longitudinal_ar1()/bsc_longitudinal_arma11()
#' n <- length(unique(glucose_tolerance$patient_id))
#' t <- length(unique(glucose_tolerance$hours))
#' y_array <- matrix(glucose_tolerance$phosphate, nrow = t, ncol = n)
#' hours <- glucose_tolerance$hours[1:t]
#' x_array <- array(cbind(1, hours), dim = c(t, 2, n))
#'
#' \donttest{
#' fit <- bsc_longitudinal_ar1(y_array, x_array, tau_init = 5,
#'                              n_burn = 2000, n_iter = 8000, thin = 2)
#' print(fit)
#' }
"glucose_tolerance"

#' River Nile annual flow (1871-1970)
#'
#' Annual flow volume of the river Nile at Aswan, 1871-1970 -- a tidy copy
#' of the base-R [datasets::Nile] series, included here so the package's
#' examples and vignette are self-contained. This is one of the most widely
#' used textbook benchmarks for a single changepoint: the flow drops
#' sharply around 1898-1899, coinciding with the start of construction of
#' the first Aswan dam, and the series is used to illustrate changepoint
#' methods in packages such as \pkg{strucchange}, \pkg{bcp} and
#' \pkg{changepoint}. Fitting [bsc_constant()] to this series (intercept-
#' only design in both regimes) recovers a posterior changepoint estimate
#' right at 1898 without using any information about the dam.
#'
#' @format A data frame with 100 rows and 2 variables:
#' \describe{
#'   \item{year}{Year of measurement, `1871` to `1970`.}
#'   \item{flow}{Annual flow volume (in \eqn{10^8} m\eqn{^3}).}
#' }
#'
#' @source R's built-in \pkg{datasets} package (`datasets::Nile`), originally
#'   from Durbin & Koopman (2001), *Time Series Analysis by State Space
#'   Methods*. Table 2.1.
#'
#' @references
#' Cobb, G. W. (1978). The problem of the Nile: conditional solution to a
#' changepoint problem. *Biometrika*, 65(2), 243-251.
#'
#' @examples
#' data(nile_flow)
#' plot(nile_flow$year, nile_flow$flow, type = "l",
#'      xlab = "Year", ylab = "Annual flow")
#'
#' \donttest{
#' fit <- bsc_constant(nile_flow$flow, n_burn = 2000, n_iter = 8000, thin = 2)
#' print(fit)
#' changepoint(fit)  # posterior median lands close to 1898
#' }
"nile_flow"

#' BTC-USD daily log-returns (2014-2017)
#'
#' Daily Bitcoin (BTC-USD) closing price and log-return, 2014-09-18 to
#' 2017-12-31. This is a subset of the full 2014-onwards series, chosen
#' because it contains a single, clearly dominant regime change -- the
#' run-up in price and volatility into the late-2017 bubble -- rather than
#' the multiple structural breaks (and correspondingly multimodal posterior
#' for `tau`) found when fitting the same single-changepoint model to the
#' full multi-year series. Used with [bsc_heterogeneous()], where the
#' changepoint marks a joint shift in the mean and variance of daily
#' log-returns.
#'
#' @format A data frame with 1201 rows and 3 variables:
#' \describe{
#'   \item{date}{Date of observation, `2014-09-18` to `2017-12-31`.}
#'   \item{price}{BTC-USD daily closing price, in USD.}
#'   \item{log_return}{Daily log-return, \eqn{\log(P_t) - \log(P_{t-1})}.}
#' }
#'
#' @source Yahoo Finance (`BTC-USD`), retrieved via the \pkg{quantmod}
#'   package.
#'
#' @examples
#' data(btc_usd_returns)
#' plot(btc_usd_returns$date, btc_usd_returns$log_return, type = "l",
#'      xlab = "", ylab = "Log-return")
#'
#' \donttest{
#' tau0 <- changepoint_sic_scan(btc_usd_returns$log_return)
#' fit <- bsc_heterogeneous(btc_usd_returns$log_return, tau_init = tau0,
#'                           delta = 15, n_burn = 2000, n_iter = 8000, thin = 2)
#' print(fit)
#' }
"btc_usd_returns"

#' Apple (AAPL) daily stock price (1996-2004)
#'
#' Daily split-adjusted close price and volume for Apple Inc. (AAPL),
#' 1996-12-12 to 2004-05-14, sampled every 3 trading days. This replicates
#' the "apple" dataset from the Turing Change Point Dataset (TCPD)
#' benchmark (Van den Burg & Williams, 2020), a standard reference for
#' evaluating changepoint-detection algorithms; TCPD itself does not
#' redistribute the raw prices (Yahoo Finance license), so this copy was
#' downloaded independently with the same source, date range and sampling
#' interval documented in the TCPD "apple" dataset README. The series spans
#' the dot-com run-up, the September 2000 earnings-warning crash (a
#' ~52%, single-day drop, and the changepoint singled out by 4 of the 5
#' human annotators in the TCPD benchmark), and the subsequent recovery.
#' Used with [bsc_heterogeneous()].
#'
#' @format A data frame with 623 rows and 3 variables:
#' \describe{
#'   \item{date}{Date of observation, `1996-12-12` to `2004-05-14`.}
#'   \item{close}{Split-adjusted closing price, in USD.}
#'   \item{volume}{Daily trading volume.}
#' }
#'
#' @source Yahoo Finance (`AAPL`), retrieved via the \pkg{quantmod} package,
#'   replicating the sampling scheme of the TCPD "apple" dataset:
#'   <https://github.com/alan-turing-institute/TCPD/tree/master/datasets/apple>.
#'
#' @references
#' Van den Burg, G. J. J. and Williams, C. K. I. (2020). An evaluation of
#' change point detection algorithms. *arXiv:2003.06222*.
#'
#' @examples
#' data(apple_stock)
#' plot(apple_stock$date, apple_stock$close, type = "l",
#'      xlab = "", ylab = "Close (USD)")
#'
#' \donttest{
#' ## Isolate the September 2000 crash to recover it exactly (fitting the
#' ## full series pulls tau towards an earlier, competing regime change)
#' window <- apple_stock[apple_stock$date >= as.Date("2000-01-01") &
#'                          apple_stock$date <= as.Date("2001-09-30"), ]
#' t_std <- scale(seq_len(nrow(window)))[, 1]
#' fit <- bsc_heterogeneous(window$close, z = cbind(1, t_std), tau_init = 60,
#'                           delta = 10, n_burn = 2000, n_iter = 8000, thin = 2)
#' changepoint(fit)  # posterior median lands within a day or two of 2000-09-28
#' }
"apple_stock"
