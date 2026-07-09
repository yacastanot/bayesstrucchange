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
#' Castano, Y. (2019). *Modelos de regresion con punto de cambio y varianza
#' heterogenea: propuestas bayesianas* (MSc thesis). Universidad Nacional de
#' Colombia. Chapter 4, Section 4.2.1.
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
#' Castano, Y. (2019). *Modelos de regresion con punto de cambio y varianza
#' heterogenea: propuestas bayesianas* (MSc thesis). Universidad Nacional de
#' Colombia. Chapter 4, Section 4.2.3.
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
