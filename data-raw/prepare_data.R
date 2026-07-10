# =============================================================================
# Prepare the real-data applications shipped with the package:
#
#   - copper: NIST "Hahn1" reference dataset (Hahn, T., NIST, Copper Thermal
#     Expansion Study), used with bsc_constant() in the thesis Section 4.2.1
#     ("Aplicacion: Datos de expansion termica del cobre").
#   - glucose_tolerance: inorganic plasma phosphate levels for 20 obese
#     patients (Chi & Reinsel, 1989), used with bsc_longitudinal_cs(),
#     bsc_longitudinal_ar1() and bsc_longitudinal_arma11() in the thesis
#     Section 4.2.3 ("Aplicacion: Datos de tolerancia a la insulina en
#     pacientes obesos").
#   - nile_flow: annual flow of the river Nile at Aswan, 1871-1970 (a tidy
#     copy of the base-R `datasets::Nile` series). A textbook single
#     changepoint benchmark (Cobb, 1978), used with bsc_constant().
#   - btc_usd_returns: daily BTC-USD log-returns, 2014-09-18 to 2017-12-31
#     (a subset of the full series chosen because it contains a single,
#     well-identified regime change, unlike the full 2014-2026 series).
#     Used with bsc_heterogeneous().
#   - apple_stock: daily split-adjusted AAPL close price, 1996-12-12 to
#     2004-05-14, replicating the "apple" dataset from the Turing Change
#     Point Dataset (TCPD) benchmark. Used with bsc_heterogeneous().
#
# All three are classic benchmark series widely used across changepoint-
# detection packages and papers (e.g. strucchange, bcp, changepoint, ecp,
# ruptures, TCPD), included here so the package's demonstrations are fully
# self-contained and reproducible offline.
#
# Not exported; run once (source(this file)) from the package root to
# regenerate the .rda files in data/.
# =============================================================================

copper <- read.csv("data-raw/copper.csv")
copper$temperature_kelvin <- as.numeric(copper$temperature_kelvin)
copper$thermal_expansion <- as.numeric(copper$thermal_expansion)
stopifnot(nrow(copper) == 236)

glucose_tolerance <- read.csv2("data-raw/glucose_tolerance.csv",
                                sep = ";", dec = ".")
names(glucose_tolerance) <- c("patient_id", "hours", "phosphate")
glucose_tolerance$patient_id <- as.integer(glucose_tolerance$patient_id)
glucose_tolerance$hours <- as.numeric(glucose_tolerance$hours)
glucose_tolerance$phosphate <- as.numeric(glucose_tolerance$phosphate)
stopifnot(nrow(glucose_tolerance) == 160,
          length(unique(glucose_tolerance$patient_id)) == 20)

nile_flow <- data.frame(year = as.integer(time(datasets::Nile)),
                         flow = as.numeric(datasets::Nile))
stopifnot(nrow(nile_flow) == 100)

btc_usd_full <- read.csv("data-raw/btc_usd_full.csv")
btc_usd_full$Date <- as.Date(btc_usd_full$Date)
btc_usd_full <- btc_usd_full[order(btc_usd_full$Date), ]
btc_usd_returns <- btc_usd_full[btc_usd_full$Date <= as.Date("2017-12-31"), ]
btc_usd_returns <- data.frame(date = btc_usd_returns$Date,
                               price = btc_usd_returns$Price,
                               log_return = btc_usd_returns$logRet)
rownames(btc_usd_returns) <- NULL
stopifnot(nrow(btc_usd_returns) == 1201)

apple_stock <- read.csv("data-raw/apple_tcpd.csv")
apple_stock$Date <- as.Date(apple_stock$Date)
apple_stock <- apple_stock[order(apple_stock$Date), ]
apple_stock <- data.frame(date = apple_stock$Date, close = apple_stock$Close,
                           volume = apple_stock$Volume)
rownames(apple_stock) <- NULL
stopifnot(nrow(apple_stock) == 623)

if (!dir.exists("data")) dir.create("data")
save(copper, file = "data/copper.rda", compress = "bzip2", version = 2)
save(glucose_tolerance, file = "data/glucose_tolerance.rda",
     compress = "bzip2", version = 2)
save(nile_flow, file = "data/nile_flow.rda", compress = "bzip2", version = 2)
save(btc_usd_returns, file = "data/btc_usd_returns.rda",
     compress = "bzip2", version = 2)
save(apple_stock, file = "data/apple_stock.rda", compress = "bzip2", version = 2)

cat("Saved data/copper.rda (", nrow(copper), "rows)\n")
cat("Saved data/glucose_tolerance.rda (", nrow(glucose_tolerance), "rows)\n")
cat("Saved data/nile_flow.rda (", nrow(nile_flow), "rows)\n")
cat("Saved data/btc_usd_returns.rda (", nrow(btc_usd_returns), "rows)\n")
cat("Saved data/apple_stock.rda (", nrow(apple_stock), "rows)\n")
