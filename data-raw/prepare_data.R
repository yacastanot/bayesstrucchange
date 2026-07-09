# =============================================================================
# Prepare the two real-data applications shipped with the package:
#
#   - copper: NIST "Hahn1" reference dataset (Hahn, T., NIST, Copper Thermal
#     Expansion Study), used with bsc_constant() in the thesis Section 4.2.1
#     ("Aplicacion: Datos de expansion termica del cobre").
#   - glucose_tolerance: inorganic plasma phosphate levels for 20 obese
#     patients (Chi & Reinsel, 1989), used with bsc_longitudinal_cs(),
#     bsc_longitudinal_ar1() and bsc_longitudinal_arma11() in the thesis
#     Section 4.2.3 ("Aplicacion: Datos de tolerancia a la insulina en
#     pacientes obesos").
#
# Not exported; run once (source(this file)) from the package root to
# regenerate data/copper.rda and data/glucose_tolerance.rda.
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

if (!dir.exists("data")) dir.create("data")
save(copper, file = "data/copper.rda", compress = "bzip2", version = 2)
save(glucose_tolerance, file = "data/glucose_tolerance.rda",
     compress = "bzip2", version = 2)

cat("Saved data/copper.rda (", nrow(copper), "rows) and",
    "data/glucose_tolerance.rda (", nrow(glucose_tolerance), "rows).\n")
