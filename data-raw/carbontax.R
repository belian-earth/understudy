# Sweden carbon tax: a synthetic-control panel (Andersson 2019, AEJ:EP).
#
# Per-capita transport CO2 emissions for 15 OECD countries, 1960-2005. Sweden
# adopted a carbon tax (and raised VAT on transport fuel) around 1990; Andersson
# finds transport CO2 fell ~11% relative to a synthetic control. A classic
# *environmental* synthetic-control study.
#
# Get the small replication file `carbontax_data.dta` (from Andersson's AEA
# replication package, or e.g. the carlos-mendez CO2-tax tutorials) and drop it
# in data-raw/, then run this script.
#
# Spec (for reference):
#   countries (15): Australia, Belgium, Canada, Denmark, France, Greece, Iceland,
#     Japan, New Zealand, Poland, Portugal, Spain, Sweden, Switzerland, USA
#   years 1960-2005; treatment: Sweden from 1990
#   outcome    CO2_transport_capita  (per-capita transport CO2, metric tons)
#   covariates GDP per capita, vehicles per capita, gas consumption per capita,
#              urban population share

dta <- "data-raw/carbontax_data.dta"
raw <- as.data.frame(haven::read_dta(dta))

carbontax <- data.frame(
  country = as.character(raw$country),
  year = as.integer(raw$year),
  co2 = raw$CO2_transport_capita,
  treated = as.integer(raw$country == "Sweden" & raw$year >= 1990L),
  stringsAsFactors = FALSE
)
carbontax <- carbontax[order(carbontax$country, carbontax$year), ]
rownames(carbontax) <- NULL

stopifnot(all(table(carbontax$country) == length(unique(carbontax$year)))) # balanced

# usethis::use_data(carbontax, overwrite = TRUE)
# Sanity check once shipped:
#   e <- understudy::sdid(carbontax, outcome = co2, unit = country,
#                         time = year, treatment = treated)
#   as.numeric(e)   # negative: the carbon tax reduced transport CO2
