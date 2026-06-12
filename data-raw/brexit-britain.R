# Brexit and UK output: a synthetic-control panel.
#
# Treated unit: the United Kingdom, treated from the June 2016 EU membership
# referendum. Outcome: real GDP per capita (World Bank NY.GDP.PCAP.KD, constant
# 2015 US$). Built with the WDI and countrycode packages.
#
# Donor pool note: building the synthetic UK from EU states risks contamination,
# since Brexit plausibly affected EU economies too. The default pool is therefore
# non-EU advanced economies (the "doppelganger UK" approach, Born et al. 2019);
# `eu_donors` below is provided as an alternative.

library(WDI)
library(countrycode)

cl <- countrycode::codelist
eu <- cl$iso2c[!is.na(cl$eu28) & cl$eu28 == "EU"] # EU28 (includes GB)
eu_donors <- setdiff(eu, "GB")                    # EU27

treated <- "GB"
donors <- c("US", "CA", "JP", "AU", "NZ", "CH", "NO", "IS", "KR", "IL")

start <- 2000L
end <- 2021L

raw <- WDI(indicator = c(gdp_pc = "NY.GDP.PCAP.KD"),
           country = c(treated, donors), start = start, end = end)

# Keep a balanced panel: drop any country missing the outcome in any year.
complete <- tapply(raw$gdp_pc, raw$country, function(v) !anyNA(v))
raw <- raw[raw$country %in% names(complete)[complete], ]

brexit <- data.frame(
  country = as.character(raw$country),
  year = as.integer(raw$year),
  gdp_pc = raw$gdp_pc,
  treated = as.integer(raw$iso2c == treated & raw$year >= 2016L),
  stringsAsFactors = FALSE
)
brexit <- brexit[order(brexit$country, brexit$year), ]
rownames(brexit) <- NULL

# usethis::use_data(brexit, overwrite = TRUE)   # ship as a package dataset
