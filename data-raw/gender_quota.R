# Parliamentary gender quotas: the staggered-adoption dataset shipped as
# `gender_quota`. Source: Bhalotra, Clarke, Gomes & Venkataramani (2022),
# "Maternal Mortality and Women's Political Power"; the balanced subset
# distributed with the Stata sdid command (Clarke et al. 2023) as
# quota_example.dta (https://www.damianclarke.net/stata/quota_example.dta).
#
# 119 countries, 1990-2015; reserved-seat gender quotas adopted in seven
# different years (2000, 2002, 2003, 2005, 2010, 2012, 2013) -> staggered.

dta <- "data-raw/quota_example.dta" # download from the URL above if absent
raw <- as.data.frame(haven::read_dta(dta))

gender_quota <- data.frame(
  country = as.character(raw$country),
  year = as.integer(raw$year),
  quota = as.integer(raw$quota),
  womparl = as.numeric(raw$womparl),
  lnmmrt = as.numeric(raw$lnmmrt),
  lngdp = as.numeric(raw$lngdp),
  stringsAsFactors = FALSE
)
gender_quota <- gender_quota[order(gender_quota$country, gender_quota$year), ]
rownames(gender_quota) <- NULL

usethis::use_data(gender_quota, overwrite = TRUE)
