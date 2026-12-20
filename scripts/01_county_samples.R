## County samples from the four public sources (Tables 1, 2 and S2 to S4).
##   Rscript --vanilla scripts/01_county_samples.R [pilot|expansion|national]     (default: all three)
## Reads data/raw/, writes data/counties/<sample>.rds and <sample>_selection.csv.
## Takes less than a minute. README.md gives the download settings and file names.
source(file.path("R", "setup.R"))
wanted <- positional()
if (!length(wanted)) wanted <- names(SAMPLES)
if (!all(wanted %in% names(SAMPLES))) stop("samples: ", paste(names(SAMPLES), collapse = ", "), call. = FALSE)

RAW <- file.path("data", "raw")
FILES <- c(mortality   = file.path(RAW, "wonder", "Multiple Cause of Death_2018-2024_Single Race.xls"),
    dispensing  = file.path(RAW, "cdc_dispensing", "2023County Opioid Dispensing Rates.csv"),
    poverty     = file.path(RAW, "acs", "ACSST5Y2023.S1701-Data.csv"),
    uninsurance = file.path(RAW, "acs", "ACSST5Y2023.S2701-Data.csv"),
    age65       = file.path(RAW, "acs", "ACSST5Y2023.S0101-Data.csv"),
    centroids   = file.path(RAW, "census_centroids", "CenPop2020_Mean_CO.txt"))
if (any(!file.exists(FILES))) stop("missing downloads:\n  ",
    paste(FILES[!file.exists(FILES)], collapse = "\n  "), call. = FALSE)
number <- function(x) suppressWarnings(as.numeric(x))

## ---- mortality: one row per county. County codes stay character strings.
## A row without a published count and rate is suppressed (1 to 9 deaths) or has no
## denominator (the former Connecticut counties). A county with no row is not a zero.
w <- utils::read.delim(FILES[["mortality"]], quote = "\"", colClasses = "character", check.names = FALSE,
    fill = TRUE)
w <- w[grepl("^[0-9]{5}$", w[["County Code"]]), ]
name <- strsplit(w[["County"]], ", ", fixed = TRUE)
mortality <- data.frame(fips = w[["County Code"]], county = vapply(name, `[`, "", 1),
    state = vapply(name, function(p) if (length(p) >= 2) p[2] else NA_character_, ""),
    deaths = suppressWarnings(as.integer(w[["Deaths"]])), population = number(w[["Population"]]),
    crude_rate = number(w[["Crude Rate"]]),
    published = !is.na(number(w[["Deaths"]])) & !is.na(number(w[["Crude Rate"]])))

## ---- dispensing: mean over the available years 2019 to 2023
d <- utils::read.csv(FILES[["dispensing"]], colClasses = c(STATE_COUNTY_FIP_U = "character"),
    check.names = FALSE)
d <- data.frame(fips = d$STATE_COUNTY_FIP_U, year = d$YEAR, rate = number(d$opioid_dispensing_rate))
d <- d[d$year %in% 2019:2023, ]
dispensing <- stats::aggregate(rate ~ fips, data = d, FUN = function(z) mean(z, na.rm = TRUE),
    na.action = stats::na.pass)
names(dispensing)[2] <- "dispensing"
dispensing$dispensing[is.nan(dispensing$dispensing)] <- NA

## ---- American Community Survey 2019-2023: first row codes, second row labels
acs <- function(file, code, label) {
  codes <- as.character(utils::read.csv(file, nrows = 1, header = FALSE, check.names = FALSE)[1, ])
  x <- utils::read.csv(file, skip = 2, header = FALSE, check.names = FALSE, colClasses = "character")
  names(x) <- codes
  id <- x[["GEO_ID"]]
  stats::setNames(data.frame(substr(id, nchar(id) - 4, nchar(id)), number(x[[code]])), c("fips", label))
}
margin <- function(file, code) {
  e <- acs(file, paste0(code, "E"), "estimate")
  m <- acs(file, paste0(code, "M"), "margin")
  z <- merge(e, m, by = "fips")
  data.frame(fips = z$fips, relative = z$margin / z$estimate)
}
survey <- Reduce(function(a, b) merge(a, b, by = "fips", all = TRUE),
    list(acs(FILES[["poverty"]], "S1701_C03_001E", "poverty"),
    acs(FILES[["uninsurance"]], "S2701_C05_001E", "uninsurance"),
    acs(FILES[["age65"]], "S0101_C02_030E", "age65")))

## ---- population-weighted centroids of the 2020 census
cen <- utils::read.csv(FILES[["centroids"]], fileEncoding = "UTF-8-BOM",
    colClasses = c(STATEFP = "character", COUNTYFP = "character"), check.names = FALSE)
centroids <- data.frame(fips = paste0(cen$STATEFP, cen$COUNTYFP), lon = as.numeric(cen$LONGITUDE),
    lat = as.numeric(cen$LATITUDE))
stopifnot(all(nchar(centroids$fips) == 5), !anyDuplicated(mortality$fips), !anyDuplicated(centroids$fips))

unit_scale <- function(x) (x - min(x)) / (max(x) - min(x))
for (s in wanted) {
  steps <- data.frame(step = character(), excluded = integer(), remaining = integer())
  step <- function(x, keep, label) {
    steps[nrow(steps) + 1, ] <<- list(label, sum(!keep), sum(keep))
    x[keep, , drop = FALSE]
  }
  x <- mortality
  if (!is.null(SAMPLES[[s]]$states)) x <- x[substr(x$fips, 1, 2) %in% SAMPLES[[s]]$states, ]
  x <- step(x, rep(TRUE, nrow(x)), "rows in the mortality export")
  x <- step(x, x$published, "published rate")
  for (source_table in list(dispensing, survey, centroids)) {
    before <- nrow(x)
    x <- merge(x, source_table, by = "fips")
    steps[nrow(steps) + 1, ] <- list(paste("matched to", paste(names(source_table)[-1], collapse = ", ")),
        before - nrow(x), nrow(x))
  }
  x <- x[order(x$fips), ]
  ## national sample before Alaska and Hawaii leave: only to show their effect on the coordinate scale
  if (s == "national") far <- x[!is.na(x$dispensing) & x$dispensing > 0, c("lon", "lat")]
  if (s == "national") x <- step(x, !x$state %in% c("AK", "HI"), "conterminous United States")
  x <- step(x, !is.na(x$dispensing), "dispensing rate available in at least one year")
  x <- step(x, x$dispensing > 0, "positive mean dispensing rate")
  stopifnot(nrow(x) == SAMPLES[[s]]$n,
      !anyNA(x[, c("crude_rate", "dispensing", "poverty", "uninsurance", "age65", "lon", "lat")]))
  if (s == "national") stopifnot(!any(x$state == "CT"))

  raw <- cbind(dispensing = log(x$dispensing), poverty = x$poverty, uninsurance = x$uninsurance,
      age65 = x$age65)
  X <- apply(raw, 2, unit_scale)
  dimnames(X) <- list(NULL, colnames(raw))
  ## longitude times the cosine of the mean latitude, then one scale for both axes
  mean_lat <- mean(x$lat)
  xy <- cbind(lon = x$lon * cos(mean_lat * pi / 180), lat = x$lat)
  low <- apply(xy, 2, min)
  span <- max(apply(xy, 2, max) - low)
  out <- list(sample = s, y = log(x$crude_rate), X = X, coords = sweep(xy, 2, low) / span,
      X_scale = data.frame(covariate = colnames(raw), lo = unname(apply(raw, 2, min)),
      hi = unname(apply(raw, 2, max)), log = colnames(raw) == "dispensing"),
      coords_scale = list(mean_latitude = mean_lat, span_degrees = span),
      county = data.frame(x[, c("fips", "county", "state", "deaths", "population", "crude_rate")],
      row.names = NULL))
  dir.create(dirname(counties_file(s)), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, counties_file(s))
  utils::write.csv(steps, file.path(dirname(counties_file(s)), paste0(s, "_selection.csv")),
      row.names = FALSE)
  say("\nranges: %s",
      paste(sprintf("%s %.2f to %.2f", colnames(raw), apply(cbind(x$dispensing, raw[, -1]), 2, min),
      apply(cbind(x$dispensing, raw[, -1]), 2, max)), collapse = "; "))
  say("coordinates: mean latitude %.3f, span %.3f degrees, scaled latitude 0 to %.3f", mean_lat, span,
      max(out$coords[, "lat"]))
  if (s == "national") {
    far <- cbind(far$lon * cos(mean(far$lat) * pi / 180), far$lat)
    wide <- max(apply(far, 2, max) - apply(far, 2, min))
    say("with Alaska and Hawaii (%d counties): mean latitude %.3f, span %.3f degrees, scaled latitude 0 to %.3f",
        nrow(far), mean(far[, 2]), wide, diff(range(far[, 2])) / wide)
  }
  if (s == "national") for (k in list(c("poverty", "S1701_C03_001"), c("uninsurance", "S2701_C05_001"),
      c("age65", "S0101_C02_030"))) {
    r <- margin(FILES[[k[1]]], k[2])
    r <- r$relative[match(x$fips, r$fips)]
    say("%s: relative 90%% margin of error, median %.3f, 90th percentile %.3f", k[1],
        stats::median(r, na.rm = TRUE), stats::quantile(r, 0.9, na.rm = TRUE))
  }
  if (s == "national") utils::write.csv(data.frame(fips = mortality$fips,
      status = ifelse(mortality$fips %in% x$fips, "analysed",
      ifelse(mortality$published, "not linked or no dispensing rate", "no published rate"))),
      file.path(dirname(counties_file(s)), "national_export_rows.csv"), row.names = FALSE)
  say("\n%s: %d counties, saved to %s", s, nrow(x), counties_file(s))
  print(steps, row.names = FALSE, right = FALSE)
}
