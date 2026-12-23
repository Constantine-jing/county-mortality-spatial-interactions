## Figures 1 to 7 and S1 to S5, drawn at the size at which they are printed.
##   Rscript --vanilla scripts/10_figures.R [1 2 3 4 5 6 7 S1 S2 S3 S4 S5] [font=Arial]     (default: all)
## Options for the artwork submitted to the journal (the defaults draw every file as before):
##   keys=no key1=yes letters=yes   omit the keys that the captions repeat, keep the key of Figure 1,
##                                  and letter the panels of Figures 2 and 4
##   out=<folder>                   write somewhere other than output/figures/
## The submitted Figures 2 and 5 are the two panel files set one above the other on one page.
## Writes PDF files to output/figures/. Each figure needs only what is listed here:
##   1, 2     data/counties (national) and the county boundary file; package sf
##   3        data/counties (national)
##   4, S2    data/counties (national); 06_summarise_fit.R national; 03_gam_models.R fit national;
##            package mgcv
##   5, S1    data/counties (national); 06_summarise_fit.R national
##   6, 7     data/counties (national); 06_summarise_fit.R national; boundary file; package sf
##   S3, S4   08_residual_diagnostics.R
##   S5       the chains of the fits `national` and `pilot`
source(file.path("R", "setup.R"))
wanted <- positional()
ALL <- c(1:7, paste0("S", 1:5))
if (!length(wanted)) wanted <- ALL
if (!all(wanted %in% ALL)) stop("figures: ", paste(ALL, collapse = " "), call. = FALSE)
OUT <- option("out", file.path("output", "figures"))
KEYS_ON <- !identical(option("keys", "yes"), "no")
KEY1_ON <- KEYS_ON || identical(option("key1", "no"), "yes")
LETTERS_ON <- identical(option("letters", "no"), "yes")
# bold letter in the upper left corner of the page
corner_letter <- function(tag) if (LETTERS_ON) text(grconvertX(0.02, "inches", "user"),
    grconvertY(1, "ndc", "user") - yinch(0.02), tag, font = 2, adj = c(0, 1), xpd = NA)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
need_file <- function(f) {
  if (!file.exists(f)) stop(f, " is missing; see the list at the top of scripts/10_figures.R", call. = FALSE)
  f
}
summary_table <- function(fit,
    name) utils::read.csv(need_file(file.path("output", "summary", fit, paste0(name, ".csv"))))

## ---- type, sizes and colours shared by all figures
## The figures are set in Arial; font=<family> chooses another typeface. A family that is not
## installed is replaced by the default sans-serif face: type sizes stay, the widths of labels change.
typeface <- function(family) {
  registry <- function(hive) tryCatch(names(utils::readRegistry(
      "SOFTWARE\\Microsoft\\Windows NT\\CurrentVersion\\Fonts", hive)), error = function(e) NULL)
  listed <- if (.Platform$OS.type == "windows") c(registry("HLM"), registry("HCU")) else
      suppressWarnings(tryCatch(system2("fc-list", c(":", "family"), stdout = TRUE, stderr = FALSE),
      error = function(e) NULL))
  if (family %in% c("sans", "serif", "mono") || !length(listed) ||
      any(grepl(tolower(family), tolower(listed), fixed = TRUE))) return(family)
  say("the typeface %s is not installed; the default sans-serif face is used instead", family)
  "sans"
}
FAMILY <- typeface(option("font", "Arial"))
PS <- 8                              # axis titles and panel titles, in points
SMALL <- 7.5 / PS                    # tick labels and keys
NOTE <- 7 / PS                       # contour labels
THIN <- 0.6                          # line width of axes, ticks and boxes
TCL <- -0.3
LINE <- PS * 1.2 / 72                # height of one margin line, in inches
ARTICLE <- 446.70827 / 72.27         # text width of the article, in inches
SUPPLEMENT <- 6.5                    # width of the supplementary figures
MINUS <- "\u2212"
GS <- quote(italic(g)[italic(S)])
DIVERGING <- function(n) grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(n)
SEQUENTIAL <- grDevices::hcl.colors(255L, "Viridis")
INK <- "#1F4E79"                                      # Bayesian posterior mean
BAND <- grDevices::adjustcolor("#3366CC", 0.22)       # its pointwise 95% interval
BLUE <- "#2C7FB8"                                     # retained grid points, density curve
GREY_EXCLUDED <- "grey87"                             # maps: areas that were not analysed
GREY_CT <- "grey58"                                   # Connecticut planning regions
GREY_OUTSIDE <- "grey30"                              # analysed, outside the reporting region

draw_pdf <- function(name, width, height, draw) {
  f <- file.path(OUT, paste0(name, ".pdf"))
  grDevices::cairo_pdf(f, width = width, height = height, pointsize = PS, family = FAMILY)
  tryCatch(draw(), finally = grDevices::dev.off())
  say("wrote %s", f)
}
count <- function(n) format(n, big.mark = ",", trim = TRUE)
minus <- function(s) sub("^-", MINUS, s)
signed <- function(v, digits = 2) {
  s <- formatC(abs(v), format = "f", digits = digits)
  ifelse(abs(v) < 10^-digits / 2, s, paste0(ifelse(v < 0, MINUS, "+"), s))
}
colour_index <- function(v, lo, hi, n = 255L) pmin(pmax(round((v - lo) / (hi - lo) * (n - 1L)) + 1L, 1L), n)
## panels of a layout keep the full type size; margins in inches
inner <- function(mai) {
  par(mai = mai)
  par(cex = 1, las = 1, tcl = TCL, mgp = c(1.7, 0.5, 0))
}
## ticks and labels only; the box supplies the axis line
axis_thin <- function(side, at = axTicks(side), labels = minus(format(at, trim = TRUE)),
    gap = if (side == 1) 0.25 else 0.5) axis(side, at = at, labels = labels, lwd = 0, lwd.ticks = THIN,
    tcl = TCL, cex.axis = SMALL, mgp = c(3, gap, 0), las = 1)
box_thin <- function() box(lwd = THIN)
## bold tag and regular title above the top left corner of the panel. The invisible subscript gives
## titles with and without g_S one baseline.
panel_title <- function(tag, title = NULL, line = 0.35) {
  x <- par("usr")[1]
  tag <- if (is.null(title)) bquote(bold(.(tag))) else bquote(bold(.(tag)) * "  " * .(title))
  mtext(bquote(.(tag) * phantom(.(GS))), side = 3, line = line, at = if (par("xlog")) 10^x else x, adj = 0)
}
## vertical colour bar in the next panel of the layout. `caps` adds pointed ends in the end colours,
## for scales whose end colours also stand for values beyond the limits.
colour_bar <- function(pal, lo, hi, ticks, labels, mar, top = NULL, side = NULL, side_line = 2.6,
    caps = FALSE) {
  par(mar = mar, cex = 1)
  plot(NA, xlim = c(0, 1), ylim = c(lo, hi), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  rasterImage(grDevices::as.raster(matrix(rev(pal), ncol = 1L)), 0, lo, 1, hi, interpolate = FALSE)
  if (caps) {
    h <- strheight("M") * 0.9
    polygon(c(0, 1, 0.5), c(hi, hi, hi + h), col = pal[length(pal)], border = "grey30", lwd = THIN, xpd = NA)
    polygon(c(0, 1, 0.5), c(lo, lo, lo - h), col = pal[1], border = "grey30", lwd = THIN, xpd = NA)
  }
  rect(0, lo, 1, hi, border = "grey30", lwd = THIN)
  axis(4, at = ticks, labels = labels, las = 1, cex.axis = SMALL, tcl = -0.25, mgp = c(3, 0.45, 0), lwd = 0,
      lwd.ticks = THIN)
  if (!is.null(top)) mtext(top, side = 3, line = if (caps) 1 else 0.4, adj = 0)
  if (!is.null(side)) mtext(side, side = 4, line = side_line, las = 0)
}
## the whole page as one panel measured in inches, for a key shared by all panels
page <- function(width, height) {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), cex = 1, new = TRUE)
  plot.new()
  plot.window(c(0, width), c(0, height), xaxs = "i", yaxs = "i")
}
## one row of key entries in a panel measured in inches: swatch[[k]](x0, x1, y) draws the k-th sample.
## Centred unless `left` is given.
key_row <- function(labels, swatch, y, seg, gap, sep, left = NULL) {
  w <- strwidth(labels, cex = SMALL) + seg + gap
  x <- cumsum(c(0, (w + sep)[-length(w)])) +
      if (is.null(left)) (par("usr")[2] - sum(w) - sep * (length(w) - 1)) / 2 else left
  for (k in seq_along(labels)) {
    swatch[[k]](x[k], x[k] + seg, y)
    text(x[k] + seg + gap, y, labels[k], adj = c(0, 0.5), cex = SMALL)
  }
}
## grid points drawn as one raster image, so that neighbouring tiles have no seams
tiles_at <- function(x, y, col, du, dv) {
  ix <- as.integer(round((x - min(x)) / du)) + 1L
  iy <- as.integer(round((y - min(y)) / dv)) + 1L
  m <- matrix("#FFFFFF00", max(iy), max(ix))
  m[cbind(max(iy) + 1L - iy, ix)] <- col
  rasterImage(grDevices::as.raster(m), min(x) - du / 2, min(y) - dv / 2, max(x) + du / 2, max(y) + dv / 2,
      interpolate = FALSE)
}

if (any(wanted %in% c(1:7, "S1", "S2"))) {
  x <- read_counties("national")
  poverty <- to_original(x, "poverty", x$X[, "poverty"])
  uninsured <- to_original(x, "uninsurance", x$X[, "uninsurance"])
}

## ---- county boundaries: conterminous states, equal-area projection, generalised to 1 km for display.
## State outlines are the unions of the county polygons.
if (any(wanted %in% c("1", "2", "6", "7"))) {
  need_package("sf")
  f <- need_file(file.path("data", "raw", "boundaries", "cb_2023_us_county_500k.shp"))
  areas <- sf::st_read(f, quiet = TRUE)
  areas <- sf::st_transform(areas[!areas$STATEFP %in% c("02", "15", "60", "66", "69", "72", "78"), ], 5070)
  simplify <- function(g) sf::st_simplify(g, preserveTopology = TRUE, dTolerance = 1000)
  geom <- simplify(sf::st_geometry(areas))
  e <- sf::st_is_empty(geom)
  if (any(e)) geom[e] <- sf::st_geometry(areas)[e]
  states <- simplify(sf::st_geometry(stats::aggregate(areas["STATEFP"], by = list(areas$STATEFP),
      FUN = function(z) z[1])))
  bb <- sf::st_bbox(geom)
  ASPECT <- unname((bb["ymax"] - bb["ymin"]) / (bb["xmax"] - bb["xmin"]))
  row_of <- match(areas$GEOID, x$county$fips)
  analysed <- !is.na(row_of)
  connecticut <- areas$STATEFP == "09"
  stopifnot(sum(analysed) == nrow(x$X), !any(analysed & connecticut))
  excluded_keys <- sprintf(c("Other excluded areas (%s)", "Connecticut planning regions (%s)"),
      count(c(sum(!analysed & !connecticut), sum(connecticut))))
  draw_map <- function(fill, mar) {
    par(mar = mar, cex = 1)
    plot(geom, col = fill, border = grDevices::adjustcolor("grey20", 0.40), lwd = 0.20)
    plot(states, col = NA, border = "grey15", lwd = 0.47, add = TRUE)
  }
  ## key of filled boxes; its top left corner is `top` inches above the bottom edge of the page
  map_key <- function(top, labels, fill) legend(grconvertX(0.02, "inches", "user"),
      grconvertY(top, "inches", "user"), legend = labels, fill = fill, border = "grey30", bty = "n",
      cex = SMALL, x.intersp = 0.6, y.intersp = 1.05, xpd = NA)
}
if ("1" %in% wanted) {
  st <- utils::read.csv(need_file(file.path("data", "counties", "national_export_rows.csv")),
      colClasses = "character")
  code <- sub("^46102$", "46113", areas$GEOID)
  # Oglala Lakota County keeps its former code in the mortality export
  s <- st$status[match(code, st$fips)]
  kind <- ifelse(analysed, 1, ifelse(connecticut, 4,
      ifelse(is.na(s), 3, ifelse(s == "no published rate", 2, 5))))
  COL <- c("#4292C6", "grey88", "grey70", "grey30", "#E08214")
  keys <- sprintf(c("Analysed counties (%s)", "Suppressed counts, 1\u20139 deaths (%s)",
      "No export record (%s)", "Connecticut planning regions (%s)",
      "Unmatched code or missing or zero mean dispensing (%s)"), count(tabulate(kind, 5)))
  W <- 0.95 * ARTICLE
  MAP <- (W - 0.06) * ASPECT + 0.06
  draw_pdf("figure_1", W, MAP + 0.52, function() {
    layout(matrix(1:2, ncol = 1), heights = c(MAP, 0.52))
    draw_map(COL[kind], c(0.1, 0.2, 0.2, 0.2))
    plot(geom[kind == 5], col = NA, border = "black", lwd = 1, add = TRUE)      # small areas, outlined
    par(mar = c(0, 0, 0, 0), cex = 1)
    plot.new()
    plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    if (KEY1_ON)
    for (i in list(1:3, 4:5)) legend(if (i[1] == 1L) 0.02 else 0.44, 1.02, legend = keys[i], fill = COL[i],
        border = c(rep("grey30", 4), "black")[i], bty = "n", cex = SMALL, x.intersp = 0.6, y.intersp = 1.05)
  })
}
if ("2" %in% wanted) {
  lo <- min(x$y)
  hi <- max(x$y)
  pal <- grDevices::hcl.colors(256L, "Viridis")
  fill <- ifelse(connecticut, GREY_CT, GREY_EXCLUDED)
  fill[analysed] <- pal[colour_index(x$y[row_of[analysed]], lo, hi, 256L)]
  rates <- c(5, 10, 20, 40, 80, 160)
  W <- 0.88 * ARTICLE
  draw_pdf("figure_2a", W, (W - 0.72 - 0.04) * ASPECT + 0.20, function() {
    layout(matrix(1:2, nrow = 1), widths = c(W - 0.72, 0.72))
    draw_map(fill, c(1.2, 0.1, 0.1, 0.1))
    if (KEYS_ON) map_key(0.50, excluded_keys, c(GREY_EXCLUDED, GREY_CT))
    corner_letter("A")
    t <- rates[log(rates) >= lo & log(rates) <= hi]
    colour_bar(pal, lo, hi, log(t), sprintf("%g", t), mar = c(3.2, 0.5, 2.2, 3.6),
        side = "Deaths per 100,000 person-years", side_line = 2.35)
  })
  draw_pdf("figure_2b", 4.4, 2.45, function() {
    par(mar = c(3.0, 3.4, 0.4, 0.5), las = 1, cex = 1, mgp = c(2.2, 0.5, 0), tcl = TCL)
    hist(x$y, breaks = 40, freq = FALSE, col = "grey86", border = "grey45", lwd = 0.5, xlab = "", ylab = "",
        main = "", axes = FALSE, ylim = c(-0.04, 0.92), yaxs = "i")
    t <- rates[log(rates) >= lo - 0.2 & log(rates) <= hi + 0.2]
    axis(1, at = log(t), labels = sprintf("%g", t), lwd = THIN, lwd.ticks = THIN, cex.axis = SMALL,
        mgp = c(3, 0.35, 0))
    axis(2, at = seq(0, 0.8, 0.2), lwd = THIN, lwd.ticks = THIN, cex.axis = SMALL)
    title(xlab = "Deaths per 100,000 person-years (log scale)", line = 1.7)
    title(ylab = "Density of log rates", line = 2.3)
    lines(density(x$y), lwd = 1.6, col = BLUE)
    # one tick per county, below the zero line
    segments(x$y, -0.034, x$y, -0.008, lwd = 0.4, col = grDevices::adjustcolor("grey20", 0.30))
    corner_letter("B")
  })
}
if ("3" %in% wanted) {
  g <- evaluation_grid()
  S <- in_support(x$X[, "poverty"], x$X[, "uninsurance"], g[, "u"], g[, "v"])
  pu <- to_original(x, "poverty", g[, "u"])
  pv <- to_original(x, "uninsurance", g[, "v"])
  h <- grDevices::chull(x$X[, "poverty"], x$X[, "uninsurance"])
  b2 <- to_original(x, "poverty", stats::quantile(x$X[, "poverty"], SUPPORT_PERCENTILES))
  b3 <- to_original(x, "uninsurance", stats::quantile(x$X[, "uninsurance"], SUPPORT_PERCENTILES))
  draw_pdf("figure_3", 0.90 * ARTICLE, 4.20, function() {
    par(mar = c(2.9, 3.1, 3.1, 0.5), las = 1, cex = 1, mgp = c(1.9, 0.5, 0), tcl = TCL)
    plot(NA, xlim = range(pu), ylim = range(pv), xlab = "", ylab = "", axes = FALSE)
    points(pu[!S], pv[!S], pch = 0, cex = 0.62, lwd = 0.5, col = "grey62")
    points(pu[S], pv[S], pch = 15, cex = 0.70, col = grDevices::adjustcolor(BLUE, 0.80))
    points(poverty, uninsured, pch = 16, cex = 0.30, col = grDevices::adjustcolor("grey10", 0.45))
    polygon(poverty[h], uninsured[h], border = "grey10", lty = 2, lwd = 1.0)
    rect(b2[1], b3[1], b2[2], b3[2], border = "grey10", lty = 3, lwd = 1.3)
    axis_thin(1)
    axis_thin(2)
    box_thin()
    title(xlab = "% below poverty", line = 1.7)
    title(ylab = "% uninsured", line = 2.0)
    ## key in two rows above the plot, so that it covers no grid point
    em <- strwidth("M", cex = SMALL)
    row <- 1.75 * strheight("M", cex = SMALL)
    y <- grconvertY(1, "npc", "user") + row
    entry <- function(x, y, label, ...) {
      if (is.null(list(...)$lty)) points(x + 0.8 * em, y, xpd = NA, ...) else
          segments(x, y, x + 2.6 * em, y, xpd = NA, ...)
      x <- x + if (is.null(list(...)$lty)) 2.0 * em else 3.3 * em
      text(x, y, label, adj = c(0, 0.5), cex = SMALL, xpd = NA)
      x + strwidth(label, cex = SMALL) + 2.2 * em
    }
    x0 <- par("usr")[1]
    if (KEYS_ON) {
    x1 <- entry(x0, y + row, "Excluded grid point", pch = 0, col = "grey62", cex = 0.8, lwd = 0.6)
    x1 <- entry(x1, y + row, "Retained grid point", pch = 15, col = BLUE, cex = 0.9)
    entry(x1, y + row, "County", pch = 16, col = "grey10", cex = 0.5)
    x1 <- entry(x0, y, "Convex hull", lty = 2, col = "grey10", lwd = 1.0)
    entry(x1, y, "1st\u201399th percentile rectangle", lty = 3, col = "grey10", lwd = 1.3)
    }
  })
}

## ---- main effects. mgcv centres each term of the additive GAM (no spatial term) over the counties;
## for the grid-centred curves its average over the same 101 grid values is removed.
if (any(wanted %in% c("4", "S2"))) {
  need_package("mgcv")
  suppressPackageStartupMessages(library(mgcv))
  e <- summary_table("national", "main_effects")
  m <- readRDS(need_file(file.path("output", "gam", "national_models.rds")))$additive
  x101 <- seq(0, 1, length.out = 101L)
  nd <- m$model[rep(1L, 101L), ]
  for (v in setdiff(names(nd), "y")) nd[[v]] <- x101
  gam_county <- predict(m, nd, type = "terms")[, 1:4]
  gam_grid <- sweep(gam_county, 2, colMeans(gam_county))
  TITLE <- c("Dispensing", "Poverty", "Uninsurance", "Aged 65 years or older")
  XLAB <- c("Prescriptions per 100 persons", "% below poverty", "% uninsured", "% aged 65 years or older")
  KEYS <- c("Bayesian posterior mean", "Pointwise 95% credible intervals", "Non-spatial additive GAM")
  swatches <- function(h) list(function(a, b, y) segments(a, y, b, y, lwd = 1.7, col = INK),
      function(a, b, y) rect(a, y - h, b, y + h, col = BAND, border = NA),
      function(a, b, y) segments(a, y, b, y, lwd = 1.2, lty = 2, col = "grey10"))
  curve_of <- function(j, r) {
    z <- e[e$covariate == COVARIATES[j], ]
    list(x = z$x, mean = z[[paste0(r, "_mean")]], lo = z[[paste0(r, "_lo")]], hi = z[[paste0(r, "_hi")]],
        gam = (if (r == "grid") gam_grid else gam_county)[, j], rug = to_original(x, COVARIATES[j], x$X[, j]))
  }
  ## interval, zero line, 1st and 99th percentiles (dotted), the two curves and one rug tick per county
  effect_panel <- function(z, j, ylim, labels = TRUE) {
    plot(z$x, z$mean, type = "n", log = if (j == 1L) "x" else "", ylim = ylim, xlab = "", ylab = "",
        axes = FALSE)
    polygon(c(z$x, rev(z$x)), c(z$lo, rev(z$hi)), col = BAND, border = NA)
    abline(h = 0, col = "grey70", lwd = 0.5)
    abline(v = stats::quantile(z$rug, c(0.01, 0.99)), lty = 3, col = "grey40", lwd = 0.7)
    lines(z$x, z$mean, lwd = 1.7, col = INK)
    lines(z$x, z$gam, lwd = 1.2, lty = 2, col = "grey10")
    rug(z$rug, ticksize = 0.025, lwd = 0.4, col = grDevices::adjustcolor("grey20", 0.35), quiet = TRUE)
    at <- if (j == 1L) c(0.1, 1, 10, 100) else axTicks(1)
    axis_thin(1, at, if (!labels) FALSE else if (j == 1L) c("0.1", "1", "10", "100") else
        format(at, trim = TRUE))
    at <- axTicks(2)
    axis_thin(2, at, minus(formatC(at, format = "f", digits = 1)))
    box_thin()
  }
  if ("4" %in% wanted) {
    W <- 0.88 * ARTICLE
    TRIM <- 12 / 72                  # empty strip at the bottom, cut off where the figure is included
    H <- 4.42 + TRIM
    draw_pdf("figure_4", W, H, function() {
      par(mfrow = c(2, 2), oma = c(TRIM / LINE, 1.3, 1.9, 0), las = 1, tcl = TCL)
      for (j in 1:4) {
        z <- curve_of(j, "grid")
        par(mar = c(3.0, 2.6, 1.7, 0.6), cex = 1, mgp = c(1.8, 0.4, 0))
        effect_panel(z, j, range(z$lo, z$hi, z$gam))
        title(xlab = paste0(XLAB[j], if (j == 1L) " (log scale)"), line = 1.55)
        if (LETTERS_ON) panel_title(LETTERS[j], TITLE[j]) else
        mtext(TITLE[j], side = 3, line = 0.35, adj = 0)
      }
      mtext("Centred effect (log rate)", side = 2, outer = TRUE, line = 0.3, las = 0,
          at = c(0.775, 0.275) + TRIM / H * c(0.225, 0.725))
      page(W, H)
      if (KEYS_ON)
      key_row(KEYS, swatches(0.045), H - 0.13, seg = 0.20, gap = 0.06, sep = 0.13, left = 0.42)
    })
  }
  if ("S2" %in% wanted) {
    LEFT <- c(0.56, 0.33, 0.33, 0.33)
    PW <- (SUPPLEMENT - sum(LEFT) - 4 * 0.05) / 4
    wd <- LEFT + PW + 0.05
    ht <- c(0.23, 0.09) + 1.42 + c(0.09, 0.40)
    H <- sum(ht) + 0.26              # the key takes 0.26 in above the panels
    draw_pdf("figure_S2", sum(wd), H, function() {
      layout(matrix(1:8, nrow = 2), widths = wd, heights = ht + c(0.26, 0))
      fits <- function(s, room) strwidth(s, units = "inches") <= room
      for (j in 1:4) {
        z <- list(curve_of(j, "grid"), curve_of(j, "county"))
        yl <- range(unlist(lapply(z, `[`, c("lo", "hi", "gam"))))
        for (k in 1:2) {
          inner(c(c(0.09, 0.40)[k], LEFT[j], c(0.23 + 0.26, 0.09)[k], 0.05))
          effect_panel(z[[k]], j, yl, labels = k == 2L)
          ## a title wider than its panel (last column) is set flush right
          if (k == 1L) mtext(TITLE[j], side = 3, line = 0.35, adj = if (fits(TITLE[j], PW + 0.05)) 0 else 1)
          if (k == 2L) mtext(XLAB[j], side = 1, line = 1.55,
              adj = if (j == 1L || fits(XLAB[j], PW + 0.10)) 0.5 else 1)
          if (j == 1L) mtext(c("Grid-centred effect (log rate)", "County-centred effect (log rate)")[k],
              side = 2, line = 2.6, las = 0)
        }
      }
      page(sum(wd), H)
      key_row(KEYS, swatches(0.055), H - 0.12, seg = 0.26, gap = 0.06, sep = 0.30)
    })
  }
}

## ---- the national interaction at the supported grid points
if (any(wanted %in% c("5", "S1"))) {
  s <- summary_table("national", "surface")
  cr <- summary_table("national", "corners")
  dg <- summary_table("national", "diagnostics")
  value <- function(q) dg$value[dg$quantity == q]
  gu <- to_original(x, "poverty", seq(0, 1, length.out = GRID_SIZE))
  gv <- to_original(x, "uninsurance", seq(0, 1, length.out = GRID_SIZE))
  du <- diff(gu)[1]
  dv <- diff(gv)[1]
  flag <- excludes_zero(s$supported_lo, s$supported_hi)
  sd <- s$supported_sd
  ld <- log10(pmax(s$within_0.075, 1))
  tk <- c(1, 3, 10, 30, 100, 300)
  tk <- tk[tk <= max(s$within_0.075)]
  sd_tk <- seq(0, 0.15, 0.05)
  sd_tk <- sd_tk[sd_tk <= max(sd)]
  xr <- range(s$u) + c(-1, 1) * du / 2
  yr <- range(s$v) + c(-1, 1) * dv / 2
  ## the grid points with the largest absolute posterior mean: among those with at least 10 counties
  ## within 0.075 (diamond) and overall (star)
  top <- s[match(c(value("extreme_point_with_10_counties"), value("extreme_point")), s$grid_point), ]
  ## white with a black outline; `hollow` leaves the colour of the grid point visible
  mark <- function(px, py, lwd, hollow) {
    if (hollow) polygon(px, py, border = "white", lwd = lwd + 1.3, xpd = NA)
    polygon(px, py, col = if (hollow) NA else "white", border = "black", lwd = lwd, xpd = NA)
  }
  star <- function(x, y, r, lwd = 0.8, hollow = FALSE) {
    a <- pi / 2 + (0:9) * pi / 5
    r <- rep(c(1, 0.42), 5) * r
    mark(x + xinch(r * cos(a)), y + yinch(r * sin(a)), lwd, hollow)
  }
  diamond <- function(x, y, r, lwd = 0.8, hollow = FALSE) mark(x + xinch(c(0, 1, 0, -1) * r * 0.82),
      y + yinch(c(1, 0, -1, 0) * r), lwd, hollow)
  outlines <- function() {
    star(top$u[2], top$v[2], 0.066, 0.7, hollow = TRUE)
    diamond(top$u[1], top$v[1], 0.060, 0.7, hollow = TRUE)
  }
  ## grid points whose pointwise 95% interval excludes zero
  crosses <- function(cex, halo = FALSE) {
    if (halo) points(s$u[flag], s$v[flag], pch = 4, cex = cex, lwd = 1.9, col = "white")
    points(s$u[flag], s$v[flag], pch = 4, cex = cex, lwd = 0.9)
  }
  ## a panel of coloured grid points: opened, then given its axes
  open_panel <- function(col, left, right = 0.04, raster = FALSE) {
    par(cex = 1, mai = c(0.40, left, 0.24, right), las = 1, mgp = c(1.7, 0.5, 0), tcl = TCL)
    plot(NA, xlim = xr, ylim = yr, xlab = "", ylab = "", xaxs = "i", yaxs = "i", axes = FALSE)
    if (raster) tiles_at(s$u, s$v, col, du, dv) else
        rect(s$u - du / 2, s$v - dv / 2, s$u + du / 2, s$v + dv / 2, col = col, border = col, lwd = 0.3)
  }
  close_panel <- function(ylab = TRUE) {
    axis_thin(1, seq(10, 30, 5))
    axis_thin(2, seq(5, 20, 5))
    box_thin()
    title(xlab = "% below poverty", line = 1.55)
    if (ylab) title(ylab = "% uninsured", line = 1.75)
  }
}
if ("5" %in% wanted) {
  lim <- max(abs(s$supported_mean))
  pal <- DIVERGING(101L)
  Z <- matrix(NA_real_, GRID_SIZE, GRID_SIZE)
  Z[s$grid_point] <- s$supported_mean
  # the dots of panel A: the counties within the plotting window, which ends at the outer supported grid points
  inside <- poverty >= xr[1] & poverty <= xr[2] & uninsured >= yr[1] & uninsured <= yr[2]
  ## Contour lines 0.05 apart, the zero line heavier. A line that is long enough carries one signed
  ## label, set along the line in a gap, at the point farthest from the marks in `busy` and from the
  ## labels already placed. A line with no free place is left without a label.
  contours <- function(busy) {
    inch <- function(px, py) cbind(grconvertX(px, "user", "inches"), grconvertY(py, "user", "inches"))
    user <- function(q) list(x = grconvertX(q[, 1], "inches", "user"),
        y = grconvertY(q[, 2], "inches", "user"))
    busy <- inch(busy[, 1], busy[, 2])
    edge <- inch(xr, yr)
    cl <- grDevices::contourLines(gu, gv, Z, levels = pretty(range(Z, na.rm = TRUE), 10))
    for (l in cl[order(-vapply(cl, function(l) length(l$x), 1L))]) {
      zero <- abs(l$level) < 1e-12
      col <- if (zero) "grey10" else "grey25"
      lwd <- if (zero) 1.1 else 0.5
      p <- inch(l$x, l$y)
      step <- sqrt(rowSums(diff(p)^2))
      len <- sum(step)
      lab <- if (zero) "0" else signed(l$level)
      half <- strwidth(lab, units = "inches", cex = NOTE) / 2 + 0.035
      d <- seq(0, len, length.out = max(50L, ceiling(len / 0.01)))       # points along the line
      q <- apply(p, 2, function(v) stats::approx(c(0, cumsum(step)), v, d)$y)
      slope <- function(i) {
        a <- max(1L, i - 6L)
        b <- min(length(d), i + 6L)
        atan2(q[b, 2] - q[a, 2], q[b, 1] - q[a, 1])
      }
      ok <- if (len > 4.5 * half) which(d > 1.6 * half & d < len - 1.6 * half &
          q[, 1] > edge[1, 1] + half + 0.02 & q[, 1] < edge[2, 1] - half - 0.02 &
          q[, 2] > edge[1, 2] + 0.09 & q[, 2] < edge[2, 2] - 0.09) else integer(0)
      ## distance to the nearest mark, or -1 if a mark lies in the rectangle of the label
      room <- vapply(ok, function(i) {
        dx <- busy[, 1] - q[i, 1]
        dy <- busy[, 2] - q[i, 2]
        along <- dx * cos(slope(i)) + dy * sin(slope(i))
        across <- dy * cos(slope(i)) - dx * sin(slope(i))
        if (any(abs(along) < half + 0.036 & abs(across) < 0.078)) -1 else min(sqrt(dx^2 + dy^2))
      }, 0)
      if (!any(room >= 0)) {
        lines(l$x, l$y, col = col, lwd = lwd)
        next
      }
      i <- ok[which.max(room)]
      a <- slope(i) * 180 / pi
      a <- if (a > 100) a - 180 else if (a <= -80) a + 180 else a          # never upside down
      for (part in list(d < d[i] - half, d > d[i] + half)) lines(user(q[part, , drop = FALSE]), col = col,
          lwd = lwd)
      text(grconvertX(q[i, 1], "inches", "user"), grconvertY(q[i, 2], "inches", "user"), lab, srt = a,
          cex = NOTE, col = "grey10")
      busy <- rbind(busy, t(q[i, ] + outer(c(cos(a * pi / 180), sin(a * pi / 180)), seq(-1, 1, 0.5) * half)))
    }
  }
  W <- 6
  LEFT <- 0.46
  BAR <- 0.70
  bar_mar <- c(0.40 / LINE, 0.4, 0.24 / LINE, 3.4)
  draw_pdf("figure_5a", W, 4.05, function() {
    layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), widths = c(W - BAR, BAR), heights = c(3.50, 0.55))
    open_panel(pal[colour_index(s$supported_mean, -lim, lim, 101L)], LEFT, 0.06)
    ## labels of the four corners: midway between two rows of grid points, left of a and c and right
    ## of b and d, where they cover no cross
    lab <- sprintf("%s (%.1f, %.1f)", cr$corner, cr$u, cr$v)
    w <- strwidth(lab, cex = SMALL, font = 2) / 2
    h <- strheight("0", cex = SMALL, font = 2) / 2 + yinch(0.022)
    cx <- cr$u + c(-1, 1, -1, 1) * (xinch(0.10) + w)
    cy <- vapply(cr$v, function(v) max(s$v[s$v < v]), 0) + dv / 2
    w <- w + xinch(0.03)
    covered <- vapply(1:4, function(k) any(abs(s$u[flag] - cx[k]) < w[k] + xinch(0.034) &
        abs(s$v[flag] - cy[k]) < h + yinch(0.034)), TRUE)
    if (any(covered)) warning("Figure 5: a corner label covers a cross", call. = FALSE)
    contours(rbind(cbind(s$u[flag], s$v[flag]), cbind(cr$u, cr$v), cbind(top$u, top$v),
        do.call(rbind, lapply(1:4, function(k) as.matrix(expand.grid(
        seq(cx[k] - w[k], cx[k] + w[k], length.out = 9), seq(cy[k] - h, cy[k] + h, length.out = 3)))))))
    points(poverty[inside], uninsured[inside], pch = 16, cex = 0.28,
        col = grDevices::adjustcolor("grey10", 0.38))
    segments(cr$u[c(1, 3, 1, 2)], cr$v[c(1, 3, 1, 1)], cr$u[c(2, 4, 3, 4)], cr$v[c(2, 4, 3, 4)], lty = 2,
        lwd = 0.9, col = "grey10")
    star(top$u[2], top$v[2], 0.082)
    diamond(top$u[1], top$v[1], 0.078)
    crosses(0.80)                    # on top of the star and the diamond, so that all remain visible
    points(cr$u, cr$v, pch = 22, bg = "gold", cex = 1.55, lwd = 0.9)
    for (k in 1:4) {
      rect(cx[k] - w[k], cy[k] - h, cx[k] + w[k], cy[k] + h, col = grDevices::adjustcolor("white", 0.90),
          border = "grey35", lwd = 0.5)
      text(cx[k], cy[k], lab[k], cex = SMALL, font = 2)
    }
    close_panel()
    panel_title("A", bquote("Posterior mean of " * .(GS)))
    t <- seq(-0.3, 0.3, 0.1)
    colour_bar(pal, -lim, lim, t, signed(t), mar = bar_mar)
    ## key in two columns
    par(mai = c(0, 0, 0, 0), cex = 1)
    plot.new()
    plot.window(c(0, W), c(0, 0.55), xaxs = "i", yaxs = "i")
    y <- 0.465 - (0:2) * 0.15
    a <- LEFT + 0.07
    b <- LEFT + 2.68
    key <- function(x, y, label) text(x + 0.17, y, label, adj = c(0, 0.5), cex = SMALL)
    if (KEYS_ON) {
    points(a, y[1], pch = 16, cex = 0.45, col = "grey10")
    key(a, y[1], "County")
    points(a, y[2], pch = 4, cex = 0.80, lwd = 0.9)
    key(a, y[2], "Pointwise 95% credible interval excludes zero")
    points(a, y[3], pch = 22, bg = "gold", cex = 1.3, lwd = 0.9)
    key(a, y[3], "Quartile combination (poverty %, uninsured %)")
    star(b, y[1], 0.075)
    key(b, y[1], "Largest absolute posterior mean overall")
    diamond(b, y[2], 0.070)
    key(b, y[2:3], c("Largest absolute posterior mean with at least", "10 nearby counties"))
    }
  })
  draw_pdf("figure_5b", W, 2.20, function() {
    layout(matrix(1:4, nrow = 1), widths = rep(c((W - 2 * BAR) / 2, BAR), 2))
    open_panel(SEQUENTIAL[colour_index(ld, 0, max(ld))], LEFT)
    close_panel()
    panel_title("B", "Counties within radius 0.075")
    crosses(0.55, halo = TRUE)
    outlines()
    colour_bar(SEQUENTIAL, 0, max(ld), log10(tk), tk, mar = bar_mar)
    open_panel(rev(SEQUENTIAL)[colour_index(sd, 0, max(sd))], LEFT)
    close_panel()
    panel_title("C", bquote("Posterior standard deviation of " * .(GS)))
    outlines()
    colour_bar(rev(SEQUENTIAL), 0, max(sd), sd_tk, sprintf("%.2f", sd_tk), mar = bar_mar)
  })
}
if ("S1" %in% wanted) {
  z <- abs(s$supported_mean) / sd
  mult <- value("simultaneous_multiplier")             # end of the scale of panel (c)
  heat <- grDevices::hcl.colors(255L, "YlOrRd", rev = TRUE)
  LEFT <- c(0.42, 0.25, 0.25)
  BAR <- c(0.06, 0.11, 0.33)                           # gap, bar, tick labels
  wd <- c(rbind(LEFT + 1.32 + 0.04, sum(BAR)))
  bar <- function(pal, hi, ticks, labels) colour_bar(pal, 0, hi, ticks, labels,
      mar = c(0.40, BAR[1], 0.24, BAR[3]) / LINE)
  draw_pdf("figure_S1", sum(wd), 0.40 + 1.86 + 0.24, function() {
    layout(matrix(1:6, nrow = 1), widths = wd)
    open_panel(SEQUENTIAL[colour_index(ld, 0, max(ld))], LEFT[1], raster = TRUE)
    close_panel()
    crosses(0.55, halo = TRUE)
    outlines()
    panel_title("(a)", "Counties within 0.075")
    bar(SEQUENTIAL, max(ld), log10(tk), tk)
    open_panel(rev(SEQUENTIAL)[colour_index(sd, 0, max(sd))], LEFT[2], raster = TRUE)
    close_panel(ylab = FALSE)
    outlines()
    panel_title("(b)", bquote("Posterior SD of " * .(GS)))
    bar(rev(SEQUENTIAL), max(sd), sd_tk, sprintf("%.2f", sd_tk))
    open_panel(heat[colour_index(z, 0, mult)], LEFT[3], raster = TRUE)
    close_panel(ylab = FALSE)
    crosses(0.55, halo = TRUE)
    # circles: the pointwise 99% interval also excludes zero
    i <- s$pointwise_99_excludes_zero
    points(s$u[i], s$v[i], pch = 1, cex = 0.95, lwd = 0.8)
    panel_title("(c)", "|Posterior mean| / SD")
    bar(heat, mult, c(0:3, mult), c(0:3, sprintf("%.2f", mult)))
  })
}

## ---- maps of the fitted effects
if (any(wanted %in% c("6", "7"))) {
  v <- utils::read.csv(need_file(file.path("output", "summary", "national", "counties.csv")),
      colClasses = c(fips = "character"))
  stopifnot(identical(v$fips, x$county$fips))
  pal <- DIVERGING(255L)
  W <- 0.77 * ARTICLE
  ## `key_top`: height of the top of the key above the bottom edge, in inches
  map <- function(name, value, inside, lim, key_top, keys, key_fill, bar) {
    i <- analysed
    i[analysed] <- inside[row_of[analysed]]
    fill <- ifelse(connecticut, GREY_CT, GREY_EXCLUDED)
    fill[i] <- pal[colour_index(value[row_of[i]], -lim, lim)]
    fill[analysed & !i] <- GREY_OUTSIDE
    draw_pdf(name, W, (W - 0.74 - 0.03) * ASPECT + key_top - 0.06, function() {
      layout(matrix(1:2, nrow = 1), widths = c(W - 0.74, 0.74))
      draw_map(fill, c((key_top - 0.10) / LINE, 0.1, 0.1, 0.1))
      if (KEYS_ON) map_key(key_top, keys, key_fill)
      bar(lim)
    })
  }
  ## limits at the central 95% of the counties; counties beyond them take the end colours
  if ("6" %in% wanted) map("figure_6", v$spatial_effect, rep(TRUE, nrow(v)),
      max(abs(stats::quantile(v$spatial_effect, c(0.025, 0.975)))), 0.42, excluded_keys,
      c(GREY_EXCLUDED, GREY_CT), function(lim) {
    t <- c(-lim, -0.5, 0, 0.5, lim)
    colour_bar(pal, -lim, lim, t, signed(t), mar = c(0.62 / LINE, 0.5, 0.32 / LINE, 3.9),
        side = "Centred spatial effect", side_line = 2.75, caps = TRUE)
  })
  ## limits at the largest absolute value in the reporting region: nothing is clipped
  if ("7" %in% wanted) map("figure_7", v$interaction, v$inside_support,
      max(abs(v$interaction[v$inside_support])), 0.56,
      c(sprintf("Analysed, outside the reporting region (%s)", count(sum(!v$inside_support))), excluded_keys),
      c(GREY_OUTSIDE, GREY_EXCLUDED, GREY_CT), function(lim) {
    t <- c(-lim, -0.2, -0.1, 0, 0.1, 0.2, lim)
    colour_bar(pal, -lim, lim, t, signed(t), mar = c(0.70 / LINE, 0.5, 0.36 / LINE, 3.9), top = GS)
  })
}

## ---- residuals
RULE <- "#e6e5e1"
ORANGE <- "#eb6834"
AZURE <- "#2a78d6"
if ("S3" %in% wanted) {
  k <- utils::read.csv(need_file(file.path("output", "residuals", "gam_residual_calibration.csv")))
  GREY <- "#52514e"
  BANDS <- c(grDevices::adjustcolor("#d9d8d4", 0.8), grDevices::adjustcolor(AZURE, 0.18))
  LEFT <- c(0.50, 0.44)
  wd <- LEFT + (SUPPLEMENT - sum(LEFT) - 0.10) / 2 + 0.05
  ht <- c(0.25, rep(0.25 + 1.56 + 0.40, 2))
  draw_pdf("figure_S3", sum(wd), sum(ht), function() {
    layout(matrix(c(1, 1, 2, 3, 4, 5), nrow = 3, byrow = TRUE), widths = wd, heights = ht)
    ## shared key: the observed variances, and each benchmark as its mean on its 5th to 95th percentile band
    par(mai = c(0, 0, 0, 0), cex = 1)
    plot(NA, xlim = c(0, sum(wd)), ylim = c(0, ht[1]), axes = FALSE, xlab = "", ylab = "", xaxs = "i",
        yaxs = "i")
    key_row(c("Observed", "Constant variance (H0)", "Poisson variation with threshold (H1)"), list(
        function(a, b, y) {
          segments(a, y, b, y, col = ORANGE, lwd = 1.1)
          points((a + b) / 2, y, pch = 21, bg = ORANGE, col = "white", cex = 1.2)
        }, function(a, b, y) {
          rect(a, y - 0.058, b, y + 0.058, col = BANDS[1], border = NA)
          segments(a, y, b, y, col = GREY, lwd = 1.4, lty = 2)
        }, function(a, b, y) {
          rect(a, y - 0.058, b, y + 0.058, col = BANDS[2], border = NA)
          segments(a, y, b, y, col = AZURE, lwd = 1.7)
        }), ht[1] / 2, seg = 0.34, gap = 0.07, sep = 0.34)
    for (s in c("pilot", "national")) for (by in c("deaths", "expected")) {
      z <- k[k$sample == s & grepl(paste0("^by_", by, "_[0-9]+$"), k$statistic), ]
      first <- by == "deaths"
      inner(c(0.40, LEFT[2 - first], 0.25, 0.05))
      plot(NA, xlim = c(1, 10), ylim = range(0, z$observed, z$H0_q95, z$H1_q95) * c(1, 1.08), xlab = "",
          ylab = "", axes = FALSE)
      at <- axTicks(2)
      abline(h = at, col = RULE, lwd = 0.5)
      polygon(c(1:10, 10:1), c(z$H0_q05, rev(z$H0_q95)), col = BANDS[1], border = NA)
      polygon(c(1:10, 10:1), c(z$H1_q05, rev(z$H1_q95)), col = BANDS[2], border = NA)
      lines(1:10, z$H0_mean, col = GREY, lwd = 1.4, lty = 2)
      lines(1:10, z$H1_mean, col = AZURE, lwd = 1.7)
      lines(1:10, z$observed, col = ORANGE, lwd = 1.1)
      points(1:10, z$observed, pch = 21, bg = ORANGE, col = "white", cex = 1.2)
      axis_thin(1, 1:10)
      axis_thin(2, at, formatC(at, format = "f", digits = 2))
      box_thin()
      title(xlab = sprintf("Decile of %s deaths (1 = fewest)", if (first) "observed" else "fitted"),
          line = 1.55)
      if (first) title(ylab = "Residual variance", line = 2.25)
      if (first) mtext(if (s == "pilot") "Pilot, non-spatial GAM" else "National, spatial GAM", side = 3,
          adj = 0, line = 0.35, font = 2)
    }
  })
}
if ("S4" %in% wanted) {
  b <- utils::read.csv(need_file(file.path("output", "residuals", "bayesian_residuals_by_decile.csv")))
  COL <- c(pilot = AZURE, national = ORANGE)
  PCH <- c(pilot = 21, national = 24)                  # circles and triangles
  SIZE <- c(pilot = 1.15, national = 1.0)
  LEFT <- c(0.46, 0.62)
  symbol <- function(f, x, y) points(x, y, pch = PCH[[f]], bg = COL[[f]], col = "white", cex = SIZE[[f]],
      lwd = 0.7)
  panel <- function(tag, v, left, ylim, at, labels, reference, ylab, line) {
    inner(c(0.40, left, 0.24, 0.05))
    plot(NA, xlim = c(1, 10), ylim = ylim, xlab = "", ylab = "", axes = FALSE)
    abline(h = at, col = RULE, lwd = 0.5)
    abline(h = reference, lty = 2, lwd = 0.9)
    for (f in names(COL)) {
      z <- b[b$fit == f, ]
      lines(z$decile, z[[v]], col = COL[[f]], lwd = 1.3)
      symbol(f, z$decile, z[[v]])
    }
    axis_thin(1, 1:10)
    axis_thin(2, at, labels)
    box_thin()
    title(xlab = "Decile of observed deaths (1 = fewest)", line = 1.55)
    title(ylab = ylab, line = line)
    panel_title(tag)
  }
  draw_pdf("figure_S4", SUPPLEMENT, 0.40 + 1.75 + 0.24, function() {
    layout(matrix(1:2, nrow = 1), widths = LEFT + (SUPPLEMENT - sum(LEFT) - 0.10) / 2 + 0.05)
    at <- seq(0, 1.5, 0.5)
    panel("(a)", "variance_standardised", LEFT[1], c(0, 1.6), at, sprintf("%.1f", at), 1,
        "Variance of standardised residuals", 1.9)
    for (f in names(COL)) {
      y <- if (f == "pilot") 0.27 else 0.10
      segments(1.15, y, 1.75, y, col = COL[[f]], lwd = 1.3)
      symbol(f, 1.45, y)
      text(1.90, y, bquote(.(if (f == "pilot") "Pilot (" else "National (") * italic(n) * " = " *
          .(count(SAMPLES[[f]]$n)) * ")"), adj = c(0, 0.5), cex = SMALL)
    }
    at <- seq(0.90, 1, 0.025)
    panel("(b)", "coverage", LEFT[2], c(0.90, 1.005), at,
        paste0(formatC(100 * at, format = "fg", digits = 3), "%"), 0.95,
        "Approximate in-sample coverage", 2.95)
  })
}

## ---- traces: every twentieth retained draw; blue = chain 1, red = chain 2. The dashed line separates
## the two halves of the chains.
if ("S5" %in% wanted) {
  COL <- c("#08519C", "#D7301F")
  TAU <- quote(tau[italic(s) * "," * italic(uv)]^2)
  LEFT <- c(0.56, 0.54)
  trace_panel <- function(z, ylab, line, digits, upright = FALSE) {
    n <- length(z[[1]])
    i <- seq(1L, n, by = 20L)
    plot(NA, xlim = c(1, n), ylim = range(unlist(z)), xlab = "", ylab = "", axes = FALSE)
    for (k in 1:2) lines(i, z[[k]][i], col = grDevices::adjustcolor(COL[k], c(0.9, 0.7)[k]), lwd = 0.45)
    abline(v = n / 2 + 0.5, lwd = 2.2, col = grDevices::adjustcolor("white", 0.85))
    abline(v = n / 2 + 0.5, lty = 2)
    at <- seq(0, n, by = 10000)
    axis_thin(1, at, at / 1000)
    at <- axTicks(2)
    axis_thin(2, at, minus(formatC(at, format = "f", digits = digits)))
    box_thin()
    if (upright) mtext(ylab, side = 2, line = line, las = 1, adj = 1) else title(ylab = ylab, line = line)
  }
  ## key of the two chains above the top right corner of the panel
  chain_key <- function(labels) {
    user <- function(inches) grconvertX(inches, "inches", "user")
    w <- strwidth(labels, units = "inches", cex = SMALL) + 0.22 + 0.05
    x <- grconvertX(1, "npc", "inches") - 0.01 - rev(cumsum(rev(w))) - c(0.20, 0)
    y <- grconvertY(grconvertY(1, "npc", "inches") + 0.105, "inches", "user")
    for (k in 1:2) {
      segments(user(x[k]), y, user(x[k] + 0.22), y, col = COL[k], lwd = 1.6, xpd = NA)
      text(user(x[k] + 0.22 + 0.05), y, labels[k], adj = c(0, 0.5), cex = SMALL, xpd = NA)
    }
  }
  z <- lapply(read_chains("national"), function(k) list(k$draws$range, k$draws$spatial_var,
      log10(k$draws$smooth[, "interaction"])))
  draw_pdf("figure_S5a", SUPPLEMENT, 0.40 + 1.15 + 0.24, function() {
    par(omi = c(0.20, 0, 0, 0))
    layout(matrix(1:3, nrow = 1))
    for (p in 1:3) {
      inner(c(0.20, LEFT[1], 0.24, 0.05))
      trace_panel(lapply(z, `[[`, p), list(quote(rho), quote(tau^2), bquote(log[10] * " " * .(TAU)))[[p]],
          c(2.95, 2.5, 1.95)[p], c(3, 2, 1)[p], upright = p < 3)
      if (p == 1) panel_title("(a)")
      if (p == 2) mtext("Retained draw (thousands)", side = 1, line = 1.55)
      if (p == 3) chain_key(c("Chain 1", "Chain 2"))
    }
  })
  ## the pilot: natural logarithm; densities from all retained draws of each half of each chain
  z <- lapply(read_chains("pilot"), function(k) log(k$draws$smooth[, "interaction"]))
  n <- length(z[[1]])
  half <- unlist(lapply(z, function(d) list(density(d[1:(n / 2)]), density(d[(n / 2 + 1):n]))),
      recursive = FALSE)
  LAB <- bquote(log * " " * .(TAU))
  draw_pdf("figure_S5b", SUPPLEMENT, 0.40 + 1.45 + 0.24, function() {
    layout(matrix(1:2, nrow = 1), widths = LEFT + (SUPPLEMENT - sum(LEFT) - 0.10) * c(0.61, 0.39) + 0.05)
    inner(c(0.40, LEFT[1], 0.24, 0.05))
    trace_panel(z, LAB, 1.6, 0)
    title(xlab = "Retained draw (thousands)", line = 1.55)
    panel_title("(b)")
    chain_key(sprintf("Chain %d (seed %d)", 1:2, FITS$pilot$seeds))
    inner(c(0.40, LEFT[2], 0.24, 0.05))
    plot(NA, xlim = range(unlist(z)), ylim = c(0, max(vapply(half, function(d) max(d$y), 0))), xlab = "",
        ylab = "", axes = FALSE)
    for (k in 1:4) lines(half[[k]], col = rep(COL, each = 2)[k], lty = rep(1:2, 2)[k], lwd = 1.2)
    axis_thin(1)
    at <- axTicks(2)
    axis_thin(2, at, formatC(at, format = "f", digits = 2))
    box_thin()
    title(ylab = "Density", line = 2.2)
    title(xlab = LAB, line = 1.75)
    legend("topright", bty = "n", cex = SMALL, lty = 1:2, lwd = 1.2, seg.len = 2.2, x.intersp = 0.6,
        y.intersp = 1.1, inset = c(0, 0.01), legend = c("First half", "Second half"))
  })
}
