## Figures 1 to 7 and S1 to S5.
##   Rscript --vanilla scripts/10_figures.R [1 2 3 4 5 6 7 S1 S2 S3 S4 S5]      (default: all)
## Writes PDF files to output/figures/. Each figure needs only what is listed here:
##   1, 2     data/counties (national) and the county boundary file; package sf
##   3        data/counties
##   4, S2    06_summarise_fit.R national; 03_gam_models.R fit national; package mgcv
##   5, S1    06_summarise_fit.R national
##   6, 7     06_summarise_fit.R national; boundary file; package sf
##   S3, S4   08_residual_diagnostics.R
##   S5       the chains of the fits `national` and `pilot`
source(file.path("R", "setup.R"))
wanted <- positional()
ALL <- c(1:7, paste0("S", 1:5))
if (!length(wanted)) wanted <- ALL
if (!all(wanted %in% ALL)) stop("figures: ", paste(ALL, collapse = " "), call. = FALSE)
OUT <- file.path("output", "figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
draw_pdf <- function(name, width, height, draw, ...) {
  f <- file.path(OUT, paste0(name, ".pdf"))
  grDevices::cairo_pdf(f, width = width, height = height, ...)
  tryCatch(draw(), finally = grDevices::dev.off())
  say("wrote %s", f)
}
need_file <- function(f) {
  if (!file.exists(f)) stop(f, " is missing; see the list at the top of scripts/10_figures.R", call. = FALSE)
  f
}
summary_table <- function(fit,
    name) utils::read.csv(need_file(file.path("output", "summary", fit, paste0(name, ".csv"))))

DIVERGING <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(255L)
SEQUENTIAL <- grDevices::hcl.colors(255L, "Viridis")
colour_index <- function(v, lo, hi, n = 255L) pmin(pmax(round((v - lo) / (hi - lo) * (n - 1L)) + 1L, 1L), n)
colour_bar <- function(pal, lo, hi, label, fmt = "%+.2f", ticks = NULL, tick_lab = NULL,
    mar = c(2.2, 0.3, 2.6, 3.0), cex = 0.7, lab_cex = cex * 0.95) {
  par(mar = mar)
  plot(NA, xlim = c(0, 1), ylim = c(lo, hi), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  rasterImage(grDevices::as.raster(matrix(rev(pal), ncol = 1L)), 0, lo, 1, hi, interpolate = FALSE)
  rect(0, lo, 1, hi, border = "grey40", lwd = 0.6)
  if (is.null(ticks)) {
    ticks <- pretty(c(lo, hi), n = 5)
    ticks <- ticks[ticks >= lo & ticks <= hi]
    tick_lab <- sprintf(fmt, ticks)
  }
  axis(4, at = ticks, labels = tick_lab, las = 1, cex.axis = cex, tcl = -0.25, mgp = c(3, 0.5, 0))
  mtext(label, side = 3, line = 0.4, cex = lab_cex)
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

x <- read_counties("national")
n_text <- format(nrow(x$X), big.mark = ",")
grid_1d <- seq(0, 1, length.out = GRID_SIZE)
gu <- to_original(x, "poverty", grid_1d)
gv <- to_original(x, "uninsurance", grid_1d)
du <- diff(gu)[1]
dv <- diff(gv)[1]
poverty <- to_original(x, "poverty", x$X[, "poverty"])
uninsured <- to_original(x, "uninsurance", x$X[, "uninsurance"])

## ---- county boundaries, conterminous states, equal-area projection
if (any(wanted %in% c("1", "2", "6", "7"))) {
  need_package("sf")
  f <- need_file(file.path("data", "raw", "boundaries", "cb_2023_us_county_500k.shp"))
  areas <- sf::st_read(f, quiet = TRUE)
  areas <- sf::st_transform(areas[!areas$STATEFP %in% c("02", "15", "60", "66", "69", "72", "78"), ], 5070)
  row_of <- match(areas$GEOID, x$county$fips)
  analysed <- !is.na(row_of)
  connecticut <- areas$STATEFP == "09"
  stopifnot(sum(analysed) == nrow(x$X), !any(analysed & connecticut))
}
if ("1" %in% wanted) {
  st <- utils::read.csv(need_file(file.path("data", "counties", "national_export_rows.csv")),
      colClasses = "character")
  code <- sub("^46102$", "46113", areas$GEOID)
  # Oglala Lakota County keeps its former code in the mortality export
  s <- st$status[match(code, st$fips)]
  kind <- ifelse(analysed, 1, ifelse(connecticut, 4,
      ifelse(is.na(s), 3, ifelse(s == "no published rate", 2, 5))))
  COL <- c("#6BAED6", "grey88", "grey70", "grey45", "#E08214")
  k <- tabulate(kind, 5)
  draw_pdf("figure_1", 6.8, 4.3, function() {
    par(mar = c(0.6, 0.4, 3.0, 0.2))
    plot(sf::st_geometry(areas), col = COL[kind], border = "grey35", lwd = 0.08)
    title(main = "CONUS analysis population: analysed vs suppressed / excluded counties", cex.main = 0.95,
        line = 1.6)
    mtext(sprintf("CDC WONDER drug-poisoning mortality (any mention), pooled 2019\u20132023 | %s export rows, all states -> %s analysed CONUS counties",
        format(nrow(st), big.mark = ","), n_text), side = 3, line = 0.4, cex = 0.62, col = "grey25")
    legend("bottomleft", bty = "n", cex = 0.62, border = "grey60", fill = COL,
        legend = sprintf(c("analysed (n = %d)", "suppressed: 1 to 9 pooled deaths (n = %d)",
        "no county row in WONDER extract (n = %d)",
        "Connecticut: excluded by decision (n = %d planning regions)",
        "covariate join failed / dispensing undefined (n = %d)"), k))
  })
}
if ("2" %in% wanted) {
  lo <- min(x$y)
  hi <- max(x$y)
  pal <- grDevices::hcl.colors(256L, "Viridis")
  fill <- ifelse(connecticut, "grey55", "grey82")
  fill[analysed] <- pal[colour_index(x$y[row_of[analysed]], lo, hi, 256L)]
  ticks <- c(5, 10, 20, 40, 80, 160)
  ticks <- ticks[log(ticks) >= lo & log(ticks) <= hi]
  draw_pdf("figure_2a", 6.8, 4.1, function() {
    layout(matrix(1:2, nrow = 1), widths = c(7, 0.9))
    par(mar = c(0.6, 0.4, 3.0, 0.2))
    plot(sf::st_geometry(areas), col = fill, border = "grey35", lwd = 0.08)
    title(main = "Observed drug-poisoning mortality (any mention), pooled 2019\u20132023", cex.main = 0.95,
        line = 1.6)
    mtext(sprintf("CDC WONDER observed crude rates by county | coloured: n = %s analysed CONUS counties",
        n_text), side = 3, line = 0.4, cex = 0.66, col = "grey25")
    legend("bottomleft", legend = c(sprintf("not analysed (n = %d)", sum(!analysed & !connecticut)),
        sprintf("Connecticut planning regions, excluded (n = %d)", sum(connecticut))),
        fill = c("grey82", "grey55"), border = "grey60", bty = "n", cex = 0.68, inset = c(0.0, 0.02))
    par(mar = c(2.0, 0.4, 4.2, 2.6))
    plot(NA, xlim = c(0, 1), ylim = c(lo, hi), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    yy <- seq(lo, hi, length.out = 257L)
    rect(0, yy[-257L], 1, yy[-1L], col = pal, border = NA)
    rect(0, lo, 1, hi, border = "grey40", lwd = 0.6)
    axis(4, at = log(ticks), labels = sprintf("%g", ticks), las = 1, cex.axis = 0.78, tcl = -0.25)
    for (k in 1:3) mtext(c("Deaths per", "100,000", "person-years")[k], side = 3, line = 0.5 + (3 - k) * 0.95,
        cex = 0.72)
  })
  draw_pdf("figure_2b", 4.6, 3.0, pointsize = 9, function() {
    par(mar = c(4.2, 4.2, 0.6, 0.6), las = 1, cex.lab = 0.95, cex.axis = 0.9)
    hist(x$y, breaks = 40, freq = FALSE, col = "grey85", border = "grey55", xlab = "",
        ylab = "density of the log crude rate", main = "", xaxt = "n")
    mtext("Crude drug-poisoning mortality rate (any mention),", side = 1, line = 2.2, cex = 0.95 * 0.95)
    mtext("pooled 2019\u20132023 (per 100,000 person-years; log scale)", side = 1, line = 3.15,
        cex = 0.95 * 0.95)
    axis(1, at = log(c(5, ticks)), labels = sprintf("%g", c(5, ticks)))
    lines(density(x$y), lwd = 1.6, col = "#2C7FB8")
    rug(x$y, ticksize = 0.02, col = adjustcolor("grey30", 0.25))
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
  draw_pdf("figure_3", 8.5, 7, function() {
    par(mar = c(4.4, 4.4, 3.2, 1.0), las = 1)
    plot(NA, xlim = range(pu), ylim = range(pv), xlab = "% of population below poverty line",
        ylab = "% of population uninsured",
        main = "Observed covariate support on the 30 \u00d7 30 evaluation grid", cex.main = 1.0,
        cex.lab = 0.9, cex.axis = 0.85)
    mtext(sprintf("n = %d CONUS counties | retained if inside convex hull \u2229 1st-99th percentile box | %d of 900 grid locations (%.1f%%)",
        nrow(x$X), sum(S), 100 * mean(S)), side = 3, line = 0.3, cex = 0.66, col = "grey25")
    points(pu[!S], pv[!S], pch = 0, cex = 0.60, col = "grey80")
    points(pu[S], pv[S], pch = 15, cex = 0.62, col = adjustcolor("#2C7FB8", 0.75))
    points(poverty, uninsured, pch = 16, cex = 0.32, col = adjustcolor("grey15", 0.40))
    polygon(poverty[h], uninsured[h], border = "grey20", lty = 2, lwd = 1.3)
    rect(b2[1], b3[1], b2[2], b3[2], border = "grey20", lty = 3, lwd = 1.3)
    legend("topright", bg = "white", cex = 0.78,
        legend = c("candidate grid location (not retained)",
        sprintf("retained grid location (n = %d)", sum(S)), "observed county",
        "convex hull of observed pairs", "1st-99th percentile box"),
        pch = c(0, 15, 16, NA, NA), lty = c(NA, NA, NA, 2, 3),
        col = c("grey80", "#2C7FB8", "grey15", "grey20", "grey20"), pt.cex = c(0.8, 0.9, 0.5, NA, NA))
  })
}

## ---- main effects; the GAM curve (additive, no spatial term) is centred by the same rule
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
  LAB <- c("opioid dispensing rate (per 100 persons)", "% below poverty", "% uninsured", "% aged 65 and over")
  SHORT <- c("dispensing", "poverty", "uninsurance", "age 65+")
  INK <- "#1F4E79"
  BAND <- grDevices::adjustcolor("#3366CC", 0.22)
  curve_of <- function(j, r) {
    z <- e[e$covariate == COVARIATES[j], ]
    list(x = z$x, mean = z[[paste0(r, "_mean")]], lo = z[[paste0(r, "_lo")]], hi = z[[paste0(r, "_hi")]],
        gam = (if (r == "grid") gam_grid else gam_county)[, j], rug = to_original(x, COVARIATES[j], x$X[, j]))
  }
  dispensing_axis <- function(j) if (j == 1L) axis(1, at = c(0.1, 1, 10, 100),
      labels = c("0.1", "1", "10", "100"))
  panel <- function(z, j, ylim, xlab, ylab, small) {
    plot(z$x, z$mean, type = "n", log = if (j == 1L) "x" else "", ylim = ylim, xlab = xlab, ylab = ylab,
        xaxt = if (j == 1L) "n" else "s")
    dispensing_axis(j)
  }
  lines_of <- function(z, lwd, ticksize) {
    polygon(c(z$x, rev(z$x)), c(z$lo, rev(z$hi)), col = BAND, border = NA)
    abline(h = 0, lty = 3, col = "grey50")
    abline(v = stats::quantile(z$rug, c(0.01, 0.99)), lty = 3, col = "grey65", lwd = 0.7)
    lines(z$x, z$mean, lwd = lwd[1], col = INK)
    lines(z$x, z$gam, lwd = lwd[2], lty = 2, col = "grey10")
    rug(z$rug, ticksize = ticksize, col = grDevices::adjustcolor("grey30", 0.35), quiet = TRUE)
  }
  key <- function(where, lwd, ...) legend(where, bty = "n",
      legend = c("posterior mean", "95% pointwise band", "mgcv additive, no spatial term"),
      col = c(INK, BAND, "grey10"), lty = c(1, NA, 2), lwd = c(lwd[1], NA, lwd[2]), pch = c(NA, 15, NA),
      pt.cex = 1.5, ...)
  if ("4" %in% wanted) draw_pdf("figure_4", 6.8, 5.9, function() {
    par(mfrow = c(2, 2), mar = c(3.6, 3.7, 1.9, 0.7), oma = c(1.4, 0, 0, 0), las = 1, cex.axis = 0.78,
        cex.lab = 0.86, mgp = c(2.4, 0.7, 0), tcl = -0.3)
    for (j in 1:4) {
      z <- curve_of(j, "grid")
      panel(z, j, range(z$lo, z$hi, z$gam), LAB[j], "centred effect (log rate)")
      title(main = SHORT[j], cex.main = 0.92, font.main = 1, line = 0.6)
      lines_of(z, c(2, 1.4), 0.02)
      if (j == 1L) key("top", c(2, 1.4), cex = 0.66)
    }
  })
  if ("S2" %in% wanted) draw_pdf("figure_S2", 7.4, 4.5, function() {
    par(mfcol = c(2, 4), mar = c(3.1, 3.4, 1.5, 0.5), oma = c(1.4, 1.2, 1.9, 0), las = 1, cex.axis = 0.8,
        cex.lab = 0.9, mgp = c(2.2, 0.65, 0), tcl = -0.3)
    LAB[1] <- "dispensing (per 100 persons)"
    for (j in 1:4) {
      a <- curve_of(j, "grid")
      b <- curve_of(j, "county")
      yl <- range(a$lo, a$hi, b$lo, b$hi, a$gam, b$gam)
      for (r in 1:2) {
        z <- if (r == 1L) a else b
        panel(z, j, yl, if (r == 2L) LAB[j] else "", "")
        if (r == 1L) title(main = SHORT[j], cex.main = 1.0, font.main = 1, line = 0.4)
        lines_of(z, c(1.8, 1.2), 0.025)
        if (j == 1L) mtext(if (r == 1L) "centred over the grid" else "centred over the observed values",
            side = 2, line = 3.3, las = 0, cex = 0.62)
      }
    }
    op <- par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0.15, 0), cex = 1, new = TRUE)
    plot.new()
    key("top", c(1.8, 1.2), cex = 0.6, horiz = TRUE, xpd = NA)
    par(op)
  })
}

## ---- the national interaction at the supported points
if (any(wanted %in% c("5", "S1"))) {
  s <- summary_table("national", "surface")
  cr <- summary_table("national", "corners")
  dg <- summary_table("national", "diagnostics")
  get <- function(q) dg$value[dg$quantity == q]
  flag <- excludes_zero(s$supported_lo, s$supported_hi)
  count <- s$within_0.075
  sd <- s$supported_sd
  top <- s[match(c(get("extreme_point_with_10_counties"), get("extreme_point")), s$grid_point), ]
  xr <- range(s$u) + c(-1, 1) * du / 2
  yr <- range(s$v) + c(-1, 1) * dv / 2
  ld <- log10(pmax(count, 1))
  tk <- c(1, 3, 10, 30, 100, 300)
  tk <- tk[tk <= max(count)]
  extremes <- function(a, b) {
    points(top$u[1], top$v[1], pch = 23, bg = "white", cex = a, lwd = 0.9)
    points(top$u[2], top$v[2], pch = 8, col = "red", cex = b, lwd = 1.1)
  }
  frame <- function(main, ...) {
    plot(NA, xlim = xr, ylim = yr, xlab = "% below poverty", ylab = "% uninsured", xaxs = "i", yaxs = "i")
    invisible()
  }
}
if ("5" %in% wanted) {
  pal <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101L)
  lim <- max(abs(s$supported_mean))
  Z <- matrix(NA_real_, GRID_SIZE, GRID_SIZE)
  Z[s$grid_point] <- s$supported_mean
  inside <- poverty >= xr[1] & poverty <= xr[2] & uninsured >= yr[1] & uninsured <= yr[2]
  label <- function(x, y, text, left) {
    w <- strwidth(text, cex = 0.85)
    h <- strheight(text, cex = 0.85)
    cx <- x + if (left) -w / 2 - 0.35 else w / 2 + 0.35
    rect(cx - w / 2 - 0.12, y - h * 0.8, cx + w / 2 + 0.12, y + h * 0.8, col = adjustcolor("white", 0.85),
        border = "grey40", lwd = 0.5)
    text(cx, y, text, cex = 0.85, font = 2)
  }
  draw_pdf("figure_5a", 5.6, 4.2, pointsize = 9, function() {
    layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), widths = c(6, 0.85), heights = c(6, 1.3))
    par(cex = 1, mar = c(3.3, 3.5, 0.5, 0.3), las = 1, mgp = c(2.2, 0.6, 0))
    plot(NA, xlim = xr, ylim = yr, xaxs = "i", yaxs = "i", xlab = "% below poverty", ylab = "% uninsured",
        cex.axis = 0.95, cex.lab = 1.0)
    image(gu, gv, Z, col = pal, zlim = c(-lim, lim), useRaster = TRUE, add = TRUE)
    contour(gu, gv, Z, add = TRUE, col = "grey20", lwd = 0.6, labcex = 0.8)
    points(poverty[inside], uninsured[inside], pch = 16, cex = 0.25, col = adjustcolor("grey15", 0.35))
    points(s$u[flag], s$v[flag], pch = 4, cex = 0.75, lwd = 1.0)
    segments(cr$u[c(1, 3, 1, 2)], cr$v[c(1, 3, 1, 1)], cr$u[c(2, 4, 3, 4)], cr$v[c(2, 4, 3, 4)], lty = 2,
        lwd = 0.8, col = "grey20")
    points(cr$u, cr$v, pch = 22, bg = "gold", cex = 1.6, lwd = 1)
    for (k in 1:4) label(cr$u[k], cr$v[k], sprintf("%s (%.1f, %.1f)", cr$corner[k], cr$u[k], cr$v[k]),
        k %in% c(1, 3))
    points(top$u[1], top$v[1], pch = 23, bg = "white", cex = 1.7, lwd = 1.2)
    points(top$u[2], top$v[2], pch = 8, col = "red", cex = 1.6, lwd = 1.6)
    box()
    par(cex = 1)
    colour_bar(pal, -lim, lim, expression(g[S]), mar = c(3.3, 0.3, 1.6, 3.6), cex = 0.95, lab_cex = 1.0)
    par(cex = 1, mar = c(0, 0, 0, 0))
    plot.new()
    legend("center", ncol = 2, bty = "n", cex = 0.88, pt.cex = c(0.75, 1.3, 0.5, 1.5, 1.4),
        legend = c("pointwise 95% interval excludes zero", "quartile corner (poverty %, uninsured %)",
        "county", "well-supported extremum", "extrapolation-adjacent extremum"), pch = c(4, 22, 16, 23, 8),
        col = c("black", "black", "grey15", "black", "red"), pt.bg = c(NA, "gold", NA, "white", NA),
        x.intersp = 0.8, text.width = NA)
  })
  draw_pdf("figure_5b", 5.9, 2.2, pointsize = 9, function() {
    layout(matrix(1:4, nrow = 1), widths = c(4, 1.0, 4, 1.0))
    tiles <- function(col, main) {
      par(cex = 1, mar = c(3.2, 3.4, 1.8, 0.3), las = 1, mgp = c(2.1, 0.55, 0), tcl = -0.3, cex.axis = 0.9,
          cex.lab = 0.95)
      frame()
      tiles_at(s$u, s$v, col, du, dv)
      box()
      title(main = main, cex.main = 0.95, font.main = 1, line = 0.5)
    }
    tiles(SEQUENTIAL[colour_index(ld, 0, log10(max(count)))], "(a) counties within 0.075")
    points(s$u[flag], s$v[flag], pch = 4, cex = 0.75, lwd = 1.6, col = "white")
    points(s$u[flag], s$v[flag], pch = 4, cex = 0.65, lwd = 0.8)
    extremes(1.1, 1.0)
    par(cex = 1)
    colour_bar(SEQUENTIAL, 0, log10(max(count)), "count", ticks = log10(tk), tick_lab = as.character(tk),
        mar = c(3.2, 0.2, 1.8, 2.7), cex = 0.9, lab_cex = 0.9)
    tiles(rev(SEQUENTIAL)[colour_index(sd, 0, max(sd))], expression("(b) posterior sd of " * g[S]))
    extremes(1.1, 1.0)
    par(cex = 1)
    colour_bar(rev(SEQUENTIAL), 0, max(sd), "sd", fmt = "%.2f", mar = c(3.2, 0.2, 1.8, 2.7), cex = 0.9,
        lab_cex = 0.9)
  })
}
if ("S1" %in% wanted) {
  z <- abs(s$supported_mean) / sd
  mult <- get("simultaneous_multiplier")
  heat <- grDevices::hcl.colors(255L, "YlOrRd", rev = TRUE)
  draw_pdf("figure_S1", 7.4, 2.95, function() {
    layout(matrix(1:6, nrow = 1), widths = c(4, 1.05, 4, 1.05, 4, 1.05))
    par(oma = c(1.3, 0, 0, 0))
    bar <- function(...) colour_bar(..., mar = c(3.3, 0.2, 2.1, 2.3), cex = 0.75, lab_cex = 0.55)
    tiles <- function(col, main) {
      par(mar = c(3.3, 3.3, 2.1, 0.3), las = 1, mgp = c(2.1, 0.6, 0), tcl = -0.3, cex.axis = 0.75,
          cex.lab = 0.85)
      frame()
      tiles_at(s$u, s$v, col, du, dv)
      box()
      title(main = main, cex.main = 0.85, font.main = 1, line = 0.5)
    }
    crosses <- function() {
      points(s$u[flag], s$v[flag], pch = 4, cex = 0.5, lwd = 0.7, col = "white")
      points(s$u[flag], s$v[flag], pch = 4, cex = 0.42, lwd = 0.5)
    }
    tiles(SEQUENTIAL[colour_index(ld, 0, log10(max(count)))], "(a) counties within 0.075")
    crosses()
    extremes(1.0, 0.9)
    bar(SEQUENTIAL, 0, log10(max(count)), "count", ticks = log10(tk), tick_lab = as.character(tk))
    tiles(rev(SEQUENTIAL)[colour_index(sd, 0, max(sd))], expression("(b) posterior sd of " * g[S]))
    extremes(1.0, 0.9)
    bar(rev(SEQUENTIAL), 0, max(sd), "sd", fmt = "%.2f")
    tiles(heat[colour_index(z, 0, mult)], "(c) |posterior mean| / sd")
    crosses()
    points(s$u[s$pointwise_99_excludes_zero], s$v[s$pointwise_99_excludes_zero], pch = 1, cex = 0.95,
        lwd = 0.6)
    bar(heat, 0, mult, "ratio", ticks = c(0, 1, 2, 3, mult),
        tick_lab = c("0", "1", "2", "3", sprintf("%.2f", mult)))
  })
}

## ---- maps of the fitted effects
if (any(wanted %in% c("6", "7"))) {
  v <- utils::read.csv(need_file(file.path("output", "summary", "national", "counties.csv")),
      colClasses = c(fips = "character"))
  stopifnot(identical(v$fips, x$county$fips))
  geom <- sf::st_simplify(sf::st_geometry(areas), preserveTopology = TRUE, dTolerance = 1000)
  e <- sf::st_is_empty(geom)
  if (any(e)) geom[e] <- sf::st_geometry(areas)[e]
  map <- function(name, value, inside, lim, label) {
    fill <- ifelse(connecticut, "grey70", "grey88")
    i <- analysed
    i[analysed] <- inside[row_of[analysed]]
    fill[i] <- DIVERGING[colour_index(value[row_of[i]], -lim, lim)]
    fill[analysed & !i] <- "grey45"
    n_out <- sum(!inside)
    draw_pdf(name, 6.8, 3.9, function() {
      layout(matrix(1:2, nrow = 1), widths = c(7, 0.95))
      par(mar = c(1.3, 0.2, 0.3, 0.1), oma = c(0, 0, 0, 0))
      plot(geom, col = fill, border = "grey35", lwd = 0.08)
      legend("bottomleft",
          legend = c(sprintf("not analysed (%d county areas)", sum(!analysed & !connecticut)),
          sprintf("Connecticut, excluded (%d planning regions)", sum(connecticut)),
          if (n_out) sprintf("analysed, outside the support region (%d counties)", n_out)),
          fill = c("grey88", "grey70", if (n_out) "grey45"), border = "grey50", bty = "n", cex = 0.6,
          inset = c(0, 0.0))
      colour_bar(DIVERGING, -lim, lim, label, mar = c(3.2, 0.3, 3.4, 3.0))
    })
  }
  if ("6" %in% wanted) map("figure_6", v$spatial_effect, rep(TRUE, nrow(v)),
      max(abs(stats::quantile(v$spatial_effect, c(0.025, 0.975)))), expression(hat(b)(s) - "mean"))
  if ("7" %in% wanted) map("figure_7", v$interaction, v$inside_support,
      max(abs(v$interaction[v$inside_support])), expression(g[S]))
}

## ---- residuals
INK <- "#0b0b0b"
INK2 <- "#52514e"
LINES <- "#e6e5e1"
BLUE <- "#2a78d6"
ORANGE <- "#eb6834"
plain <- function() par(family = "sans", col.axis = INK2, col.lab = INK, col.main = INK, fg = INK2, las = 1,
    mgp = c(2.4, 0.6, 0), tcl = -0.25, cex.axis = 0.85)
if ("S3" %in% wanted) {
  k <- utils::read.csv(need_file(file.path("output", "residuals", "gam_residual_calibration.csv")))
  draw_pdf("figure_S3", 10, 7.4, function() {
    plain()
    par(mfrow = c(2, 2), mar = c(4, 4.4, 2.6, 1))
    for (s in c("pilot", "national")) for (by in c("by_deaths", "by_expected")) {
      z <- k[k$sample == s & grepl(paste0("^", by, "_[0-9]+$"), k$statistic), ]
      yl <- range(0, z$observed, z$H0_q95, z$H1_q95) * c(1, 1.08)
      plot(NA, xlim = c(1, 10), ylim = yl, xaxt = "n",
          xlab = if (by == "by_deaths") "Decile of observed deaths (1 = fewest)" else
          "Decile of expected deaths (1 = fewest)", ylab = "Residual variance in decile",
          main = if (s == "pilot") "Pilot, GAM without spatial term" else "National, GAM with spatial term",
          font.main = 1, cex.main = 0.95)
      axis(1, at = 1:10)
      abline(h = pretty(yl), col = LINES, lwd = 0.8)
      polygon(c(1:10, 10:1), c(z$H0_q05, rev(z$H0_q95)), col = adjustcolor("#d9d8d4", 0.8), border = NA)
      polygon(c(1:10, 10:1), c(z$H1_q05, rev(z$H1_q95)), col = adjustcolor(BLUE, 0.18), border = NA)
      lines(1:10, z$H0_mean, col = INK2, lwd = 1.5, lty = 2)
      lines(1:10, z$H1_mean, col = BLUE, lwd = 2)
      lines(1:10, z$observed, col = ORANGE, lwd = 2)
      points(1:10, z$observed, pch = 21, bg = ORANGE, col = "white", cex = 1.3)
      if (s == "pilot" && by == "by_deaths") legend("bottomright", bty = "n", cex = 0.75, lty = c(1, 1, 2),
          lwd = c(2, 2, 1.5), pch = c(21, NA, NA), pt.bg = c(ORANGE, NA, NA), col = c(ORANGE, BLUE, INK2),
          legend = c("observed", "H1: constant + Poisson, at least 10 deaths (mean, 90% band)",
          "H0: constant variance (mean, 90% band)"))
    }
  })
}
if ("S4" %in% wanted) {
  b <- utils::read.csv(need_file(file.path("output", "residuals", "bayesian_residuals_by_decile.csv")))
  COL <- c(pilot = BLUE, national = ORANGE)
  curves <- function(v) for (s in names(COL)) {
    z <- b[b$fit == s, ]
    lines(1:10, z[[v]], col = COL[[s]], lwd = 2)
    points(1:10, z[[v]], pch = 21, bg = COL[[s]], col = "white", cex = 1.2)
  }
  draw_pdf("figure_S4", 10, 4.4, function() {
    plain()
    par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 1), oma = c(0, 0, 0.2, 0))
    plot(NA, xlim = c(1, 10), ylim = c(0, 1.6), xaxt = "n", xlab = "Decile of observed deaths (1 = fewest)",
        ylab = "Variance of standardised residual", main = "(a) Standardised posterior-mean residual",
        font.main = 1, cex.main = 0.95)
    axis(1, at = 1:10)
    abline(h = seq(0, 1.5, 0.5), col = LINES, lwd = 0.8)
    abline(h = 1, col = INK, lty = 2)
    curves("variance_standardised")
    legend("bottomleft", bty = "n", cex = 0.78, lwd = 2, col = COL, pch = 21, pt.bg = COL,
        legend = c("Pilot (n = 468)", sprintf("National (n = %s)", n_text)))
    par(mar = c(4.2, 5.6, 2.2, 1))
    at <- seq(0.90, 1, 0.025)
    plot(NA, xlim = c(1, 10), ylim = c(0.90, 1.005), xaxt = "n", yaxt = "n",
        xlab = "Decile of observed deaths (1 = fewest)", ylab = "",
        main = "(b) In-sample posterior-predictive coverage", font.main = 1, cex.main = 0.95)
    title(ylab = "Coverage of 95% predictive interval", line = 3.9)
    axis(1, at = 1:10)
    axis(2, at = at, labels = sprintf("%.1f%%", 100 * at))
    abline(h = at, col = LINES, lwd = 0.8)
    abline(h = 0.95, col = INK, lty = 2)
    curves("coverage")
  })
}

## ---- traces
if ("S5" %in% wanted) {
  z <- lapply(read_chains("national"), `[[`, "draws")
  n <- length(z[[1]]$range)
  i <- seq(1, n, by = 20)
  COL <- c("#1b6ca8", "#c8553d")
  draw_pdf("figure_S5a", 4.25, 7.5, function() {
    par(mfrow = c(3, 1), mar = c(3.2, 4.4, 1.6, 0.8), mgp = c(2.2, 0.7, 0), cex = 0.78)
    for (p in list(list(function(d) d$range, expression(rho)),
        list(function(d) d$spatial_var, expression(tau^2)),
        list(function(d) log10(d$smooth[, "interaction"]), expression(log[10] ~ tau[list(s, uv)]^2)))) {
      d <- lapply(z, p[[1]])
      plot(i, d[[1]][i], type = "l", col = COL[1], ylim = range(unlist(d)), xlab = "retained draw",
          ylab = p[[2]], lwd = 0.5)
      lines(i, d[[2]][i], col = grDevices::adjustcolor(COL[2], 0.75), lwd = 0.5)
      abline(v = n / 2, lty = 2, col = "grey40")
    }
  })
  z <- lapply(read_chains("pilot"), function(k) log(k$draws$smooth[, "interaction"]))
  n <- length(z[[1]])
  i <- seq(1, n, by = 20)
  COL <- c("grey20", "#d95f02")
  half <- unlist(lapply(z, function(d) list(density(d[1:(n / 2)]), density(d[(n / 2 + 1):n]))),
      recursive = FALSE)
  LAB <- expression(log~tau[s*","*uv]^2)
  draw_pdf("figure_S5b", 7.5, 3.2, function() {
    par(mfrow = c(1, 2), mar = c(4, 4.8, 1.5, 0.5), mgp = c(2.6, 0.8, 0), cex = 0.8)
    plot(NA, xlim = range(i), ylim = range(unlist(z)), xlab = "retained draw (every 20th shown)", ylab = LAB,
        main = "traces")
    for (k in 1:2) lines(i, z[[k]][i], col = adjustcolor(COL[k], 0.6), lwd = 0.5)
    abline(v = n / 2 + 0.5, lty = 2)
    legend("topright", sprintf("chain %d (seed %d)", 1:2, FITS$pilot$seeds), col = COL, lwd = 1.5, bty = "n",
        cex = 0.85)
    plot(NA, xlim = range(unlist(z)), ylim = c(0, max(vapply(half, function(d) max(d$y), 0))), xlab = LAB,
        ylab = "density", main = "half-chain densities")
    for (k in 1:4) lines(half[[k]], col = rep(COL, each = 2)[k], lty = rep(1:2, 2)[k], lwd = 1.3)
    legend("topright", c("chain 1, first half", "chain 1, second half", "chain 2, first half",
        "chain 2, second half"), col = rep(COL, each = 2), lty = rep(1:2, 2), bty = "n", cex = 0.75)
  })
}
