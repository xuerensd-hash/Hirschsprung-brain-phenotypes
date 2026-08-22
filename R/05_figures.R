## Figures 1 to 4.
##
## This drawing script uses the frozen estimates reported in Supplementary
## Tables S3, S5 and S8, so the figures can be rebuilt without the GWAS files.
## Assertions below check the headline values before drawing.
##
## Requires a cairo-capable graphics build: cairo_pdf embeds the fonts and the
## cairo TIFF device renders the mathematical symbols.
##
## Output: figures/Figure1-4.tiff and .pdf

OUTDIR  <- "figures"
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

SHOW_FIG_TITLE <- FALSE   # legends are supplied as separate text
SHOW_MEAN_LINE <- TRUE    # mean rs2505994 weight line in Figure 3A
RES_DPI        <- 600     # 600 dpi for line art; set to 300 if preferred

COL_PRIMARY <- "#2E5663"
COL_MID     <- "#56717C"
COL_LIGHT   <- "#A8BCC4"
COL_ACCENT  <- "#F79420"
COL_GREY    <- "#B4B4B4"
COL_GREYDK  <- "#4A4A4A"   # darkened for print legibility
COL_RULE    <- "#0091C0"
COL_TEXT    <- "#221F1F"
COL_GRID    <- "#E3E3E3"
COL_ZERO    <- "#9A9A9A"
COL_FILL    <- "#EAF1F3"

XMIN <- 0.005
XMAX <- 0.995

HEAD_GAP_IN <- 0.22
NOTE_GAP_IN <- 0.20
AXTI_GAP_IN <- 0.08

CANVAS_H <- 6.0

hgap <- function() HEAD_GAP_IN / CANVAS_H
ngap <- function() NOTE_GAP_IN / CANVAS_H
agap <- function() AXTI_GAP_IN / CANVAS_H


## ---- 0. Mathematical symbols ------------------------------------------------

S_TIMES <- "×"
S_PM    <- "±"
S_BETA  <- "β"
S_PHI   <- "φ"
S_ALPHA <- "α"
S_MINUS <- "−"
S_R2    <- "r²"
S_P12   <- "p₁₂"

SUP <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
         "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷",
         "8" = "⁸", "9" = "⁹", "-" = "⁻")

sup <- function(x) paste(SUP[strsplit(as.character(x), "")[[1]]],
                         collapse = "")

## "2.9 x 10^-3" rendered with real symbols
sci <- function(p, digits = 1) {
  e <- floor(log10(p)); m <- p / 10^e
  paste0(formatC(m, format = "f", digits = digits), " ", S_TIMES,
         " 10", sup(e))
}

pow10 <- function(e) paste0("10", sup(e))

## Odds ratio with a confidence interval. Three decimals are used unless a
## bound that is not exactly 1 would print as "1.000", which would make an
## interval that excludes the null appear to include it; that row is then
## shown to four decimals.
or_ci <- function(est, lo, hi) {
  amb <- function(v) sprintf("%.3f", v) == "1.000" && abs(v - 1) > 1e-9
  vapply(seq_along(est), function(i) {
    d <- if (amb(lo[i]) || amb(hi[i])) 4 else 3
    sprintf(paste0("%.3f (%.", d, "f\u2013%.", d, "f)"),
            est[i], lo[i], hi[i])
  }, character(1))
}


## ---- 1. Device and text helpers --------------------------------------------

open_dev <- function(file, w, h, dev) {
  CANVAS_H <<- h
  if (dev == "tiff") {
    ok <- try(tiff(file, width = w, height = h, units = "in", res = RES_DPI,
                   compression = "lzw", type = "cairo"), silent = TRUE)
    if (inherits(ok, "try-error") || !length(dev.list())) {
      stop("A cairo-capable graphics device is required for correct ",
           "symbol rendering and font embedding.")
    }
  } else {
    ## cairo_pdf embeds the font; the base pdf() device does not
    cairo_pdf(file, width = w, height = h, onefile = FALSE)
  }
  par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), family = "sans",
      col = COL_TEXT, fg = COL_TEXT, xpd = NA)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  invisible(NULL)
}

safe_text_center <- function(x, y, txt, cex = 0.72, col = COL_TEXT,
                             font = 1) {
  w <- strwidth(txt, cex = cex)
  while (w >= (XMAX - XMIN) && cex > 0.40) {
    cex <- cex - 0.01
    w <- strwidth(txt, cex = cex)
  }
  if (x - w / 2 < XMIN) {
    text(XMIN, y, txt, adj = c(0, 0.5), cex = cex, col = col, font = font)
  } else if (x + w / 2 > XMAX) {
    text(XMAX, y, txt, adj = c(1, 0.5), cex = cex, col = col, font = font)
  } else {
    text(x, y, txt, adj = c(0.5, 0.5), cex = cex, col = col, font = font)
  }
  invisible(cex)
}

## Lines an axis title needs in order to sit centred at x without leaving the
## canvas. Used both to reserve vertical space and to draw the title.
title_lines <- function(x, txt, cex) {
  avail <- 2 * min(x - XMIN, XMAX - x)
  if (strwidth(txt, cex = cex) <= avail) return(txt)
  word_wrap(txt, avail, cex)
}

draw_axis_title <- function(x, y, txt, cex, col = COL_TEXT) {
  lines <- title_lines(x, txt, cex)
  lh <- strheight("X", cex = cex) * 1.5
  for (i in seq_along(lines)) {
    text(x, y - lh * (i - 1), lines[i], adj = c(0.5, 0.5), cex = cex,
         col = col)
  }
  invisible(length(lines))
}

word_wrap <- function(txt, maxw, cex) {
  words <- strsplit(txt, " ", fixed = TRUE)[[1]]
  lines <- character(0); cur <- ""
  for (w in words) {
    trial <- if (nzchar(cur)) paste(cur, w) else w
    if (strwidth(trial, cex = cex) <= maxw || !nzchar(cur)) {
      cur <- trial
    } else {
      lines <- c(lines, cur); cur <- w
    }
  }
  if (nzchar(cur)) lines <- c(lines, cur)
  lines
}

panel_label <- function(letter, descriptor, x, y, cex_l = 0.98,
                        cex_d = 0.86) {
  text(x, y, letter, adj = c(0, 0.5), cex = cex_l, font = 2, col = COL_TEXT)
  dx <- x + strwidth(letter, cex = cex_l) + 0.010
  ## Shrink the descriptor rather than letting it run off the canvas.
  while (dx + strwidth(descriptor, cex = cex_d) > XMAX && cex_d > 0.60) {
    cex_d <- cex_d - 0.01
  }
  text(dx, y, descriptor, adj = c(0, 0.5), cex = cex_d, col = COL_TEXT)
  invisible(NULL)
}

fig_title <- function(txt) {
  if (!SHOW_FIG_TITLE) return(invisible(NULL))
  segments(0.010, 0.995, 0.990, 0.995, col = COL_RULE, lwd = 2.4)
  text(0.010, 0.977, txt, adj = c(0, 0.5), cex = 0.94, font = 2,
       col = COL_TEXT)
  invisible(NULL)
}

fmt_p_chr <- function(p) {
  if (is.na(p)) return("NA")
  if (p >= 0.001) sprintf("%.3g", p) else sci(p, 2)
}

TICK_LEN <- 0.007
TICK_GAP <- 0.006

draw_xaxis <- function(px0, px1, y, at, labels, mapf, cex = 0.70) {
  segments(px0, y, px1, y, col = COL_TEXT, lwd = 0.9)
  segments(mapf(at), y, mapf(at), y - TICK_LEN, col = COL_TEXT, lwd = 0.9)
  ty <- y - TICK_LEN - TICK_GAP
  for (i in seq_along(at)) {
    cx <- mapf(at[i]); w <- strwidth(labels[i], cex = cex)
    if (cx - w / 2 < XMIN) {
      text(XMIN, ty, labels[i], adj = c(0, 1), cex = cex)
    } else if (cx + w / 2 > XMAX) {
      text(XMAX, ty, labels[i], adj = c(1, 1), cex = cex)
    } else {
      text(cx, ty, labels[i], adj = c(0.5, 1), cex = cex)
    }
  }
  invisible(NULL)
}

axis_title_y <- function(ax_y, cex_tick, cex_title) {
  ax_y - TICK_LEN - TICK_GAP - strheight("X", cex = cex_tick) -
    agap() - strheight("X", cex = cex_title) / 2
}

draw_vgrid <- function(y0, y1, at, mapf, col = COL_GRID) {
  segments(mapf(at), y0, mapf(at), y1, col = col, lwd = 0.7)
  invisible(NULL)
}


## ---- 2. Generic forest block ------------------------------------------------
##
## Up to five text columns; col5 may be NULL. The x mapping is linear or
## logarithmic. Column positions come from measured string widths.

forest_block <- function(x0, x1, y0, y1,
                         labels, col2, col3, col4, col5 = NULL,
                         head1 = "Outcome", head2, head3, head4,
                         head5 = NULL,
                         est, lo, hi, xr, ticks, tick_fmt,
                         axis_title, logx = FALSE,
                         point_col = COL_PRIMARY, point_pch = 22,
                         highlight = NULL, cex = 0.74, min_forest = 0.30) {

  n <- length(labels)
  gap <- 0.016
  has5 <- !is.null(col5)

  ## Bold headers are measured separately because they are wider than the
  ## body text.
  repeat {
    hw <- function(s) strwidth(s, cex = cex, font = 2)
    w1 <- max(strwidth(labels, cex = cex), hw(head1))
    w2 <- max(strwidth(col2, cex = cex), hw(head2))
    w3 <- max(strwidth(col3, cex = cex), hw(head3))
    w4 <- max(strwidth(col4, cex = cex), hw(head4))
    w5 <- if (has5) max(strwidth(col5, cex = cex), hw(head5)) else 0
    tw <- w1 + w2 + w3 + w4 + w5 + (if (has5) 4 else 3) * gap
    if (tw <= (x1 - x0) - min_forest - gap || cex < 0.45) break
    cex <- cex - 0.01
  }

  cx1 <- x0
  cx2 <- cx1 + w1 + gap + w2
  cx3 <- cx2 + gap
  cx4 <- cx3 + w3 + gap + w4
  cx5 <- if (has5) cx4 + gap + w5 else cx4
  px0 <- cx5 + gap + 0.012
  px1 <- x1 - max(strwidth(tick_fmt, cex = cex * 0.96)) / 2

  m <- if (logx) {
    function(v) px0 + (log(v) - log(xr[1])) /
      (log(xr[2]) - log(xr[1])) * (px1 - px0)
  } else {
    function(v) px0 + (v - xr[1]) / diff(xr) * (px1 - px0)
  }

  cex_tick  <- cex * 0.96
  cex_title <- cex * 1.02
  n_tl <- length(title_lines((px0 + px1) / 2, axis_title, cex_title))
  axis_strip <- TICK_LEN + TICK_GAP + strheight("X", cex = cex_tick) +
    agap() + strheight("X", cex = cex_title) * (1 + 1.5 * (n_tl - 1)) + 0.006

  head_y <- y1
  rule_y <- y1 - strheight("X", cex = cex) * 1.15
  rows_t <- rule_y - 0.008
  rows_b <- y0 + axis_strip
  step   <- (rows_t - rows_b) / n
  if (step < strheight("X", cex = cex) * 1.15) {
    stop("forest_block: rows would overlap. Increase the panel height or ",
         "reduce cex.")
  }
  ypos   <- rows_t - step * (seq_len(n) - 0.5)

  text(cx1, head_y, head1, adj = c(0, 0.5), font = 2, cex = cex)
  text(cx2, head_y, head2, adj = c(1, 0.5), font = 2, cex = cex)
  text(cx3, head_y, head3, adj = c(0, 0.5), font = 2, cex = cex)
  text(cx4, head_y, head4, adj = c(1, 0.5), font = 2, cex = cex)
  if (has5) text(cx5, head_y, head5, adj = c(1, 0.5), font = 2, cex = cex)
  segments(cx1, rule_y, if (has5) cx5 else cx4, rule_y, col = COL_TEXT,
           lwd = 0.8)

  draw_vgrid(rows_b, rows_t + 0.004, ticks, m)
  ref <- if (logx) 1 else if (min(xr) < 0 && max(xr) > 0) 0 else 1
  if (ref >= xr[1] && ref <= xr[2]) {
    segments(m(ref), rows_b, m(ref), rows_t + 0.004, col = COL_ZERO,
             lwd = 0.9, lty = 2)
  }

  half <- min(step * 0.26, 0.009)
  for (i in seq_len(n)) {
    y  <- ypos[i]
    hl <- !is.null(highlight) && highlight[i]
    cc <- if (hl) COL_ACCENT else point_col
    ff <- if (hl) 2 else 1

    text(cx1, y, labels[i], adj = c(0, 0.5), cex = cex, font = ff)
    text(cx2, y, col2[i],   adj = c(1, 0.5), cex = cex, font = ff)
    text(cx3, y, col3[i],   adj = c(0, 0.5), cex = cex, font = ff)
    text(cx4, y, col4[i],   adj = c(1, 0.5), cex = cex, font = ff)
    if (has5) text(cx5, y, col5[i], adj = c(1, 0.5), cex = cex, font = ff)

    l <- max(lo[i], xr[1]); u <- min(hi[i], xr[2])
    segments(m(l), y, m(u), y, col = cc, lwd = 1.25)
    segments(m(l), y - half, m(l), y + half, col = cc, lwd = 1.05)
    segments(m(u), y - half, m(u), y + half, col = cc, lwd = 1.05)
    points(m(est[i]), y, pch = point_pch, bg = cc, col = cc, cex = 0.82)
  }

  ax_y <- rows_b - 0.006
  draw_xaxis(px0, px1, ax_y, ticks, tick_fmt, m, cex = cex_tick)
  title_y <- axis_title_y(ax_y, cex_tick, cex_title)
  draw_axis_title((px0 + px1) / 2, title_y, axis_title, cex_title)

  invisible(list(cex = cex, px0 = px0, px1 = px1, map = m,
                 rows_t = rows_t, rows_b = rows_b, title_y = title_y))
}


## ---- 3. Generic horizontal bar block ---------------------------------------

bar_block <- function(x0, x1, y0, y1, labels, values, xr, ticks, tick_fmt,
                      axis_title, bar_cols, right1 = NULL, head1 = "",
                      right2 = NULL, head2 = "", cex = 0.70,
                      refline = NULL, refcol = COL_ACCENT, reflab = NULL,
                      bar_frac = 0.46) {

  n <- length(values)
  gap <- 0.014

  repeat {
    hw  <- function(s) strwidth(s, cex = cex, font = 2)
    wl  <- max(strwidth(labels, cex = cex))
    wr1 <- if (is.null(right1)) 0 else
      max(strwidth(right1, cex = cex), hw(head1))
    wr2 <- if (is.null(right2)) 0 else
      max(strwidth(right2, cex = cex), hw(head2))
    used <- wl + wr1 + wr2 + 3 * gap
    if (used <= (x1 - x0) - 0.22 || cex < 0.45) break
    cex <- cex - 0.01
  }

  px0 <- x0 + wl + gap
  px1 <- x1 - wr1 - wr2 - (if (wr1 > 0) gap else 0) - (if (wr2 > 0) gap else 0)
  rx1 <- px1 + gap + wr1
  rx2 <- rx1 + gap + wr2

  cex_tick  <- cex * 0.96
  cex_title <- cex * 1.05
  n_tl <- length(title_lines((px0 + px1) / 2, axis_title, cex_title))
  axis_strip <- TICK_LEN + TICK_GAP + strheight("X", cex = cex_tick) +
    agap() + strheight("X", cex = cex_title) * (1 + 1.5 * (n_tl - 1)) + 0.006

  has_head <- nzchar(head1) || nzchar(head2)
  rows_t <- y1 - (if (has_head) 0.014 else 0.004)
  rows_b <- y0 + axis_strip
  step   <- (rows_t - rows_b) / n
  if (step < strheight("X", cex = cex) * 1.15) {
    stop("bar_block: rows would overlap. Increase the panel height or ",
         "reduce cex.")
  }
  ypos   <- rows_t - step * (seq_len(n) - 0.5)

  m <- function(v) px0 + (v - xr[1]) / diff(xr) * (px1 - px0)

  head_y <- rows_t + 0.008
  if (nzchar(head1)) text(rx1, head_y, head1, adj = c(1, 0.5), font = 2,
                          cex = cex)
  if (nzchar(head2)) text(rx2, head_y, head2, adj = c(1, 0.5), font = 2,
                          cex = cex)

  draw_vgrid(rows_b, rows_t + 0.004, ticks, m)

  bh <- step * bar_frac
  for (i in seq_len(n)) {
    y <- ypos[i]
    rect(m(xr[1]), y - bh / 2, m(min(values[i], xr[2])), y + bh / 2,
         col = bar_cols[i], border = NA)
    text(px0 - gap * 0.6, y, labels[i], adj = c(1, 0.5), cex = cex)
    if (!is.null(right1)) text(rx1, y, right1[i], adj = c(1, 0.5), cex = cex)
    if (!is.null(right2)) text(rx2, y, right2[i], adj = c(1, 0.5), cex = cex)
  }

  if (!is.null(refline)) {
    segments(m(refline), rows_b, m(refline), rows_t + 0.004, col = refcol,
             lwd = 1.0, lty = 2)
    if (!is.null(reflab)) {
      text(m(refline) - 0.006, head_y, reflab, adj = c(1, 0.5),
           cex = cex * 0.95, col = refcol)
    }
  }

  ax_y <- rows_b - 0.006
  draw_xaxis(px0, px1, ax_y, ticks, tick_fmt, m, cex = cex_tick)
  title_y <- axis_title_y(ax_y, cex_tick, cex_title)
  draw_axis_title((px0 + px1) / 2, title_y, axis_title, cex_title)

  invisible(list(cex = cex, px0 = px0, px1 = px1, map = m,
                 rows_t = rows_t, rows_b = rows_b, title_y = title_y))
}


## =============================================================================
## DATA (values as reported in the supplementary tables)
## =============================================================================

bin_lab <- c("Tic disorder", "Attention-deficit/hyperactivity disorder",
             "Anorexia nervosa", "Autism spectrum disorder",
             "Bipolar disorder", "Paralytic syndromes (ICD-10 G80–G83)",
             "Broad depression", "Parkinson's disease", "Schizophrenia",
             "Alzheimer's disease")
bin_niv <- c(9, 13, 14, 14, 15, 14, 15, 15, 15, 15)
bin_or  <- c(1.023065, 1.009700, 0.989994, 0.995857, 1.003063,
             1.002621, 0.999508, 1.010486, 1.000396, 0.999729)
bin_lo  <- c(1.005104, 1.001178, 0.974818, 0.979289, 0.995150,
             0.983287, 0.998262, 0.993148, 0.993759, 0.992885)
bin_hi  <- c(1.041348, 1.018294, 1.005407, 1.012706, 1.011038,
             1.022335, 1.000755, 1.028128, 1.007078, 1.006621)
bin_p   <- c(0.011626, 0.025598, 0.202001, 0.627697, 0.449169,
             0.792184, 0.439104, 0.237464, 0.907084, 0.938362)
bin_q   <- c(0.139514, 0.153586, 0.569915, 0.836929, 0.683512,
             0.938362, 0.683512, 0.569915, 0.938362, 0.938362)

con_lab <- c("Cognitive performance", "Neuroticism worry sub-cluster")
con_niv <- c(15, 13)
con_b   <- c(-0.001900, -0.001065)
con_lo  <- c(log(0.995743), log(0.996145))
con_hi  <- c(log(1.000467), log(1.001734))
con_p   <- c(0.115645, 0.455675)
con_q   <- c(0.462579, 0.683512)

w_lab <- c("Tic disorder", "Parkinson's disease", "Anorexia nervosa",
           "Neuroticism worry sub-cluster",
           "Attention-deficit/hyperactivity disorder",
           "Autism spectrum disorder", "Schizophrenia", "Bipolar disorder",
           "Alzheimer's disease",
           "Paralytic syndromes (ICD-10 G80–G83)",
           "Broad depression", "Cognitive performance")
w_val  <- c(51.4, 49.5, 48.0, 47.5, 45.8, 45.3, 44.6, 42.2, 40.0, 39.7,
            39.2, 38.8)
W_MEAN <- 44.3

loo_snp <- c("rs1845717", "rs12258481", "rs12534941", "rs113052371",
             "rs2935063", "rs77165025", "rs6032951", "rs349279",
             "rs2505994")
loo_b   <- c(0.025763, 0.024520, 0.024395, 0.022569, 0.022561, 0.022212,
             0.021560, 0.021405, 0.018047)
loo_se  <- c(0.009246, 0.009481, 0.009519, 0.009160, 0.009337, 0.009261,
             0.009256, 0.009354, 0.012963)
loo_p   <- c(0.005332, 0.009705, 0.010387, 0.013748, 0.015679, 0.016470,
             0.019841, 0.022123, 0.163860)
loo_n   <- rep(8, 9)
TIC_FULL_B <- 0.022803

## Locus removal, HSCR23 gene bodies and +/- 1 Mb. Binary outcomes are
## converted to the odds-ratio scale; the two continuous outcomes stay on
## their original GWAS scale and are plotted in a separate panel.
lhb_lab <- c("Autism spectrum disorder",
             "Attention-deficit/hyperactivity disorder", "Schizophrenia",
             "Tic disorder", "Parkinson's disease", "Anorexia nervosa",
             "Alzheimer's disease",
             "Paralytic syndromes (ICD-10 G80–G83)",
             "Bipolar disorder", "Broad depression")
lhb_b  <- c(-0.024111, 0.013791, 0.009558, 0.020896, 0.019434, -0.013300,
            0.005189, -0.009565, -0.002195, -0.000012)
lhb_se <- c(0.009974, 0.006854, 0.005534, 0.014387, 0.016088, 0.011407,
            0.005472, 0.015293, 0.006423, 0.001166)
lhb_p  <- c(0.015631, 0.044197, 0.084170, 0.146376, 0.227067, 0.243611,
            0.343010, 0.531661, 0.732505, 0.992031)
lhb_n  <- c(11, 10, 11, 7, 11, 11, 11, 10, 11, 11)

lhc_lab <- c("Cognitive performance", "Neuroticism worry sub-cluster")
lhc_b   <- c(-0.001266, 0.000896)
lhc_se  <- c(0.002125, 0.002347)
lhc_p   <- c(0.551366, 0.702698)
lhc_n   <- c(11, 10)

ew_cell <- c("Neural crest cells", "Enteric neurons", "FRZB+ fibroblasts",
             "Smooth muscle cells", "Mesoderm 1", "Serosa mesothelial cells",
             "Interstitial cells of Cajal", "Myofibroblast",
             "FOXL1+ fibroblasts", "Pericyte", "Arterial endothelial cell",
             "Mesoderm 2", "Lymphatic endothelial cell",
             "Venous endothelial cell", "Uniform progenitors",
             "WNT4+ fibroblasts", "G2M S enterocytes", "Enterocytes",
             "BEST4+ enterocyte", "NTS+ epithelial cells", "Immune cells",
             "Colonocytes", "Enteroendocrine", "Goblet", "Early enterocyte",
             "LGR5 stem", "Enterocyte", "Erythroblasts")
ew_fold <- c(3.034668, 3.105280, 1.360293, 1.295446, 1.252469, 1.250124,
             1.221040, 0.958923, 0.957223, 0.867844, 0.789736, 0.716421,
             0.716106, 0.677160, 0.628139, 0.614877, 0.593081, 0.573331,
             0.552470, 0.533502, 0.532291, 0.527054, 0.525851, 0.487641,
             0.483140, 0.481131, 0.451067, 0.357045)
ew_q    <- c(0.002940, 0.002940, rep(0.908951, 5), rep(0.994980, 21))

g8_fold  <- c(6.664388, 5.590588)
g8_q     <- c(0.000280, 0.000560)
h23_fold <- c(3.034668, 3.105280)
h23_q    <- c(0.002940, 0.002940)

stopifnot(abs(bin_p[1] - 0.011626) < 1e-6,
          abs(bin_p[2] - 0.025598) < 1e-6,
          sum(c(bin_q, con_q) < 0.05) == 0,
          abs(loo_p[9] - 0.163860) < 1e-6,
          abs(lhb_p[4] - 0.146376) < 1e-6,
          all(c(lhb_p, lhc_p) > 4.17e-3),
          length(lhb_lab) + length(lhc_lab) == 12,
          length(ew_cell) == 28,
          sum(ew_q < 0.05) == 2,
          abs(round(ew_fold[1], 2) - 3.03) < 1e-9,
          abs(round(ew_fold[2], 2) - 3.11) < 1e-9)


## =============================================================================
## FIGURE 1  Study design, two parallel tracks
## =============================================================================

fig1 <- function(dev) {
  f <- file.path(OUTDIR, paste0("Figure1_study_design.", dev))
  open_dev(f, 6.65, 3.30, dev)

  CEXB <- 0.64
  LX <- 0.268; RX <- 0.740; BW <- 0.440
  GAP <- 0.20 / CANVAS_H

  fit_cex <- function(lines, w, cex) {
    while (max(strwidth(lines, cex = cex)) > w - 0.024 && cex > 0.40) {
      cex <- cex - 0.01
    }
    cex
  }
  box_h <- function(lines, w, cex) {
    cex <- fit_cex(lines, w, cex)
    length(lines) * strheight("X", cex = cex) * 1.55 + 0.016
  }
  bx <- function(xc, ytop, w, lines, fill = "white", bold_first = FALSE,
                 cex = CEXB) {
    cex <- fit_cex(lines, w, cex)
    n <- length(lines)
    lhx <- strheight("X", cex = cex) * 1.55
    h <- n * lhx + 0.016
    rect(xc - w / 2, ytop - h, xc + w / 2, ytop, col = fill,
         border = COL_PRIMARY, lwd = 1.05)
    ys <- ytop - 0.008 - lhx * (seq_len(n) - 0.5)
    for (i in seq_len(n)) {
      text(xc, ys[i], lines[i], cex = cex,
           font = if (bold_first && i == 1) 2 else 1, col = COL_TEXT)
    }
    invisible(ytop - h)
  }
  arw <- function(x, y0, y1) {
    arrows(x, y0, x, y1, length = 0.05, lwd = 1.05, col = COL_GREYDK)
  }

  A <- list(
    c("Hirschsprung disease GWAS (Fadista et al. 2018)",
      "170 cases and 4,717 controls; public file contains autosomes only",
      paste0("17 instruments at P < 5 ", S_TIMES, " 10", sup(-6),
             ", ", S_R2, " < 0.001")),
    c("Two-sample MR against 12 prespecified outcomes",
      "Multiplicative random-effects IVW with",
      "under-dispersion correction",
      paste0(S_PHI, " = max[Q/(k ", S_MINUS, " 1), 1]"),
      paste0("Bonferroni ", S_ALPHA, " = 4.17 ", S_TIMES, " 10", sup(-3),
             " with BH-FDR q")),
    c("Instrument influence, HSCR23 removal and",
      "external comparison",
      paste0("HSCR23 gene bodies ", S_PM, " 1 Mb"),
      "10 phenotype-matched FinnGen R13 comparisons",
      "and 2 related-construct comparisons"),
    c("No outcome met the Bonferroni or", "BH-FDR threshold"))
  B <- list(
    c("Genomics England PanelApp Hirschsprung panel",
      "23 Green- and Amber-tier genes (HSCR23)",
      "Nested Green-tier panel of 8 genes"),
    c("Colocalisation (coloc.abf)",
      paste0("276 gene ", S_TIMES, " outcome combinations;"),
      "264 evaluable",
      paste0("Gene body ", S_PM, " 100 kb; ", S_P12, " prior sweep")),
    c("Fetal-gut cell-type expression enrichment",
      "EWCE v1.12.0; 28 Level-1 cell types",
      "22 of 23 HSCR23 genes evaluable"),
    c("HSCR23 genes were enriched in fetal neural",
      "crest cells and enteric neurons"))

  ## The two tracks carry a different amount of text. Measure both, then
  ## widen the connector gaps of the shorter one so the tracks end level.
  hA <- sum(vapply(A, box_h, numeric(1), w = BW, cex = CEXB))
  hB <- sum(vapply(B, box_h, numeric(1), w = BW, cex = CEXB))
  gapA <- GAP + max(0, (hB - hA)) / 3
  gapB <- GAP + max(0, (hA - hB)) / 3

  y0 <- 0.858
  ## Headings align with the left edge of their own column of boxes
  panel_label("A", "Instrument-based Mendelian randomisation",
              LX - BW / 2, 0.952, cex_d = 0.78)
  panel_label("B", "Locus-based analyses and biological annotation",
              RX - BW / 2, 0.952, cex_d = 0.78)

  fills <- c(TRUE, FALSE, FALSE, TRUE)
  y <- y0
  for (i in 1:4) {
    y <- bx(LX, y, BW, A[[i]], fill = if (fills[i]) COL_FILL else "white",
            bold_first = fills[i])
    if (i < 4) { arw(LX, y, y - gapA); y <- y - gapA }
  }
  y <- y0
  for (i in 1:4) {
    y <- bx(RX, y, BW, B[[i]], fill = if (fills[i]) COL_FILL else "white",
            bold_first = fills[i])
    if (i < 4) { arw(RX, y, y - gapB); y <- y - gapB }
  }

  fig_title("Figure 1. Study Design")
  dev.off()
  invisible(f)
}


## =============================================================================
## FIGURE 2  Primary IVW estimates
## =============================================================================

fig2 <- function(dev) {
  f <- file.path(OUTDIR, paste0("Figure2_primary_MR.", dev))
  open_dev(f, 6.65, 5.60, dev)

  yA <- 0.968
  panel_label("A", "Binary outcomes, logarithmic odds-ratio scale",
              0.010, yA)
  o   <- order(bin_p)
  xrA <- c(0.962, 1.058)
  tkA <- c(0.97, 0.99, 1.01, 1.03, 1.05)
  forest_block(
    x0 = 0.012, x1 = 0.988, y0 = 0.350, y1 = yA - hgap(),
    labels = bin_lab[o],
    col2 = as.character(bin_niv[o]), head2 = "No. of IVs",
    col3 = or_ci(bin_or[o], bin_lo[o], bin_hi[o]),
    head3 = "OR (95% CI)",
    col4 = sapply(bin_p[o], fmt_p_chr), head4 = "P value",
    col5 = sprintf("%.2f", bin_q[o]), head5 = "BH q",
    est = bin_or[o], lo = bin_lo[o], hi = bin_hi[o],
    xr = xrA, ticks = tkA, tick_fmt = sprintf("%.2f", tkA), logx = TRUE,
    axis_title = "OR per 1-unit increase in log-odds of HSCR liability",
    point_col = COL_PRIMARY, point_pch = 22)

  yB <- 0.262
  panel_label("B", "Continuous outcomes, original GWAS scale", 0.010, yB)
  o2  <- order(con_p)
  xrB <- c(-0.0050, 0.0030)
  tkB <- c(-0.004, -0.002, 0, 0.002)
  forest_block(
    x0 = 0.012, x1 = 0.988, y0 = 0.030, y1 = yB - hgap(),
    labels = con_lab[o2],
    col2 = as.character(con_niv[o2]), head2 = "No. of IVs",
    col3 = sprintf("%.4f (%.4f to %.4f)", con_b[o2], con_lo[o2], con_hi[o2]),
    head3 = paste0(S_BETA, " (95% CI)"),
    col4 = sapply(con_p[o2], fmt_p_chr), head4 = "P value",
    col5 = sprintf("%.2f", con_q[o2]), head5 = "BH q",
    est = con_b[o2], lo = con_lo[o2], hi = con_hi[o2],
    xr = xrB, ticks = tkB, tick_fmt = sprintf("%.3f", tkB),
    axis_title = paste0(S_BETA, " on the original outcome GWAS scale"),
    point_col = COL_PRIMARY, point_pch = 21)

  fig_title("Figure 2. Primary Inverse-Variance-Weighted Estimates")
  dev.off()
  invisible(f)
}


## =============================================================================
## FIGURE 3  Instrument influence and locus-informed analyses
## =============================================================================

## Required height of one stacked panel, in normalised units.
panel_height <- function(n_rows, cex, has_header, extra = 0) {
  sh <- strheight("X", cex = cex)
  row_h <- sh * 1.55
  axis_strip <- TICK_LEN + TICK_GAP + strheight("X", cex = cex * 0.96) +
    agap() + strheight("X", cex = cex * 1.02) * 1.9 + 0.006
  hdr <- if (has_header) sh * 1.55 else sh * 0.9
  n_rows * row_h + axis_strip + hdr + extra
}

fig3 <- function(dev) {
  f <- file.path(OUTDIR, paste0("Figure3_instrument_influence.", dev))
  open_dev(f, 6.65, 8.00, dev)

  ## The cairo PDF and cairo TIFF devices return different font metrics for
  ## the same cex, so a layout that fits one can overflow the other. Rather
  ## than fixing a type size, take the largest size at which the four panels
  ## fit on the current device and stop only if that falls below the legible
  ## floor.
  top_margin <- 0.014; bottom_margin <- 0.012
  measure <- function(cexA, cexF) {
    h <- c(panel_height(12, cexA, TRUE),
           panel_height(9,  cexF, TRUE),
           panel_height(10, cexF, TRUE),
           panel_height(2,  cexF, TRUE))
    lab_h <- strheight("X", cex = 0.86) + hgap()
    list(h = h, lab_h = lab_h,
         used = sum(h) + 4 * lab_h + top_margin + bottom_margin)
  }

  CEX_A <- 0.64; CEX_F <- 0.64
  CEX_FLOOR <- 0.54
  L <- measure(CEX_A, CEX_F)
  while (L$used > 1 && CEX_F > CEX_FLOOR) {
    CEX_A <- CEX_A - 0.01; CEX_F <- CEX_F - 0.01
    L <- measure(CEX_A, CEX_F)
  }
  if (L$used > 1) {
    stop("Figure 3 does not fit at the minimum legible type size. ",
         "Increase the canvas height by ",
         round((L$used - 1) * CANVAS_H, 2), " in.")
  }
  h <- L$h; lab_h <- L$lab_h
  slack <- 1 - L$used
  gap <- slack / 3
  message(sprintf("Figure 3 [%s]: cex %.2f, content %.2f in of %.2f in (%.0f mm)",
                  dev, CEX_F, L$used * CANVAS_H, CANVAS_H, CANVAS_H * 25.4))

  y_lab <- numeric(4); y_top <- numeric(4); y_bot <- numeric(4)
  cur <- 1 - top_margin
  for (i in 1:4) {
    y_lab[i] <- cur - strheight("X", cex = 0.86) / 2
    y_top[i] <- cur - lab_h
    y_bot[i] <- y_top[i] - h[i]
    cur <- y_bot[i] - (if (i < 4) gap else 0)
  }

  ## Panel A
  panel_label("A", "Weight carried by rs2505994 near RET", 0.010, y_lab[1])
  bar_block(x0 = 0.012, x1 = 0.988, y0 = y_bot[1], y1 = y_top[1],
            labels = w_lab, values = w_val, xr = c(0, 54),
            ticks = seq(0, 50, by = 10),
            tick_fmt = as.character(seq(0, 50, by = 10)),
            axis_title = "Share of total IVW weight carried by rs2505994, %",
            bar_cols = rep(COL_PRIMARY, length(w_val)),
            right1 = sprintf("%.1f", w_val), head1 = "%",
            refline = if (SHOW_MEAN_LINE) W_MEAN else NULL,
            refcol = COL_GREYDK,
            reflab = if (SHOW_MEAN_LINE) sprintf("Mean, %.1f%%", W_MEAN) else NULL,
            bar_frac = 0.46, cex = CEX_A)

  ## Panel B
  panel_label("B", "Tic-disorder leave-one-instrument-out estimates",
              0.010, y_lab[2])
  xrB <- c(-0.012, 0.050)
  tkB <- seq(-0.01, 0.05, by = 0.01)
  fbB <- forest_block(
    x0 = 0.012, x1 = 0.988, y0 = y_bot[2], y1 = y_top[2],
    labels = loo_snp, head1 = "Variant omitted",
    col2 = as.character(loo_n), head2 = "No. of IVs",
    col3 = sprintf("%.5f (%.5f to %.5f)", loo_b,
                   loo_b - 1.96 * loo_se, loo_b + 1.96 * loo_se),
    head3 = paste0(S_BETA, " (95% CI)"),
    col4 = sapply(loo_p, fmt_p_chr), head4 = "P value",
    est = loo_b, lo = loo_b - 1.96 * loo_se, hi = loo_b + 1.96 * loo_se,
    xr = xrB, ticks = tkB, tick_fmt = sprintf("%.2f", tkB),
    axis_title = paste0(S_BETA, " for tic disorder"),
    highlight = loo_snp == "rs2505994", cex = CEX_F)
  segments(fbB$map(TIC_FULL_B), fbB$rows_b, fbB$map(TIC_FULL_B), fbB$rows_t,
           col = COL_GREYDK, lwd = 0.9, lty = 3)

  ## Panel C, binary outcomes on the odds-ratio scale
  panel_label("C",
              paste0("Locus-informed removal, HSCR23 ", S_PM,
                     " 1 Mb: binary outcomes"), 0.010, y_lab[3])
  or_c  <- exp(lhb_b)
  or_lo <- exp(lhb_b - 1.96 * lhb_se)
  or_hi <- exp(lhb_b + 1.96 * lhb_se)
  xrC <- c(0.950, 1.062)
  tkC <- c(0.96, 0.98, 1.00, 1.02, 1.04, 1.06)
  forest_block(
    x0 = 0.012, x1 = 0.988, y0 = y_bot[3], y1 = y_top[3],
    labels = lhb_lab,
    col2 = as.character(lhb_n), head2 = "No. of IVs",
    col3 = or_ci(or_c, or_lo, or_hi),
    head3 = "OR (95% CI)",
    col4 = sapply(lhb_p, fmt_p_chr), head4 = "P value",
    est = or_c, lo = or_lo, hi = or_hi,
    xr = xrC, ticks = tkC, tick_fmt = sprintf("%.2f", tkC), logx = TRUE,
    axis_title = "OR after removal of panel-window instruments",
    cex = CEX_F)

  ## Panel D, continuous outcomes on their original scale
  panel_label("D",
              paste0("Locus-informed removal, HSCR23 ", S_PM,
                     " 1 Mb: continuous outcomes"), 0.010, y_lab[4])
  xrD <- c(-0.0065, 0.0065)
  tkD <- c(-0.006, -0.003, 0, 0.003, 0.006)
  forest_block(
    x0 = 0.012, x1 = 0.988, y0 = y_bot[4], y1 = y_top[4],
    labels = lhc_lab,
    col2 = as.character(lhc_n), head2 = "No. of IVs",
    col3 = sprintf("%.5f (%.5f to %.5f)", lhc_b,
                   lhc_b - 1.96 * lhc_se, lhc_b + 1.96 * lhc_se),
    head3 = paste0(S_BETA, " (95% CI)"),
    col4 = sapply(lhc_p, fmt_p_chr), head4 = "P value",
    est = lhc_b, lo = lhc_b - 1.96 * lhc_se, hi = lhc_b + 1.96 * lhc_se,
    xr = xrD, ticks = tkD, tick_fmt = sprintf("%.3f", tkD),
    axis_title = paste0(S_BETA, " after removal of panel-window instruments"),
    point_pch = 21, cex = CEX_F)

  fig_title("Figure 3. Instrument Influence and Locus-Informed Analyses")
  dev.off()
  invisible(f)
}


## =============================================================================
## FIGURE 4  Fetal-gut cell-type expression enrichment
## =============================================================================

fig4 <- function(dev) {
  f <- file.path(OUTDIR, paste0("Figure4_EWCE_fetal_gut.", dev))
  open_dev(f, 6.65, 6.00, dev)

  ord  <- order(ew_fold, decreasing = TRUE)
  cell <- ew_cell[ord]; fold <- ew_fold[ord]; qq <- ew_q[ord]
  sig  <- qq < 0.05
  qtxt <- ifelse(sig, sapply(qq, function(z) sci(z, 1)),
                 sprintf("%.2f", qq))

  yA   <- 0.972
  A_y1 <- yA - hgap()
  A_y0 <- 0.068

  panel_label("A", "HSCR23 panel, 22 evaluable genes", 0.010, yA)
  fa <- bar_block(x0 = 0.012, x1 = 0.578, y0 = A_y0, y1 = A_y1,
                  labels = cell, values = fold, xr = c(0, 3.3),
                  ticks = seq(0, 3, by = 0.5),
                  tick_fmt = sprintf("%.1f", seq(0, 3, by = 0.5)),
                  axis_title = "Fold enrichment",
                  bar_cols = ifelse(sig, COL_PRIMARY, COL_GREY),
                  right1 = sprintf("%.2f", fold), head1 = "Fold",
                  right2 = qtxt, head2 = "BH q",
                  cex = 0.62, refline = 1, refcol = COL_ZERO,
                  bar_frac = 0.62)
  safe_text_center(0.295, fa$title_y - ngap(),
                   "100,000 bootstrap replicates; teal bars indicate BH q < 0.05",
                   cex = 0.60, col = COL_GREYDK)

  ## Panel B
  labsB <- c("HSCR23", "Green-tier", "HSCR23", "Green-tier")
  valsB <- c(h23_fold[1], g8_fold[1], h23_fold[2], g8_fold[2])
  qsB   <- c(h23_q[1], g8_q[1], h23_q[2], g8_q[2])
  colsB <- c(COL_PRIMARY, COL_LIGHT, COL_PRIMARY, COL_LIGHT)
  qsB_t <- sapply(qsB, function(z) sci(z, 1))

  x0 <- 0.614; x1 <- 0.988
  cexB <- 0.62
  wl <- max(strwidth(c(labsB, "Neural crest cells", "Enteric neurons"),
                     cex = cexB))
  wr <- max(strwidth(c(sprintf("%.2f", valsB), "Fold"), cex = cexB))
  wq <- max(strwidth(c(qsB_t, "BH q"), cex = cexB))
  gp <- 0.010
  px0 <- x0 + wl + gp
  px1 <- x1 - wr - wq - 2 * gp
  rxf <- px1 + gp + wr
  rxq <- rxf + gp + wq
  xrB <- c(0, 7.4); tkB <- seq(0, 6, by = 2)
  mB <- function(v) px0 + (v - xrB[1]) / diff(xrB) * (px1 - px0)

  notes <- c("Descriptive nested-panel sensitivity analysis.",
             "Panel size changes the bootstrap null distribution,",
             "so the two panels are not compared formally.")
  cex_note <- 0.60
  nl  <- strheight("X", cex = cex_note) * 1.75
  lhB <- strheight("X", cex = cexB) * 2.0

  h_head  <- 0.020
  h_bars  <- 8.0 * lhB
  cex_tt  <- cexB * 1.05
  h_axis  <- 0.006 + TICK_LEN + TICK_GAP + strheight("X", cex = cexB * 0.96) +
             agap() + strheight("X", cex = cex_tt)
  h_notes <- ngap() + nl * (length(notes) - 1) +
             strheight("X", cex = cex_note)
  total_B <- h_head + h_bars + h_axis + h_notes
  centre  <- (A_y0 + A_y1) / 2
  rows_t  <- centre + total_B / 2 - h_head

  panel_label("B", "Nested Green-tier panel", 0.608,
              rows_t + h_head + hgap())

  gy <- c(rows_t, rows_t - 4.6 * lhB)
  by <- list(c(rows_t - 1.35 * lhB, rows_t - 2.45 * lhB),
             c(rows_t - 5.95 * lhB, rows_t - 7.05 * lhB))
  rows_b <- rows_t - h_bars

  draw_vgrid(rows_b, rows_t + 0.010, tkB, mB)
  segments(mB(1), rows_b, mB(1), rows_t + 0.010, col = COL_ZERO,
           lwd = 0.9, lty = 2)
  text(rxf, rows_t + 0.018, "Fold", adj = c(1, 0.5), font = 2, cex = cexB)
  text(rxq, rows_t + 0.018, "BH q", adj = c(1, 0.5), font = 2, cex = cexB)

  k <- 1
  for (g in 1:2) {
    text(x0, gy[g], c("Neural crest cells", "Enteric neurons")[g],
         adj = c(0, 0.5), font = 2, cex = cexB * 1.05)
    for (j in 1:2) {
      y <- by[[g]][j]
      rect(px0, y - lhB * 0.34, mB(valsB[k]), y + lhB * 0.34,
           col = colsB[k], border = NA)
      text(px0 - gp * 0.6, y, labsB[k], adj = c(1, 0.5), cex = cexB)
      text(rxf, y, sprintf("%.2f", valsB[k]), adj = c(1, 0.5), cex = cexB)
      text(rxq, y, qsB_t[k], adj = c(1, 0.5), cex = cexB)
      k <- k + 1
    }
  }

  ax_yB <- rows_b - 0.006
  draw_xaxis(px0, px1, ax_yB, tkB, as.character(tkB), mB,
             cex = cexB * 0.96)
  ty <- axis_title_y(ax_yB, cexB * 0.96, cex_tt)
  safe_text_center((px0 + px1) / 2, ty, "Fold enrichment", cex = cex_tt)

  for (i in seq_along(notes)) {
    safe_text_center((x0 + x1) / 2, ty - ngap() - nl * (i - 1),
                     notes[i], cex = cex_note, col = COL_GREYDK)
  }

  stopifnot(all(abs(qsB - c(0.002940, 0.000280, 0.002940, 0.000560)) < 1e-6))

  fig_title("Figure 4. Fetal-Gut Cell-Type Expression Enrichment")
  dev.off()
  invisible(f)
}


## =============================================================================
## Build
## =============================================================================

for (fn in list(fig1, fig2, fig3, fig4)) {
  fn("tiff"); fn("pdf")
}

files <- list.files(OUTDIR, full.names = TRUE)
man <- data.frame(file = basename(files),
                  bytes = file.info(files)$size,
                  stringsAsFactors = FALSE)
write.csv(man, file.path(OUTDIR, "FIGURE_MANIFEST.csv"), row.names = FALSE)

cat("\nFigures written to", normalizePath(OUTDIR), "\n")
print(man)
cat("\nTIFF resolution:", RES_DPI, "dpi; PDF written with cairo_pdf",
    "(fonts embedded)\n")
cat("In-figure titles:", if (SHOW_FIG_TITLE) "ON" else "OFF", "\n")
cat("Mean-weight line in Figure 3A:",
    if (SHOW_MEAN_LINE) "ON" else "OFF", "\n")
