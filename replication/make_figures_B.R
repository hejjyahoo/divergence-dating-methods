# make_figures_B.R -----------------------------------------------------------
# Vector (PDF) figures for Paper B "Depth lives in the metric".
# Self-contained: reads ./data/*.tsv, writes ./figures/*.pdf.
# Run from the paperB directory:   Rscript make_figures_B.R
# Requires: base R (>=4.0), no extra packages.
# -----------------------------------------------------------------------------

# ---- locate script directory (works with Rscript --file=...) -----------------
fa <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
here <- if (length(fa)) dirname(normalizePath(sub('^--file=', '', fa[1]))) else getwd()
DATA <- file.path(here, 'data'); FIG <- file.path(here, 'figures')
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
# --png: write PNG previews instead of PDFs (visual inspection).
# For both outputs, run the script twice: once plain, once with --png.
PREVIEW <- '--png' %in% commandArgs(TRUE)
open_dev <- function(name, w, h) {
  if (PREVIEW) png(file.path(FIG, sub('\\.pdf$', '.png', name)),
                   width = w * 110, height = h * 110, res = 110)
  else pdf(file.path(FIG, name), width = w, height = h)
}

# ---- group name map: Chinese (data files) -> English (figures) --------------
# (\\u escapes keep this script ASCII-safe on any locale)
G <- c('\u5317\u4eac\u5b98\u8bdd' = 'Beijing Mandarin',
       '\u5180\u9c81/\u77f3\u6d4e' = 'Ji-Lu / Shijiazhuang',
       '\u80f6\u8fbd' = 'Jiao-Liao',
       '\u4e1c\u5317' = 'Northeastern',
       '\u5170\u94f6' = 'Lan-Yin',
       '\u4e2d\u539f\u5b98\u8bdd' = 'Central Plains',
       '\u897f\u5357\u5b98\u8bdd' = 'Southwestern',
       '\u6c5f\u6dee\u5b98\u8bdd' = 'Jiang-Huai',
       '\u664b\u8bed' = 'Jin',
       '\u5fbd\u8bed' = 'Hui',
       '\u5434\u8bed' = 'Wu',
       '\u6e58\u8bed' = 'Xiang',
       '\u5ba2\u5bb6\u8bdd' = 'Hakka',
       '\u8d63\u8bed' = 'Gan',
       '\u5e73\u8bdd' = 'Pinghua',
       '\u95fd\u8bed' = 'Min',
       '\u7ca4\u8bed' = 'Yue')

# ---- parsers ----------------------------------------------------------------
read_utf8 <- function(p) readLines(p, encoding = 'UTF-8', warn = FALSE)

# mcmctree group_ages tsv: "group \t n \t CE [lo,hi] / attach (...)" -> BP
parse_mcct <- function(p, col) {
  out <- list()
  for (ln in read_utf8(p)[-1]) {
    c_ <- strsplit(ln, '\t', fixed = TRUE)[[1]]
    if (length(c_) < col) next
    m <- regmatches(c_[col], regexec('^(-?[0-9]+) \\[(-?[0-9]+),(-?[0-9]+)\\]', c_[col]))[[1]]
    if (!length(m)) next
    out[[c_[1]]] <- c(mean = 2000 - as.numeric(m[2]),
                      lo   = 2000 - as.numeric(m[4]),
                      hi   = 2000 - as.numeric(m[3]))
  }
  out
}
# seed-average two mcmctree chains: mean of means, union of CIs
avg_mcct <- function(a, b) {
  ks <- intersect(names(a), names(b))
  setNames(lapply(ks, function(k) c(mean = mean(c(a[[k]]['mean'], b[[k]]['mean'])),
                                    lo = min(a[[k]]['lo'], b[[k]]['lo']),
                                    hi = max(a[[k]]['hi'], b[[k]]['hi']))), ks)
}
# BEAST-side tsv: "group \t n \t mono \t meanBP \t median \t [lo,hi] \t ..." -> BP
parse_beast <- function(p) {
  out <- list()
  for (ln in read_utf8(p)[-1]) {
    c_ <- strsplit(ln, '\t', fixed = TRUE)[[1]]
    if (length(c_) < 6) next
    m <- regmatches(c_[6], regexec('^\\[(-?[0-9]+),(-?[0-9]+)\\]', c_[6]))[[1]]
    if (!length(m)) next
    out[[c_[1]]] <- c(mean = as.numeric(c_[4]), lo = as.numeric(m[2]), hi = as.numeric(m[3]))
  }
  out
}

# ---- data -------------------------------------------------------------------
n4   <- parse_mcct(file.path(DATA, 'group_ages_n4.tsv'), 3)          # cont456
raw  <- parse_mcct(file.path(DATA, 'group_ages_raw.tsv'), 3)         # cont456
ta   <- parse_mcct(file.path(DATA, 'group_ages_T_pilot.tsv'), 3)     # TA pilot
tb   <- avg_mcct(parse_mcct(file.path(DATA, 'group_ages_TF.tsv'), 3),
                 parse_mcct(file.path(DATA, 'group_ages_TF.tsv'), 4))
tc   <- avg_mcct(parse_mcct(file.path(DATA, 'group_ages_TF.tsv'), 5),
                 parse_mcct(file.path(DATA, 'group_ages_TF.tsv'), 6))
b2_s <- parse_beast(file.path(DATA, 'td_fixed_group_ages.tsv'))
b2_r <- parse_beast(file.path(DATA, 'td_binraw_group_ages.tsv'))
bx_s <- parse_beast(file.path(DATA, 'tdx_fixrp2_5m_group_ages.tsv'))
bx_r <- parse_beast(file.path(DATA, 'tdx_rawfix_group_ages.tsv'))

groups <- names(G)
stopifnot(all(groups %in% names(n4)))
ord <- groups[order(-sapply(groups, function(g) n4[[g]]['mean']))]  # oldest first

# ---- drawing helpers --------------------------------------------------------
COL <- c(n4 = '#1f77b4', raw = '#7f7f7f', TA = '#ff7f0e', TB = '#2ca02c', TC = '#9467bd')
PCH <- c(n4 = 16, raw = 15, TA = 17, TB = 18, TC = 8)

draw_ci <- function(v, y, col, pch, xlim = NULL, cex = 1.0) {
  lo <- v[['lo']]; hi <- v[['hi']]; m <- v[['mean']]
  if (!is.null(xlim)) { lo <- max(lo, xlim[1]); hi <- min(hi, xlim[2]) }
  segments(lo, y, hi, y, col = col, lwd = 2)
  segments(lo, y - .25, lo, y + .25, col = col, lwd = 1.5)
  segments(hi, y - .25, hi, y + .25, col = col, lwd = 1.5)
  mm <- if (is.null(xlim)) m else min(max(m, xlim[1]), xlim[2])
  points(mm, y, col = col, bg = col, pch = pch, cex = cex)
  if (!is.null(xlim) && (v[['lo']] < xlim[1] || v[['hi']] > xlim[2]))
    points(if (v[['lo']] < xlim[1]) xlim[1] else xlim[2], y, pch = if (v[['lo']] < xlim[1]) '<' else '>',
           col = col, cex = 1.2)
}
anchor <- function(x, lab, col, y = NULL) {
  abline(v = x, lty = 2, col = col, lwd = 1.2)
  if (is.null(y)) y <- par('usr')[4] - 0.3
  text(x, y, lab, pos = 3, cex = 0.95, col = col, xpd = FALSE)
}

# ---- Figure 1: transform ladder (5 recipes x 17 groups) ---------------------
open_dev('fig1_transform_ladder.pdf', 9.6, 9.8)
par(mar = c(5.0, 9.8, 3.0, 1.2), family = 'sans')
nr <- 5; ng <- length(ord); ytop <- ng * nr
plot.new(); plot.window(xlim = c(0, 1450), ylim = c(0.5, ytop + 6))
for (t in seq(0, 1400, 200)) segments(t, 0.5, t, ytop + 6, col = rgb(0,0,0,.07))
axis(1, at = seq(0, 1400, 200), cex.axis = 1.05); mtext('Years before 2000 CE (BP)', 1, 3.3, cex = 1.1)
ycenters <- sapply(seq_len(ng), function(i) ytop - (i - 1) * nr - nr / 2)
axis(2, at = ycenters, labels = G[ord], las = 1, cex.axis = 1.05)
mtext('Group (MRCA of all sampled points; ordered by n4 posterior age)', 2, 6.4, cex = 1.1)
rec <- list(list(n4, 'n4'), list(raw, 'raw'), list(ta, 'TA'), list(tb, 'TB'), list(tc, 'TC'))
for (i in seq_len(ng)) for (j in seq_len(nr)) {
  y <- ytop - (i - 1) * nr - (j - 0.5)
  d <- rec[[j]][[1]]; g <- ord[i]
  if (!is.null(d[[g]])) draw_ci(d[[g]], y, COL[rec[[j]][[2]]], PCH[rec[[j]][[2]]])
  if (j < nr) segments(0, y + .5, 1450, y + .5, col = rgb(0,0,0,.05))
}
anchor(1399, 'Qieyun 1399 BP', 'firebrick', y = 1.5)
anchor(676, 'Zhongyuan Yinyun 676 BP', '#8c564b', y = 1.5)
legend('top', legend = c('n4 affine (main analysis)', 'raw native scale',
                         'TA arcsine (pilot chain)', 'TB normal scores (full, 2 seeds)',
                         'TC TB + column thinning (full, 2 seeds)'),
       col = COL[c('n4','raw','TA','TB','TC')], pch = PCH[c('n4','raw','TA','TB','TC')],
       pt.bg = COL, lwd = 2, ncol = 2, cex = 1.05, bty = 'n')
title('Posterior group MRCA ages under five preprocessing recipes of the same u2 data',
      line = 1.6, cex.main = 1.05)
box()
dev.off()

# ---- Figure 2: scale sensitivity across engines (n4 vs raw) -----------------
open_dev('fig2_scale_sensitivity.pdf', 11.6, 8.2)
par(mfcol = c(1, 3), mar = c(4.6, 9.2, 3.6, .8), family = 'sans', oma = c(5.2, 0, 0, 0))
panel <- function(ds, dr, xlim, ttl) {
  nr2 <- 2; ytop2 <- ng * nr2
  plot.new(); plot.window(xlim = xlim, ylim = c(0.5, ytop2 + 0.5))
  st <- if (diff(xlim) > 1200) 200 else 100
  for (t in seq(ceiling(xlim[1]/st)*st, xlim[2], st)) segments(t, .5, t, ytop2 + .5, col = rgb(0,0,0,.07))
  axis(1, at = seq(ceiling(xlim[1]/st)*st, xlim[2], st), cex.axis = 1.05)
  yc <- sapply(seq_len(ng), function(i) ytop2 - (i - 1) * nr2 - nr2 / 2)
  axis(2, at = yc, labels = G[ord], las = 1, cex.axis = 1.0)
  sh <- mean(abs(sapply(ord, function(g) ds[[g]]['mean'] - dr[[g]]['mean'])))
  title(main = sprintf('%s\nmean |shift| = %.0f yr', ttl, sh), cex.main = 1.05)
  for (i in seq_len(ng)) {
    y <- ytop2 - (i - 1) * nr2
    draw_ci(ds[[ord[i]]], y + 1, '#1f77b4', 16, xlim)
    draw_ci(dr[[ord[i]]], y + .5, '#ff7f0e', 15, xlim)
  }
  for (a in c(1399, 676)) if (a > xlim[1] && a < xlim[2]) anchor(a, '', 'firebrick')
  box()
}
panel(n4, raw, c(0, 1450),    'mcmctree, continuous BM (independent traits)')
panel(b2_s, b2_r, c(0, 1000), 'BEAST2, binary threshold')
panel(bx_s, bx_r, c(700, 2300), 'BEAST.X, multivariate BM (PCA-20)')
legend('bottom', legend = c('n4 scaled (main analysis)', 'raw native scale'),
       col = c('#1f77b4', '#ff7f0e'), pch = c(16, 15), pt.bg = c('#1f77b4', '#ff7f0e'),
       lwd = 2, ncol = 2, cex = 1.15, bty = 'n', xpd = NA, inset = c(0, -.075))
mtext('Years before 2000 CE (BP)', side = 1, line = 4.0, outer = TRUE, cex = 1.2)
dev.off()

# ---- Figure 3: root-age summary across recipe x engine ----------------------
root <- read.csv(file.path(DATA, 'root_ages_summary.csv'), stringsAsFactors = FALSE)
open_dev('fig3_root_matrix.pdf', 7.6, 4.6)
par(mar = c(4.4, 13.5, 1.6, 1.2), family = 'sans')
ecol <- c(mcmctree = '#1f77b4', BEAST2 = '#ff7f0e', 'BEAST.X' = '#9467bd')
n <- nrow(root); plot.new(); plot.window(xlim = c(1300, 3300), ylim = c(0.5, n + 0.5))
for (t in seq(1400, 3200, 200)) segments(t, .5, t, n + .5, col = rgb(0,0,0,.07))
axis(1, at = seq(1400, 3200, 200), cex.axis = 1.05); mtext('Years before 2000 CE (BP)', 1, 3.2, cex = 1.1)
axis(2, at = n:1, labels = root$label, las = 1, cex.axis = 1.0)
for (i in seq_len(n)) {
  y <- n - i + 1; col <- ecol[root$engine[i]]
  if (is.na(root$lo[i])) {
    points(root$mean[i], y, col = col, bg = col, pch = 16, cex = 1.2)
  } else {
    lo <- max(root$lo[i], 1300); hi <- min(root$hi[i], 3300)
    segments(lo, y, hi, y, col = col, lwd = 2.5)
    points(lo, y, pch = if (root$lo[i] < 1300) '<' else 22, col = col, cex = .9)
    points(hi, y, pch = if (root$hi[i] > 3300) '>' else 22, col = col, cex = .9)
    points(root$mean[i], y, col = col, bg = 'white', pch = 16, cex = 1.2)
  }
}
abline(v = 1399, lty = 2, col = 'firebrick', lwd = 1.2)
text(1399, .8, 'Qieyun 1399 BP', pos = 4, cex = .95, col = 'firebrick', offset = .25)
legend(x = 2600, y = 9.3, legend = names(ecol), col = ecol, pch = 16, pt.bg = ecol, cex = 1.0, bty = 'n')
box()
dev.off()

cat('figures written to', FIG, '\n')
