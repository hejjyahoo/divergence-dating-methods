# -*- coding: UTF-8 -*-
# figs_v2_common.R — shared helpers for the v2 figure redesign (rollback-safe:
# v2 scripts live in replication_v2/, outputs go to figures_v2/; the original
# figures/ and replication/ trees are never touched).
# Source this from each make_*_v2.R:  source('replication_v2/figs_v2_common.R')

suppressMessages({library(ggtree); library(treeio); library(ggplot2); library(ape)})

FIGDIR <- 'figures_v2'
dir.create(FIGDIR, showWarnings = FALSE)

# ---- palettes -------------------------------------------------------------
# Dark2 shared with fig4/5/6 (one-hot & u2 control trees, 8 groups)
pal_en <- c(Gan = '#1b9e77', Hakka = '#d95f02', JH_Man = '#7570b3', Min = '#e7298a',
            N_Man = '#7570b3', SW_Man = '#7570b3', Man = '#7570b3', P_T = '#66a61e',
            T = '#66a61e', Wu = '#e6ab02', Xiang = '#a6761d', Yue = '#666666',
            GAN = '#1b9e77', HK = '#d95f02', M = '#7570b3', MIN = '#e7298a',
            PT = '#66a61e', WU = '#e6ab02', XG = '#a6761d', YUE = '#666666')

# 17 dialect groups of the P20 trees (tip prefix -> Chinese group name),
# matching the Fig S1 heatmap / tab_p20_groups convention.
grp17 <- c('北京官话' = '北京官话', '冀鲁/石济' = '冀鲁/石济', '胶辽' = '胶辽',
           '东北' = '东北', '中原官话' = '中原官话', '兰银' = '兰银',
           '西南官话' = '西南官话', '江淮官话' = '江淮官话', '晋语' = '晋语',
           '吴语' = '吴语', '湘语' = '湘语', '赣语' = '赣语', '客家话' = '客家话',
           '平话' = '平话', '闽语' = '闽语', '粤语' = '粤语', '徽语' = '徽语')
prefix2grp <- c(M_BJ = '北京官话', M_JL = '冀鲁/石济', M_JO = '胶辽', M_NE = '东北',
                M_CP = '中原官话', M_LY = '兰银', M_SW = '西南官话', M_JH = '江淮官话',
                JIN = '晋语', WU = '吴语', XG = '湘语', GAN = '赣语', HK = '客家话',
                PT = '平话', MIN = '闽语', YUE = '粤语', HUI = '徽语',
                OC = '切韵(OC)', RB = '中原音韵(RB)')
# 17 distinguishable hues for the dialect groups (rhyme-book tips get black)
pal_cn <- setNames(hcl(h = seq(15, 375, length.out = 17) %% 360, c = 65, l = 55),
                   unname(grp17))
pal_cn <- c(pal_cn, '切韵(OC)' = 'black', '中原音韵(RB)' = 'black')

# ---- tip grouping ----------------------------------------------------------
# P20 trees: tips like "M_JL_盐山" / "OC_中古音" / "RB_中原音韵"
grp_of_tips_p20 <- function(tips) {
  pre <- sub('_.*$', '', tips)
  unname(ifelse(pre %in% names(prefix2grp), prefix2grp[pre], '?'))
}
# one-hot / u2 control trees: suffix "_Group" (B4) or "GRO_" prefix (E4)
grp_of_tips_suffix <- function(tips) sub('^.*_', '', tips)
grp_of_tips_prefix <- function(tips) sub('_.*$', '', tips)

# ---- age-string parsing ----------------------------------------------------
# "1952[1438,2479]" or "1229 [1179,1267] / 1218 (...)" -> data.frame(age,lo,hi)
parse_age <- function(s) {
  m <- regmatches(as.character(s), regexec('([0-9]+)\\s*\\[\\s*([0-9]+)\\s*,\\s*([0-9]+)\\s*\\]',
                                           as.character(s)))
  do.call(rbind, lapply(m, function(x)
    if (length(x) == 4) data.frame(age = as.numeric(x[2]), lo = as.numeric(x[3]),
                                   hi = as.numeric(x[4]))
    else data.frame(age = NA_real_, lo = NA_real_, hi = NA_real_)))
}

# ---- save helper: pdf + png preview into figures_v2/ ----------------------
save_v2 <- function(p, base, width, height, dpi = 160) {
  ggsave(file.path(FIGDIR, paste0(base, '.pdf')), p, width = width, height = height)
  ggsave(file.path(FIGDIR, paste0(base, '.png')), p, width = width, height = height, dpi = dpi)
  cat(base, 'written ->', FIGDIR, '\n')
}

# ---- Chinese font (portable R on Windows) ----------------------------------
if (Sys.info()['sysname'] == 'Windows') {
  suppressMessages({library(showtext); font_add('FangSong', 'C:/Windows/Fonts/simfang.ttf'); showtext_auto()})
}

# ---- shared theme bits ------------------------------------------------------
theme_v2 <- function(base = 8) theme_bw(base_size = base) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        plot.title = element_text(size = base + 1, face = 'bold'),
        plot.subtitle = element_text(size = base - 0.5, color = 'grey30'))

# ---- fan range equaliser ----------------------------------------------------
# ggtree's fan radius equals the tree's root depth in branch-length units, which
# differs between trees -> auto panel ranges differ -> fans render at different
# sizes side by side, and outer clade labels get clipped at the panel edge.
# Invisible anchors at +/- k * rd (rd = this fan's own radius) make every panel
# span the identical relative range, so all fans share one size and labels stay
# inside the panel (never colliding with the title above it).
fan_anchor <- function(p, k = 1.55) {
  rd <- max(p$data$x, na.rm = TRUE)
  p + annotate('point', x = c(-k, k) * rd, y = c(0, 0), alpha = 0, size = 0.01) +
      annotate('point', x = c(0, 0), y = c(-k, k) * rd, alpha = 0, size = 0.01)
}

# fan angle (degrees, 90 = top) of a node in the transformed fan coordinates;
# labels in the top sector are laid out horizontally so their radial text
# cannot reach the plot title/subtitle above the panel.
fan_angle_deg <- function(p, node) {
  xy <- p$data[p$data$node == node, ]
  if (!nrow(xy)) return(NA_real_)
  atan2(xy$y[1], xy$x[1]) * 180 / pi
}

# clade label with a PROPORTIONAL offset: geom_cladelab's offset is in data
# units (branch-length depth), which differ by orders of magnitude between the
# one-hot tree (depth ~0.6) and the u2 trees (depth ~25) -> a fixed offset is
# invisible on u2. off is given as a fraction of the tree's own depth. Text is
# curved along the arc (align=TRUE), so it never extends radially into the
# title; fan_anchor() keeps the whole label band inside the panel.
clade_label <- function(p, nd, lab, col, off = 0.22, fsize = 2.4, horiz = FALSE,
                        bar_off = NULL) {
  rd <- max(p$data$x, na.rm = TRUE)
  # two layers: the colored bar sits close to the tree (bar_off), the text far
  # enough outside it that the glyphs (which grow inward from the anchor at the
  # bottom half of the fan) never cross the bar.
  bar <- if (is.null(bar_off)) max(0.03, off - 0.16) else bar_off
  p <- p + geom_cladelab(node = nd, label = '', angle = 'auto', align = TRUE,
                         offset = bar * rd, fontsize = fsize, textcolor = col,
                         barcolor = col, barsize = 0.4)
  if (isTRUE(horiz))
    p + geom_cladelab(node = nd, label = lab, angle = 0, align = FALSE,
                      offset = off * rd, fontsize = fsize, textcolor = col,
                      barcolor = 'transparent', barsize = 0.001)
  else
    p + geom_cladelab(node = nd, label = lab, angle = 'auto', align = TRUE,
                      offset = off * rd, fontsize = fsize, textcolor = col,
                      barcolor = 'transparent', barsize = 0.001)
}
