# -*- coding: UTF-8 -*-
# make_s1_v2.R — v2 redesign of the P20 supplementary figures:
#   s1_free_vs_fixed.pdf (Fig S2): shared-time-axis pair of compact trees
#     (BEAST.X free topology vs fixed parsimony topology) + dumbbell of root +
#     17 group MRCA ages, free vs fixed.
#   s1_dates.pdf (Fig S3): dumbbell of the three tip-date conditions + three
#     compact trees (both dates / OC only / RB only).
# No per-tip labels (group colour strips + rhyme-book tips only); population /
# dynasty / event overlays are NOT drawn here (full annotated trees remain in
# the replication package). Outputs figures_v2/.
# Run from paperB/Cladistics_standalone/:
#   Rscript --encoding=UTF-8 replication_v2/make_s1_v2.R
source('replication_v2/figs_v2_common.R')
suppressMessages(library(patchwork))

R3 <- '../../replication_3tree/results'
ENDYEAR <- 2000; SPAN <- 100   # TipDate timeunit: year = 2000 - 100*t

# ---------- compact tree panel (no tip labels except rhyme books) ----------
compact_tree <- function(trefile, title, mark13c = TRUE, show_legend = FALSE) {
  tree <- treeio::read.nhx(trefile)
  p <- ggtree(tree, yscale = 'none', size = 0.2, color = 'grey65')
  tips <- p$data$label[p$data$isTip]
  grp  <- grp_of_tips_p20(tips)
  p <- p %<+% data.frame(label = tips, group = unname(grp), stringsAsFactors = FALSE)
  rd <- max(p$data$x)
  p <- p +
    geom_tippoint(aes(color = group), size = 0.6) +
    scale_color_manual(values = pal_cn, name = NULL,
                       guide = if (show_legend) guide_legend(ncol = 3) else 'none') +
    scale_x_continuous(breaks = seq(0, ceiling(rd), by = 5),
                       labels = ENDYEAR - seq(0, ceiling(rd), by = 5) * SPAN,
                       expand = expansion(mult = c(0.10, 0.05))) +
    theme_tree2() +
    theme(text = element_text(size = 6),
          axis.line.y = element_line(color = 'black', linewidth = 0.3),
          axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          plot.title = element_text(size = 7, hjust = 0.5),
          panel.border = element_rect(fill = NA, color = 'grey80', linewidth = 0.3),
          legend.position = if (show_legend) c(0.06, 0.9) else 'none',
          legend.justification = c(0, 1),
          legend.background = element_rect(fill = alpha('white', 0.92), color = 'grey75', linewidth = 0.25),
          legend.text = element_text(family = 'FangSong', size = 5.5),
          legend.key.size = unit(0.5, 'lines')) +
    labs(title = title, x = NULL) +
    ylim(min(p$data$y) - 3, max(p$data$y) + 3)   # margin so rhyme-book labels fit
  # label only the two rhyme-book tips (placed left of the tip so they cannot
  # be clipped by the panel's right edge)
  for (lab in c('OC_中古音', 'RB_中原音韵')) {
    xy <- p$data[p$data$label == lab, ]
    if (nrow(xy)) p <- p + annotate('label', x = xy$x[1] - rd * 0.015, y = xy$y[1],
                                    label = lab, family = 'FangSong', size = 2.4, hjust = 1,
                                    fill = 'white', alpha = 0.85, label.size = 0,
                                    label.padding = grid::unit(0.08, 'lines'))
  }
  # root age label from the tree's own annotation (root sits at x = 0)
  rooty <- p$data$y[p$data$x == 0][1]
  rootyear <- round(ENDYEAR - SPAN * rd, 0)
  rootlab <- if (rootyear < 0) sprintf('root %d BCE', -rootyear) else sprintf('root %d CE', rootyear)
  p <- p + annotate('label', x = rd * 0.02, y = rooty,
                    label = rootlab, size = 2.2,
                    hjust = 0, fill = 'white', alpha = 0.9, label.size = 0,
                    label.padding = grid::unit(0.1, 'lines'))
  if (mark13c) {   # 13th-century cluster MRCA (Ji-Lu + Jiao-Liao tips)
    tt <- tips[grepl('^M_(JL|JO)_', tips)]
    nd <- tryCatch(do.call(ggtree::MRCA, c(list(tree), as.list(tt))),
                   error = function(e) NA)
    if (length(nd) == 1 && !is.na(nd)) {
      xy <- p$data[p$data$node == nd, ]
      if (nrow(xy)) p <- p + annotate('label', x = xy$x[1] * 0.97, y = xy$y[1],
                                      label = '13c cluster', size = 2.0, color = '#c1272d',
                                      fill = 'white', alpha = 0.9, label.size = 0,
                                      label.padding = grid::unit(0.1, 'lines'))
    }
  }
  p
}

# ---------- dumbbell helper -------------------------------------------------
dumbbell <- function(df, conds, cols, title) {
  # df: group, then one row per condition in long form: cond, age, lo, hi
  df$group <- factor(df$group, levels = rev(unique(df$group)))
  df$cond  <- factor(df$cond, levels = conds)
  # connector: min to max age per group
  rng <- do.call(rbind, lapply(split(df, df$group), function(d)
    data.frame(group = as.character(d$group[1]),
               lo = min(d$lo, na.rm = TRUE), hi = max(d$hi, na.rm = TRUE))))
  rng$group <- factor(rng$group, levels = levels(df$group))
  ggplot() +
    geom_segment(data = rng, aes(x = lo, xend = hi, y = group, yend = group),
                 color = 'grey60', linewidth = 0.5) +
    geom_errorbarh(data = df, aes(y = group, xmin = lo, xmax = hi, color = cond),
                   height = 0.25, position = position_dodge(0.55), linewidth = 0.4) +
    geom_point(data = df, aes(x = age, y = group, color = cond), size = 1.6,
               position = position_dodge(0.55)) +
    scale_color_manual(values = setNames(cols, conds), name = NULL) +
    labs(x = 'root / group MRCA age (yr BP)', y = NULL, title = title) +
    theme_v2(7) + theme(legend.position = 'top', legend.text = element_text(size = 7),
                        axis.text.y = element_text(family = 'FangSong', size = 6.5))
}

# ---------- Fig S2: free vs fixed -------------------------------------------
p_ff <- compact_tree(file.path(R3, 'tree_2000_tdx_free.txt'),
                     'free topology (BEAST.X, root 373 CE)', show_legend = TRUE)
p_fx <- compact_tree(file.path(R3, 'tree_2000_tdx_fixrp2.txt'),
                     'fixed parsimony topology (root 647 BCE)')
g <- read.delim(file.path(R3, 'cross_engine_groups_3tree.tsv'), check.names = FALSE)
names(g)[1] <- 'group'
g <- g[g$group != '' & !is.na(g$group) & !is.na(parse_age(g$beastx_free)$age), ]
db <- rbind(
  cbind(group = g$group, cond = 'free topology',
        parse_age(g$beastx_free)),
  cbind(group = g$group, cond = 'fixed parsimony topology',
        parse_age(g$beastx_par)))
p_db <- dumbbell(db, c('free topology', 'fixed parsimony topology'),
                 c('#d95f02', '#7570b3'),
                 'free vs fixed: fixing the topology raises the root and forces group structure')
p_s2 <- (p_ff | p_fx) / p_db +
  patchwork::plot_layout(heights = c(1.5, 1.15))
save_v2(p_s2, 's1_free_vs_fixed', 8.6, 7.6)

# ---------- Fig S3: tip-date attribution ------------------------------------
nd <- read.delim(file.path(R3, 'mcmctree_group_ages_ndsens.tsv'), check.names = FALSE)
names(nd) <- c('group', 'n', 'both', 'oc', 'rb')
nd <- nd[nd$group != '' & !is.na(nd$group) & !is.na(parse_age(nd$both)$age), ]
root <- data.frame(group = 'root', n = '', both = '1787[1787,1787]', oc = '1537[1537,1537]',
                   rb = '1661[1661,1661]')   # root points, HPD not tabulated per condition
nd2 <- rbind(root, nd)
db3 <- rbind(
  cbind(group = nd2$group, cond = 'both dates', parse_age(nd2$both)),
  cbind(group = nd2$group, cond = 'OC only',    parse_age(nd2$oc)),
  cbind(group = nd2$group, cond = 'RB only',    parse_age(nd2$rb)))
p_db3 <- dumbbell(db3, c('both dates', 'OC only', 'RB only'),
                  c('#1b9e77', '#d95f02', '#7570b3'),
                  'tip-date attribution: the OC date carries the root; removing RB inflates the 13c cluster')
p_d1 <- compact_tree(file.path(R3, 'tree_2000_mcc_nd_full.txt'), 'both dates (root 212 CE)')
p_d2 <- compact_tree(file.path(R3, 'tree_2000_mcc_nd_oc.txt'),   'OC only (root 463 CE)')
p_d3 <- compact_tree(file.path(R3, 'tree_2000_mcc_nd_rb.txt'),   'RB only (root 339 CE)')
p_s3 <- p_db3 / (p_d1 | p_d2 | p_d3) + patchwork::plot_layout(heights = c(1, 1.35))
save_v2(p_s3, 's1_dates', 8.6, 7.6)
cat('S1 v2 composites done\n')
