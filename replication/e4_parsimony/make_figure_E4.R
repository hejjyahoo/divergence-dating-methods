# -*- coding: UTF-8 -*-
# make_figure_E4.R — fig6 redesign (m13): legible panels.
#   Row 1: bootstrap support vs clade size (scatter, one facet per matrix).
#   Row 2: MCC trees with colored tips (no tip labels); red support labels ONLY
#          at the MRCA node of each traditional group (with clade purity).
# Reads e4a_/e4b_/e4c_ mcc_support + stats CSVs produced by _e4_phangorn.R.
# Run from replication/e4_parsimony/:  Rscript --encoding=UTF-8 make_figure_E4.R
suppressMessages({library(ggtree); library(treeio); library(ggplot2); library(ape); library(patchwork)})

pal <- c(Gan = '#1b9e77', Hakka = '#d95f02', Man = '#7570b3', Min = '#e7298a',
         T = '#66a61e', Wu = '#e6ab02', Xiang = '#a6761d', Yue = '#666666',
         GAN = '#1b9e77', HK = '#d95f02', M = '#7570b3', MIN = '#e7298a',
         PT = '#66a61e', WU = '#e6ab02', XG = '#a6761d', YUE = '#666666')
pretty <- c(Gan = 'Gan', Hakka = 'Hakka', Man = 'Mandarin', Min = 'Min', T = 'Pinghua/Tuhua',
            Wu = 'Wu', Xiang = 'Xiang', Yue = 'Yue', GAN = 'Gan', HK = 'Hakka', M = 'Mandarin',
            MIN = 'Min', PT = 'Pinghua/Tuhua', WU = 'Wu', XG = 'Xiang', YUE = 'Yue')

specs <- list(
  list(tag = 'E4a', tre = '../data/e1_MCC.tre',  sup = 'e4a_mcc_support.csv', st = 'e4a_stats.csv', gmode = 'suffix'),
  list(tag = 'E4b', tre = '../data/e3a_MCC.tre', sup = 'e4b_mcc_support.csv', st = 'e4b_stats.csv', gmode = 'prefix'),
  list(tag = 'E4c', tre = '../data/e3b_MCC.tre', sup = 'e4c_mcc_support.csv', st = 'e4c_stats.csv', gmode = 'prefix'))

# ---------- row 1: support vs clade size ----------
sc <- do.call(rbind, lapply(specs, function(s) {
  d <- read.csv(s$sup, stringsAsFactors = FALSE)
  d$dataset <- s$tag
  d$gpct <- 100 * d$boot_freq
  d
}))
sc$dataset <- factor(sc$dataset, levels = c('E4a', 'E4b', 'E4c'))
p_sc <- ggplot(sc, aes(x = n_tips, y = gpct, color = maj_group)) +
  geom_hline(yintercept = 95, linetype = 'dashed', color = 'grey40', linewidth = 0.4) +
  geom_point(size = 1.6, alpha = 0.8) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_y_continuous(limits = c(-3, 103), breaks = c(0, 25, 50, 75, 95, 100)) +
  scale_color_manual(values = pal, guide = 'none') +
  labs(x = 'clade size (tips)', y = 'bootstrap support (%)',
       title = 'Bootstrap support vs clade size on MCC clades',
       subtitle = 'dashed line: 95% convention; colors: majority traditional group of the clade') +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 10, face = 'bold'),
        plot.subtitle = element_text(size = 8))
ggsave('fig6_scatter_support_vs_size.pdf', p_sc, width = 8.6, height = 3.1)

# ---------- row 2: trees annotated only at group MRCA ----------
tree_panel <- function(s) {
  phy <- as.phylo(treeio::read.beast(s$tre))
  tips <- phy$tip.label
  grp <- if (s$gmode == 'suffix') sub('^.*_', '', tips) else sub('_.*$', '', tips)
  sup <- read.csv(s$sup, stringsAsFactors = FALSE)
  st  <- read.csv(s$st, stringsAsFactors = FALSE)
  groups <- sort(unique(grp))
  ann <- do.call(rbind, lapply(groups, function(g) {
    tt <- tips[grp == g]
    if (length(tt) < 2) return(NULL)
    nd <- ape::getMRCA(phy, tt)
    bf <- sup$boot_freq[sup$node == nd]
    nf <- sup$n_tips[sup$node == nd]
    mf <- sup$maj_frac[sup$node == nd]
    isroot <- nd == Ntip(phy) + 1
    data.frame(node = nd,
               lab = sprintf('%s MRCA: %s%s', pretty[[g]],
                             if (isroot) 'root' else if (length(bf)) sprintf('%.0f%%', 100 * bf) else 'n/a',
                             if (length(nf)) sprintf(' (%d tips, purity %.2f)', nf, mf) else ''),
               stringsAsFactors = FALSE)
  }))
  p <- ggtree(phy, size = 0.3, layout = 'rectangular', color = 'grey70') %<+%
    data.frame(label = tips, group = grp, stringsAsFactors = FALSE) +
    geom_tippoint(aes(color = group), size = 1.4) +
    scale_color_manual(values = pal, name = 'group', labels = pretty[unique(grp)],
                       breaks = unique(grp), guide = guide_legend(override.aes = list(size = 2))) +
    theme(legend.position = 'right', legend.text = element_text(size = 10),
          legend.key.size = unit(0.9, 'lines'), legend.title = element_text(size = 11.5))
  # place support labels with white backing and vertical collision avoidance:
  # sort by node y, enforce a minimum gap so labels never overlap each other
  xyd <- merge(data.frame(node = ann$node, lab = ann$lab),
               data.frame(node = p$data$node, x = p$data$x, y = p$data$y), by = 'node')
  xyd <- xyd[order(xyd$y), ]
  gap <- 12
  xyd$yadj <- xyd$y
  if (nrow(xyd) > 1) for (i in 2:nrow(xyd))
    if (xyd$yadj[i] < xyd$yadj[i - 1] + gap) xyd$yadj[i] <- xyd$yadj[i - 1] + gap
  for (i in seq_len(nrow(xyd)))
    p <- p + annotate('label', x = xyd$x[i], y = xyd$yadj[i], label = xyd$lab[i],
                      size = 3.5, hjust = -0.05, vjust = 0.5, color = '#c1272d',
                      fill = 'white', alpha = 0.9, label.size = 0,
                      label.padding = grid::unit(0.12, 'lines'))
  p <- p + labs(title = sprintf('%s: MP = %d steps, CI = %.3f  (red: group-MRCA bootstrap support)',
                                s$tag, st$MP_score, st$CI)) +
    theme(plot.title = element_text(size = 13))
  xmax <- max(ape::node.depth.edgelength(phy))
  p <- p + xlim(NA, xmax * 2.4)
  p
}

p_trees <- tree_panel(specs[[1]]) / tree_panel(specs[[2]]) / tree_panel(specs[[3]]) +
  patchwork::plot_annotation(tag_levels = 'a')
ggsave('fig6_trees_groupannot.pdf', p_trees, width = 9.2, height = 10.6)
cat('fig6 redesign written\n')
