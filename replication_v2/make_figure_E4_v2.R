# -*- coding: UTF-8 -*-
# make_figure_E4_v2.R — v2 redesign of fig6: compact scatter row + three FAN
# trees with short red group-MRCA support labels (parsimony support mapped on
# the main tree figure, as required). Outputs figures_v2/.
# Run from paperB/Cladistics_standalone/:
#   Rscript --encoding=UTF-8 replication_v2/make_figure_E4_v2.R
source('replication_v2/figs_v2_common.R')
suppressMessages(library(patchwork))

pretty <- c(Gan = 'Gan', Hakka = 'Hakka', Man = 'Mandarin', Min = 'Min', T = 'Pinghua/Tuhua',
            Wu = 'Wu', Xiang = 'Xiang', Yue = 'Yue', GAN = 'Gan', HK = 'Hakka', M = 'Mandarin',
            MIN = 'Min', PT = 'Pinghua/Tuhua', WU = 'Wu', XG = 'Xiang', YUE = 'Yue')
labname <- pretty                       # short forms for the arc labels
labname['T'] <- 'Tuhua'; labname['PT'] <- 'Tuhua'
specs <- list(
  list(tag = 'E4a', tre = 'replication/data/e1_MCC.tre',  sup = 'replication/e4_parsimony/e4a_mcc_support.csv',
       st = 'replication/e4_parsimony/e4a_stats.csv', gmode = 'suffix'),
  list(tag = 'E4b', tre = 'replication/data/e3a_MCC.tre', sup = 'replication/e4_parsimony/e4b_mcc_support.csv',
       st = 'replication/e4_parsimony/e4b_stats.csv', gmode = 'prefix'),
  list(tag = 'E4c', tre = 'replication/data/e3b_MCC.tre', sup = 'replication/e4_parsimony/e4c_mcc_support.csv',
       st = 'replication/e4_parsimony/e4c_stats.csv', gmode = 'prefix'))

# ---------- row 1: support vs clade size (compressed) ----------
sc <- do.call(rbind, lapply(specs, function(s) {
  d <- read.csv(s$sup, stringsAsFactors = FALSE); d$dataset <- s$tag; d$gpct <- 100 * d$boot_freq; d
}))
sc$dataset <- factor(sc$dataset, levels = c('E4a', 'E4b', 'E4c'))
p_sc <- ggplot(sc, aes(x = n_tips, y = gpct, color = maj_group)) +
  geom_hline(yintercept = 95, linetype = 'dashed', color = 'grey40', linewidth = 0.4) +
  geom_point(size = 1.4, alpha = 0.8) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_y_continuous(limits = c(-3, 103), breaks = c(0, 25, 50, 75, 95, 100)) +
  scale_color_manual(values = pal_en, guide = 'none') +
  labs(x = 'clade size (tips)', y = 'bootstrap support (%)',
       title = 'Bootstrap support vs clade size on MCC clades',
       subtitle = 'dashed line: 95% convention; colors: majority traditional group of the clade') +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 9, face = 'bold'),
        plot.subtitle = element_text(size = 7.5))

# ---------- row 2: three fans with short red support labels ----------
fan_panel <- function(s) {
  phy  <- as.phylo(treeio::read.beast(s$tre))
  tips <- phy$tip.label
  grp  <- if (s$gmode == 'suffix') grp_of_tips_suffix(tips) else grp_of_tips_prefix(tips)
  sup  <- read.csv(s$sup, stringsAsFactors = FALSE)
  st   <- read.csv(s$st, stringsAsFactors = FALSE)
  p <- ggtree(phy, layout = 'fan', open.angle = 15, size = 0.25, color = 'grey75') %<+%
    data.frame(label = tips, group = unname(grp), stringsAsFactors = FALSE) +
    geom_tippoint(aes(color = group), size = 0.7) +
    scale_color_manual(values = pal_en, name = 'group', labels = pretty[unique(grp)],
                       breaks = unique(grp), guide = guide_legend(override.aes = list(size = 1.6))) +
    theme(legend.position = c(0.5, 0.5), legend.justification = 'center',
          legend.text = element_text(size = 5), legend.title = element_text(size = 5.5),
          legend.key.size = unit(0.45, 'lines'),
          legend.background = element_rect(fill = alpha('white', 0.85), color = NA),
          plot.title = element_text(size = 7, hjust = 0.5)) +
    labs(title = sprintf('%s: MP = %d, CI = %.3f', s$tag, st$MP_score, st$CI))
  i <- 0
  caps <- character(0)
  # groups whose MRCA sits at nearly the same fan angle as a neighbour: their
  # arc stays on the tree at the shared radius, the text moves to the caption
  cap_ovr <- list(E4a = c('Gan', 'Man'), E4b = 'M', E4c = 'M')
  rd <- max(p$data$x, na.rm = TRUE)
  for (g in sort(unique(grp))) {
    i <- i + 1
    tt <- tips[grp == g]
    if (length(tt) < 2) next
    nd <- ape::getMRCA(phy, tt)
    if (nd == Ntip(phy) + 1) next          # root: no arc label
    bf <- sup$boot_freq[sup$node == nd]
    nf <- sup$n_tips[sup$node == nd]
    # short label: support only (clade sizes are on the scatter row above)
    lab <- sprintf('%s %.0f%%', labname[[g]], if (length(bf)) 100 * bf else NA)
    if (g %in% cap_ovr[[s$tag]]) {         # arc only, text in caption
      caps <- c(caps, lab)
      p <- p + geom_cladelab(node = nd, label = '', angle = 'auto', align = TRUE,
                             offset = 0.06 * rd, fontsize = 2.4, textcolor = '#c1272d',
                             barcolor = '#c1272d', barsize = 0.4)
      next
    }
    p <- clade_label(p, nd, lab, '#c1272d', off = 0.22, fsize = 2.4)
  }
  # proportional anchors: identical relative range in every panel -> the three
  # fans share one size and no label is clipped or reaches the title
  p <- fan_anchor(p)
  if (length(caps))
    p <- p + labs(caption = paste('Arc without label:', paste(caps, collapse = '; ')))
  p
}
p_trees <- fan_panel(specs[[1]]) | fan_panel(specs[[2]]) | fan_panel(specs[[3]])
p6 <- p_sc / p_trees + patchwork::plot_layout(heights = c(1, 2.4))
save_v2(p6, 'fig6_e4_v2', 8.6, 5.8)
cat('fig6 v2 done\n')
