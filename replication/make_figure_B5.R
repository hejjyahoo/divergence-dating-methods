# -*- coding: UTF-8 -*-
# make_figure_B5.R — fig5: TreeAnnotator MCC of the u2 continuous-value control runs
# (E3a binarized / E3b 10-level quantile), same style as fig4 for direct comparison.
# Run from paperB/:  Rscript --encoding=UTF-8 make_figure_B5.R <trees.nexus> <outbase> [groups]
suppressMessages({library(ggtree); library(treeio); library(ggplot2); library(RColorBrewer)})

args <- commandArgs(trailingOnly = TRUE)
infile  <- args[1]                       # TreeAnnotator MCC (BEAST nexus)
outbase <- args[2]                       # e.g. fig5a_u2_bin_mcc
groups  <- c('Gan','Hakka','Man','Min','P_T','Wu','Xiang','Yue')

tr   <- treeio::read.beast(infile)
phy  <- tr@phylo
tips <- phy$tip.label
ntip <- length(tips)
grp <- rep('?', length(tips)); names(grp) <- tips
for (g in groups) grp[tips[endsWith(tips, paste0('_', g))]] <- g

post <- tr@data$posterior; nod <- as.integer(tr@data$node)

clade_of <- function(gs) tips[grp %in% gs]
targets <- list(
  Man = list(gs = 'Man', lab = sprintf('Man %d', sum(grp == 'Man')), dy = -14),
  Yue = list(gs = 'Yue', lab = sprintf('Yue %d', sum(grp == 'Yue')), dy = 0),
  Min = list(gs = 'Min', lab = sprintf('Min %d', sum(grp == 'Min')), dy = 0),
  Hakka = list(gs = 'Hakka', lab = sprintf('Hakka %d', sum(grp == 'Hakka')), dy = 10),
  Gan = list(gs = 'Gan', lab = sprintf('Gan %d', sum(grp == 'Gan')), dy = 20),
  Xiang = list(gs = 'Xiang', lab = sprintf('Xiang %d', sum(grp == 'Xiang')), dy = 0),
  Wu  = list(gs = 'Wu',  lab = sprintf('Wu %d', sum(grp == 'Wu')), dy = -10),
  P_T = list(gs = 'P_T', lab = sprintf('Pinghua-Tuhua %d', sum(grp == 'P_T')), dy = -20)
)

# unified palette shared with make_figure_B4.R (Dark2; identical group colors
# across fig4/fig5a/fig5b)
pal <- c(Gan = '#1b9e77', Hakka = '#d95f02', Man = '#7570b3', Min = '#e7298a',
         P_T = '#66a61e', Wu = '#e6ab02', Xiang = '#a6761d', Yue = '#666666')
root_pal <- list()

p <- ggtree(phy, size = 0.35, layout = 'rectangular', color = 'grey60') %<+%
  data.frame(label = tips, group = unname(grp), stringsAsFactors = FALSE)

p <- p + geom_tippoint(aes(color = group), size = 1.5) +
  scale_color_manual(values = pal, name = 'traditional group') +
  theme(legend.position = c(0.02, 0.04), legend.justification = c(0, 0),
        legend.text = element_text(size = 11),
        legend.key.size = unit(0.9, 'lines'), legend.title = element_text(size = 13))

root_lab <- list()
for (nm in names(targets)) {
  tt <- clade_of(targets[[nm]]$gs)
  nd <- suppressWarnings(ape::getMRCA(phy, tip = tt))
  if (length(nd) == 0 || is.na(nd)) next
  ps <- post[nod == nd]
  ps <- if (length(ps) && !is.na(ps[1])) ps[1] else NA
  cl <- ape::extract.clade(phy, nd)
  if (length(cl$tip.label) >= ntip) {          # group MRCA is the root: scatter label
    root_lab[[length(root_lab) + 1]] <- sprintf('%s: MRCA = root (scattered)', targets[[nm]]$lab)
    root_pal[[length(root_pal) + 1]] <- pal[[nm]]
    next
  }
  lab <- sprintf('%s: MRCA clade %d tips (P=%s)', targets[[nm]]$lab,
                 length(cl$tip.label), if (is.na(ps)) '?' else sprintf('%.2f', ps))
  xy <- p$data[p$data$node == nd, ]
  if (nrow(xy) == 0) next
  p <- p + annotate('label', x = xy$x[1], y = xy$y[1] + targets[[nm]]$dy,
                    label = lab, color = pal[[nm]], size = 4.2, hjust = 1.05,
                    fill = 'white', alpha = 0.92, label.size = 0,
                    label.padding = grid::unit(0.12, 'lines'))
}

maxx <- max(p$data$x, na.rm = TRUE)     # root-to-tip depth, not max branch length
for (k in seq_along(root_lab)) {        # stack scatter labels in left margin
  p <- p + annotate('text', x = -0.90 * maxx, y = ntip * 0.62 + (k - 1) * 20,
                    label = root_lab[[k]], color = root_pal[[k]], size = 4.2, hjust = 0)
}
sb   <- maxx / 6                       # adaptive scale bar length
p <- p +
  annotate('segment', x = maxx * 0.80, xend = maxx * 0.80 + sb, y = -6, yend = -6, size = 0.8) +
  annotate('segment', x = c(maxx * 0.80, maxx * 0.80 + sb), xend = c(maxx * 0.80, maxx * 0.80 + sb),
           y = c(-4, -8), yend = c(-4, -8), size = 0.5) +
  annotate('text', x = maxx * 0.80 + sb / 2, y = -13,
           label = sprintf('%g substitutions/site', signif(sb, 2)), size = 4.8) +
  xlim(-0.95 * maxx, maxx * 1.12) + ylim(-16, ntip + 1) +
  labs(title = sprintf('u2 control (%s): %d points x 296 columns (BEAST2, TreeAnnotator MCC)',
                       outbase, ntip),
       subtitle = 'strict-clock substitution units (uncalibrated); same pipeline as the one-hot control') +
  theme(plot.title = element_text(size = 14.5), plot.subtitle = element_text(size = 12))

ggsave(file.path('figures', paste0(outbase, '.pdf')), p, width = 8.6, height = 7.6)
ggsave(file.path('figures', paste0(outbase, '.png')), p, width = 8.6, height = 7.6, dpi = 160)
cat(outbase, 'written\n')
