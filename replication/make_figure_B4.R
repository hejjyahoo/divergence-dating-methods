# -*- coding: UTF-8 -*-
# make_figure_B4.R — fig4: TreeAnnotator MCC of the one-hot lexical control run (E1),
# annotated with posterior support at the informative clades. Requires ggtree + treeio.
# Run from paperB/:  Rscript --encoding=UTF-8 make_figure_B4.R
suppressMessages({library(ggtree); library(treeio); library(ggplot2); library(RColorBrewer)})

tr   <- treeio::read.beast('data/e1_MCC.tre')
phy  <- tr@phylo
tips <- phy$tip.label
ntip <- length(tips)
groups <- c('Gan','Hakka','JH_Man','Min','N_Man','P_T','SW_Man','Wu','Xiang','Yue')
grp <- rep('?', length(tips)); names(grp) <- tips
for (g in groups) grp[tips[endsWith(tips, paste0('_', g))]] <- g

post <- tr@data$posterior; nod <- as.integer(tr@data$node)

clade_of <- function(gs) tips[grp %in% gs]
targets <- list(
  Min      = list(gs = 'Min',      lab = 'Min 27/27', dy = 0),
  Mandarin = list(gs = c('N_Man','SW_Man','JH_Man'), lab = 'Mandarin 93-pt clade', dy = 0),
  Xiang    = list(gs = 'Xiang',    lab = 'Xiang clade', dy = 7),
  Wu       = list(gs = 'Wu',       lab = 'Wu clade', dy = -7),
  Gan      = list(gs = 'Gan',      lab = 'Gan clade', dy = -16),
  Yue      = list(gs = 'Yue',      lab = 'Yue MRCA', dy = 0)
)

# unified palette shared with make_figure_B5.R (Dark2; the three Mandarin
# subgroups share the Man color so group colors match across fig4/fig5a/fig5b)
pal <- c(Gan = '#1b9e77', Hakka = '#d95f02', JH_Man = '#7570b3', Min = '#e7298a',
         N_Man = '#7570b3', P_T = '#66a61e', SW_Man = '#7570b3', Wu = '#e6ab02',
         Xiang = '#a6761d', Yue = '#666666')

p <- ggtree(phy, size = 0.35, layout = 'rectangular', color = 'grey60') %<+%
  data.frame(label = tips, group = unname(grp), stringsAsFactors = FALSE)

p <- p + geom_tippoint(aes(color = group), size = 1.1) +
  scale_color_manual(values = pal, name = 'traditional group') +
  theme(legend.position = c(0.02, 0.04), legend.justification = c(0, 0),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.6, 'lines'), legend.title = element_text(size = 8))

for (nm in names(targets)) {
  tt <- clade_of(targets[[nm]]$gs)
  nd <- suppressWarnings(ape::getMRCA(phy, tip = tt))
  if (length(nd) == 0 || is.na(nd)) next
  ps <- post[nod == nd]
  ps <- if (length(ps) && !is.na(ps[1])) ps[1] else NA
  lab <- sprintf('%s (P=%s)', targets[[nm]]$lab,
                 if (is.na(ps)) '?' else sprintf('%.2f', ps))
  col <- if (nm == 'Mandarin') '#7570b3' else pal[[targets[[nm]]$gs[1]]]
  xy <- p$data[p$data$node == nd, ]
  if (nrow(xy) == 0) next
  p <- p + annotate('label', x = xy$branch.length[1], y = xy$y[1] + targets[[nm]]$dy,
                    label = lab, color = col, size = 2.6, hjust = 1.05,
                    fill = 'white', alpha = 0.92, label.size = 0,
                    label.padding = grid::unit(0.12, 'lines'))
}

p <- p +
  annotate('segment', x = 0.70, xend = 0.80, y = -6, yend = -6, size = 0.8) +
  annotate('segment', x = c(0.70, 0.80), xend = c(0.70, 0.80), y = c(-4, -8), yend = c(-4, -8), size = 0.5) +
  annotate('text', x = 0.75, y = -13, label = '0.1 substitutions/site', size = 3) +
  xlim(-0.35, 0.85) + ylim(-16, ntip + 1) +
  labs(title = 'one-hot lexical control: 270 points x 1018 binary features (BEAST2, TreeAnnotator MCC)',
       subtitle = 'root 0.626 [0.540, 0.747] subs/site (uncalibrated); strict-clock substitution units') +
  theme(plot.title = element_text(size = 9), plot.subtitle = element_text(size = 7.5))

ggsave(file.path('figures', 'fig4_onehot_mcc.pdf'), p, width = 8.6, height = 7.6)
ggsave(file.path('figures', 'fig4_onehot_mcc.png'), p, width = 8.6, height = 7.6, dpi = 160)
cat('fig4 written\n')
