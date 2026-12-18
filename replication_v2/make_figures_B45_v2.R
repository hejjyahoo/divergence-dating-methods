# -*- coding: UTF-8 -*-
# make_figures_B45_v2.R — v2 redesign of fig4/fig5: compact FAN layouts with
# group-coloured tips, leader-line clade labels, no per-tip labels (fixes the
# label-overlap and page-pressure problems). Outputs figures_v2/.
# Run from paperB/Cladistics_standalone/:
#   Rscript --encoding=UTF-8 replication_v2/make_figures_B45_v2.R
source('replication_v2/figs_v2_common.R')
suppressMessages(library(patchwork))

fan_tree <- function(tre, gmode, targets, pal, title, subtitle, fsize = 2.0,
                     capnote = 'MRCA = root (scattered):') {
  tr   <- treeio::read.beast(tre)
  phy  <- tr@phylo
  tips <- phy$tip.label
  grp  <- if (gmode == 'suffix') grp_of_tips_suffix(tips) else grp_of_tips_prefix(tips)
  post <- tr@data$posterior; nod <- as.integer(tr@data$node)
  p <- ggtree(phy, layout = 'fan', open.angle = 15, size = 0.3,
              color = 'grey70') %<+%
    data.frame(label = tips, group = unname(grp), stringsAsFactors = FALSE) +
    geom_tippoint(aes(color = group), size = 0.9) +
    scale_color_manual(values = pal, name = 'traditional group',
                       guide = guide_legend(override.aes = list(size = 2))) +
    theme(legend.position = c(0.5, 0.5), legend.justification = 'center',
          legend.text = element_text(size = 6), legend.title = element_text(size = 6.5),
          legend.key.size = unit(0.55, 'lines'),
          legend.background = element_rect(fill = alpha('white', 0.85), color = NA),
          plot.title = element_text(size = 8, hjust = 0.5),
          plot.subtitle = element_text(size = 6.5, hjust = 0.5, color = 'grey30')) +
    labs(title = title, subtitle = subtitle)
  scatter <- character(0)
  rd <- max(p$data$x, na.rm = TRUE)
  i <- 0
  for (tg in targets) {
    i <- i + 1
    off <- if (!is.null(tg$off)) tg$off else 0.22
    # all normal labels share one radius (0.10); labels whose MRCA sits at nearly
    # the same fan angle as a neighbour get a manual far radius (tg$off) so the
    # two texts cannot cross whatever direction their glyphs extend.
    tt <- tips[grp %in% tg$gs]
    nd <- suppressWarnings(ape::getMRCA(phy, tip = tt))
    if (length(nd) == 0 || is.na(nd)) next
    ps <- post[nod == nd]; ps <- if (length(ps) && !is.na(ps[1])) ps[1] else NA
    cl <- ape::extract.clade(phy, nd)
    lab <- sprintf('%s %s', tg$lab, if (is.na(ps)) '?' else sprintf('%.2f', ps))
    if (length(cl$tip.label) >= length(tips) || isTRUE(tg$cap)) { # note in caption
      scatter <- c(scatter, lab)
      if (isTRUE(tg$cap))   # still draw the arc, without the text label
        p <- p + geom_cladelab(node = nd, label = '', angle = 'auto', align = TRUE,
                               offset = 0.06 * rd, fontsize = fsize, textcolor = tg$col,
                               barcolor = tg$col, barsize = 0.4)
      next
    }
    p <- clade_label(p, nd, lab, tg$col, off = off, fsize = fsize,
                     horiz = tg$horiz, bar_off = tg$bar_off)
  }
  # NOTE: no xlim/ylim/coord_* here (they replace ggtree's internal fan
  # transform); fan_anchor() widens the range proportionally instead, keeping
  # every fan at one size across panels and all labels inside the panel.
  p <- fan_anchor(p)
  if (length(scatter))
    p <- p + labs(caption = paste(capnote, paste(scatter, collapse = '; ')))
  p
}

# ---------- fig4: one-hot lexical control (E1) ----------
p4 <- fan_tree('replication/data/e1_MCC.tre', 'suffix',
  list(list(gs = 'Min', lab = 'Min', col = '#e7298a'),
       list(gs = 'Man', lab = 'Mandarin 93-pt clade', col = '#7570b3', cap = TRUE),
       list(gs = 'Xiang', lab = 'Xiang', col = '#a6761d'),
       list(gs = 'Wu', lab = 'Wu', col = '#e6ab02'),
       list(gs = 'Gan', lab = 'Gan', col = '#1b9e77', cap = TRUE),
       list(gs = 'Yue', lab = 'Yue', col = '#666666')),
  pal_en,
  'one-hot lexical control (E1): 270 points x 1018 binary features',
  'BEAST2 MCC; strict-clock substitution units (uncalibrated)', fsize = 2.8,
  capnote = 'Arc without label:')
save_v2(p4, 'fig4_onehot_fan', 6.2, 6.4)

# ---------- fig5: u2 same-engine controls (E3a bin, E3b ordinal) ----------
mk5 <- function(tre, tag) {
  fan_tree(tre, 'suffix',
    list(list(gs = 'Man', lab = 'Man', col = '#7570b3', cap = TRUE),
         list(gs = 'Yue', lab = 'Yue', col = '#666666'),
         list(gs = 'Min', lab = 'Min', col = '#e7298a'),
         list(gs = 'Hakka', lab = 'Hakka', col = '#d95f02'),
         list(gs = 'Gan', lab = 'Gan', col = '#1b9e77'),
         list(gs = 'Xiang', lab = 'Xiang', col = '#a6761d'),
         list(gs = 'Wu', lab = 'Wu', col = '#e6ab02'),
         list(gs = 'P_T', lab = 'Pinghua-Tuhua', col = '#66a61e')),
    pal_en,
    sprintf('u2 control %s: 214 points x 296 columns', tag),
    'BEAST2 MCC; same pipeline as the one-hot control', fsize = 2.3,
    capnote = 'Scattered clades (posterior):')
}
p5 <- mk5('replication/data/e3a_MCC.tre', 'E3a (binarized)') |
      mk5('replication/data/e3b_MCC.tre', 'E3b (10-level ordinal)')
save_v2(p5, 'fig5_u2_fans', 8.6, 4.7)
cat('fig4/fig5 v2 done\n')
