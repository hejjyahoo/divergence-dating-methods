# -*- coding: UTF-8 -*-
# _compare_mcc.R — structural comparison of MCC trees (one-hot vs u2 controls)
# metrics: tree imbalance (Colless/Sackin), stemness, root bipartition
# composition + posterior, high-posterior deep clades and their group purity
suppressMessages(library(treeio)); suppressMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)

report <- function(file, groups) {
  tr <- treeio::read.beast(file); phy <- tr@phylo
  tips <- phy$tip.label; n <- length(tips)
  grp <- rep('?', n); names(grp) <- tips
  for (g in groups) grp[tips[endsWith(tips, paste0('_', g))]] <- g
  post <- tr@data$posterior; nod <- as.integer(tr@data$node)
  cat('\n=====', file, '=====\n')
  # manual Colless (mean): sum |#tips(left)-#tips(right)| over internal nodes / (n-2)
  ntips <- rep(1L, n + n - 1); ntips[(n + 1):(n + n - 1)] <- 0L
  o <- order(phy$edge[, 1], decreasing = TRUE)
  for (e in o) { p <- phy$edge[e, 1]; c <- phy$edge[e, 2]; ntips[p] <- ntips[p] + ntips[c] }
  cl <- 0
  for (p in (n + 1):(n + n - 1)) {
    ch <- phy$edge[phy$edge[, 1] == p, 2]
    if (length(ch) == 2) cl <- cl + abs(ntips[ch[1]] - ntips[ch[2]])
  }
  # Sackin: sum of tip depths in EDGE COUNTS (comparable across runs)
  depth <- numeric(n + n - 1)
  for (p in (n + 1):(n + n - 1)) {
    ch <- phy$edge[phy$edge[, 1] == p, 2]
    depth[ch] <- depth[p] + 1
  }
  sackin <- sum(depth[1:n])
  stem <- 1 - sum(phy$edge.length[phy$edge[, 2] > n]) / sum(phy$edge.length)
  cat(sprintf('tips=%d  Colless(mean)=%.3f  Sackin=%.0f  stemness=%.3f\n',
              n, cl / (n - 2), sackin, stem))
  # root bipartition
  ch <- phy$edge[phy$edge[, 1] == n + 1, 2]
  for (nd in ch) {
    tl <- extract.clade(phy, nd)$tip.label
    tab <- sort(table(grp[tl]), decreasing = TRUE)
    ps <- post[nod == nd]; ps <- if (length(ps) && !is.na(ps[1])) sprintf('%.2f', ps[1]) else '?'
    cat(sprintf('root child: n=%3d P=%s  [%s]\n', length(tl), ps,
                paste(names(tab), tab, sep = ':', collapse = ' ')))
  }
  # deep clades: posterior >= 0.9, size >= 15 -> purity
  cat('deep clades (P>=0.90, size>=15):\n')
  for (nd in (n + 2):(n + n - 1)) {           # internal nodes except root
    ps <- post[nod == nd]
    if (!length(ps) || is.na(ps[1]) || ps[1] < 0.9) next
    tl <- extract.clade(phy, nd)$tip.label
    if (length(tl) < 15 || length(tl) >= n) next
    tab <- sort(table(grp[tl]), decreasing = TRUE)
    purity <- max(tab) / length(tl)
    cat(sprintf('  n=%3d P=%.2f purity=%.2f  [%s]\n', length(tl), ps[1], purity,
                paste(names(tab), tab, sep = ':', collapse = ' ')))
  }
}

report(args[1], c('Gan','Hakka','JH_Man','Min','N_Man','P_T','SW_Man','Wu','Xiang','Yue'))
report(args[2], c('Gan','Hakka','Man','Min','P_T','Wu','Xiang','Yue'))
report(args[3], c('Gan','Hakka','Man','Min','P_T','Wu','Xiang','Yue'))
