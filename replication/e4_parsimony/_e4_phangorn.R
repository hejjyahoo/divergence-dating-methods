# -*- coding: UTF-8 -*-
# _e4_phangorn.R — E4 parsimony analysis (phangorn) for the Cladistics submission.
# Usage: Rscript --encoding=UTF-8 _e4_phangorn.R <ds> <matrix.tnt> <mcc.tre> <outprefix> <nrand> <group_mode> [nboot=50] [cost_mode=unordered]
#   group_mode: 'suffix' (names end _Group, E4a) or 'prefix' (names start GROUP_, E4b/E4c)
#   cost_mode:  'unordered' (Fitch) or 'ordered' (Sankoff, linear cost |i-j|; use for the 10-level matrix)
suppressMessages({library(phangorn); library(ape); library(treeio)})
read_mcc <- function(f) as.phylo(treeio::read.beast(f))
args <- commandArgs(TRUE)
ds <- args[1]; matf <- args[2]; mccf <- args[3]; outp <- args[4]
nrand <- as.integer(args[5]); gmode <- args[6]
nboot <- if (length(args) >= 7) as.integer(args[7]) else 50
cost_mode <- if (length(args) >= 8) args[8] else 'unordered'  # 'ordered' = Sankoff |i-j|
set.seed(42)

read_tnt <- function(f) {
  ln <- readLines(f)
  di <- grep('^[0-9]+ [0-9]+[[:space:]]*$', ln)[1]
  dd <- as.integer(strsplit(trimws(ln[di]), '[[:space:]]+')[[1]])
  ntax <- dd[1]; nchar <- dd[2]
  names <- character(ntax); seqs <- character(ntax); i <- 0; j <- di + 1
  while (i < ntax && j <= length(ln)) {
    l <- ln[j]; j <- j + 1
    if (!nzchar(trimws(l)) || grepl('^end;', l)) next
    sp <- regmatches(l, regexec('^(\\S+)[[:space:]]+([0-9?]+)$', l))[[1]]
    if (length(sp) == 0) stop(paste('bad matrix line:', substr(l, 1, 40)))
    i <- i + 1; names[i] <- sp[2]; seqs[i] <- sp[3]
  }
  if (i != ntax) stop('incomplete matrix')
  m <- matrix('?', ntax, nchar)
  for (i in seq_len(ntax)) m[i, ] <- strsplit(seqs[i], '')[[1]]
  rownames(m) <- make.unique(names)
  colnames(m) <- paste0('c', seq_len(nchar))
  list(m = m, ntax = ntax, nchar = nchar)
}

d <- read_tnt(matf)
rownames(d$m) <- gsub('/', '-', gsub('\\)', '', gsub('\\(', '-', rownames(d$m))))  # BEAST2 sanitization
lvls <- sort(unique(as.vector(d$m)))
lvls <- lvls[lvls != '?']
dat <- phyDat(d$m, type = 'USER', levels = lvls)
mcc <- read_mcc(mccf)
mcc <- compute.brlen(mcc, method = 'Grafen')  # ensure branch lengths for plotting
# tip reconciliation
miss_mat <- setdiff(rownames(d$m), mcc$tip.label)
miss_mcc <- setdiff(mcc$tip.label, rownames(d$m))
if (length(miss_mat)) stop(paste('matrix tips missing from MCC:', paste(head(miss_mat), collapse = ',')))
if (length(miss_mcc)) mcc <- drop.tip(mcc, miss_mcc)
nt <- d$ntax

group_of <- function(tips) {
  if (gmode == 'suffix') sub('^.*_', '', tips) else sub('_.*$', '', tips)
}

cat('=== E4', ds, ':', nt, 'taxa x', d$nchar, 'characters (', length(lvls), 'states,', cost_mode, ') ===\n')

# ---- MP search: NNI hill-climbing from MCC, NJ, and nrand random starts ----
starts <- list()
starts[[1]] <- multi2di(unroot(read_mcc(mccf)), random = TRUE)
db <- dist.ml(dat)  # ML distances under the fitted model
starts[[2]] <- tryCatch(nj(db),
  error = function(e) tryCatch(njs(db),
    error = function(e2) rtree(nt, tip.label = rownames(d$m), rooted = FALSE)))
if (exists('RAS', where = asNamespace('phangorn'))) {
  for (i in 1:8) starts[[length(starts) + 1]] <- RAS(dat)  # random addition sequences
}
for (i in seq_len(nrand)) starts[[length(starts) + 1]] <- rtree(nt, tip.label = rownames(d$m), rooted = FALSE)

res <- vector('list', length(starts))
costmat <- NULL; K <- length(lvls)
if (cost_mode == 'ordered') {
  lv <- as.integer(lvls)
  costmat <- matrix(as.double(outer(lv, lv, Vectorize(function(a, b) abs(a - b)))), K, K)
}
# per-character Sankoff score on a rooted tree (linear or custom cost)
sankoff_char <- function(po, states, K, costmat) {
  edge <- po$edge; N <- length(po$tip.label)
  S <- vector('list', max(edge))
  for (e in seq_len(nrow(edge))) {
    p <- edge[e, 1]; ch <- edge[e, 2]
    sc <- if (ch <= N) {
      st <- states[ch]
      if (is.na(st)) rep(0, K) else { v <- rep(Inf, K); v[st] <- 0; v }
    } else S[[ch]]
    cc <- apply(costmat + matrix(sc, nrow = K, ncol = K, byrow = TRUE), 1, min)
    S[[p]] <- if (is.null(S[[p]])) cc else S[[p]] + cc
  }
  min(S[[edge[nrow(edge), 1]]])
}
sankoff_total <- function(phy) {
  po <- root(phy, outgroup = phy$tip.label[1], resolve.root = TRUE)
  po <- reorder.phylo(po, 'postorder')
  ord <- match(po$tip.label, rownames(d$m))
  sum(vapply(seq_len(d$nchar), function(i)
    sankoff_char(po, match(d$m[ord, i], lvls), K, costmat), numeric(1)))
}
score_tree <- function(o) if (cost_mode == 'ordered') sankoff_total(o) else parsimony(o, dat)
opt_tree <- function(t, dd) {
  t$edge.length <- as.numeric(t$edge.length)
  if (cost_mode == 'ordered') optim.parsimony(t, dd, method = 'sankoff', cost = costmat)
  else optim.parsimony(t, dd, method = 'fitch')
}
for (i in seq_along(starts)) {
  o <- opt_tree(starts[[i]], dat)
  res[[i]] <- list(tr = o, s = score_tree(o))
  cat(sprintf('  start %2d: score %s\n', i, format(res[[i]]$s)))
}
best <- min(sapply(res, function(x) x$s))
cand <- lapply(res[abs(sapply(res, function(x) x$s) - best) < 1e-9], function(x) x$tr)
# deduplicate topologies
keys <- sapply(cand, function(t) { t$edge.length <- NULL; write.tree(t) })
mpts <- cand[!duplicated(keys)]
cat('best score:', best, ' MPTs collected:', length(mpts), '\n')

# ---- indices on best tree (Farris definitions, per-character steps) ----
bt <- mpts[[1]]
if (cost_mode == 'ordered') {
  po <- root(bt, outgroup = bt$tip.label[1], resolve.root = TRUE)
  po <- reorder.phylo(po, 'postorder')
  ord <- match(po$tip.label, rownames(d$m))
  L_i <- vapply(seq_len(d$nchar), function(i)
    sankoff_char(po, match(d$m[ord, i], lvls), K, costmat), numeric(1))
  # minimum steps for an additive character = observed range; maximum = n_obs - max freq
  m_i <- apply(d$m, 2, function(col) { s <- suppressWarnings(as.integer(col[col != '?']))
    if (length(s) == 0) 0 else max(s) - min(s) })
} else {
  L_i <- sapply(seq_len(d$nchar), function(i) parsimony(bt, dat[, i]))
  m_i <- apply(d$m, 2, function(col) max(0, length(unique(col[col != '?'])) - 1))
}
g_i <- apply(d$m, 2, function(col) { c <- table(col[col != '?']); if (length(c) <= 1) 0 else sum(c) - max(c) })
ci <- sum(m_i) / sum(L_i)
ri <- if (cost_mode == 'ordered') NA_real_ else sum(g_i - L_i) / sum(g_i - m_i)
cat(sprintf('CI = %.4f  RI = %s\n', ci, if (is.na(ri)) 'NA (additive)' else sprintf('%.4f', ri)))

# ---- strict consensus of MPTs ----
cons <- if (length(mpts) > 1) consensus(mpts, count.splits = FALSE, p = 1) else bt
resolved <- cons$Nnode
full <- nt - 2
rf <- RF.dist(cons, unroot(read_mcc(mccf)))
cat(sprintf('strict consensus: %d/%d internal nodes resolved; RF vs MCC = %d\n', resolved, full, rf))

# ---- map MPT clade frequencies onto MCC nodes (keys = tip-name sets) ----
n <- nt
alltips <- mcc$tip.label
canon <- function(s) {   # s: sorted character vector of tip names
  comp <- sort(setdiff(alltips, s))
  if (length(comp) < length(s)) paste(comp, collapse = '|') else paste(s, collapse = '|')
}
splitkeys <- function(t) {
  sp <- prop.part(t)
  vapply(sp, function(x) canon(sort(t$tip.label[x])), character(1))
}
mptkeys <- lapply(mpts, splitkeys)

rows <- list(); k <- 0; vkeys <- character(0); vnodes <- integer(0)
for (v in (n + 1):(2 * n - 2)) {
  tv <- sort(as.integer(Descendants(mcc, v, 'tips')[[1]]))
  if (length(tv) >= n - 1 || length(tv) < 2) next
  kk <- canon(sort(mcc$tip.label[tv]))
  f <- mean(sapply(mptkeys, function(s) kk %in% s))
  k <- k + 1
  vkeys[k] <- kk; vnodes[k] <- v
  gs <- group_of(mcc$tip.label[tv])
  rows[[k]] <- data.frame(node = v, n_tips = length(tv),
                          maj_group = names(sort(table(gs), decreasing = TRUE))[1],
                          maj_frac = max(table(gs)) / length(tv),
                          pars_freq = f, stringsAsFactors = FALSE)
}
sup <- do.call(rbind, rows)

# ---- parsimony bootstrap on the MCC topology (support mapping) ----
boot_freq <- rep(NA_real_, k)
if (nboot > 0) {
  mcc_start <- multi2di(unroot(read_mcc(mccf)), random = TRUE)
  bcount <- integer(k)
  for (b in seq_len(nboot)) {
    idx <- sample.int(d$nchar, d$nchar, replace = TRUE)
    bd <- phyDat(d$m[, idx, drop = FALSE], type = 'USER', levels = lvls)
    ob <- opt_tree(mcc_start, bd)
    bk <- splitkeys(ob)
    bcount <- bcount + sapply(vkeys, function(kk) as.integer(kk %in% bk))
    cat('  bootstrap', b, '/', nboot, '\n')
  }
  boot_freq <- bcount / nboot
}
sup$boot_freq <- boot_freq
write.csv(sup, paste0(outp, '_mcc_support.csv'), row.names = FALSE)
cat('support table:', sum(sup$pars_freq > 0), 'of', nrow(sup), 'MCC clades recovered by parsimony;',
    sum(sup$boot_freq >= 0.5, na.rm = TRUE), 'with bootstrap >= 50%\n')

stats <- data.frame(dataset = ds, ntax = nt, nchar = d$nchar, MP_score = best,
                    n_MPTs = length(mpts), CI = ci, RI = ri,
                    cons_resolved = resolved, cons_full = full, RF_vs_MCC = rf,
                    n_boot = nboot)
write.csv(stats, paste0(outp, '_stats.csv'), row.names = FALSE)

# save MPTs (Newick)
out_con <- file(paste0(outp, '_mpts.nwk'), 'w')
for (t in mpts) write.tree(t, file = out_con, append = TRUE)
close(out_con)
cat('done\n')
