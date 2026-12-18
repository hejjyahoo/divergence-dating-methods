# -*- coding: UTF-8 -*-
# Attach bootstrap support (parsimony & MLE, B=100, from 2024-12-17 runs on 9-bin
# discretized n4 data) to the FIXED TipDate topology (start_td.nwk) used by P11.
# No new tree search needed: bootstrap replicate trees are loaded from .rda files.
suppressMessages({library(ape); library(phangorn)})

BASE  <- '<WORK>'
SRC   <- '<ARCHIVE>/Chinese_dialects_paml+mcmc3r'
EXP   <- file.path(SRC, 'run_40_outgroup=ZGY', 'export_ZGY')

# ---- 1) name map: Chinese -> pinyin code (+ OC/RB) ----
mp <- read.csv(file.path(SRC, 'dialect_coding.csv'), header = FALSE,
               stringsAsFactors = FALSE, fileEncoding = 'UTF-8')
m <- setNames(mp$V2, mp$V1)
m <- c(m, c('\u4e2d\u53e4\u97f3' = 'OC_ZGY', '\u4e2d\u539f\u97f3\u97f5' = 'RB_ZYYY',
            '\u7941\u95e8' = 'HUI_QM'))   # tree tip 祁门 == csv 祁门徽语
enc <- function(x){ Encoding(x) <- 'UTF-8'; x }; names(m) <- enc(names(m)); m <- enc(m)

# bootstrap trees carry Chinese tip labels -> map to pinyin codes
renames <- function(t){ t$tip.label <- m[t$tip.label]; t }

# ---- 2) load bootstrap replicate trees ----
e <- new.env(); load(file.path(BASE, 'parsimony_mle_support_score',
  'screened.ratchet.bs_\u865a\u6784\u5916\u7ec4_ver4_NAed_\u5916\u7ec4=95_1st.rda'), envir = e)
bs.mp <- get('screened.ratchet.bs', envir = e)$trees
e2 <- new.env(); load(file.path(BASE, 'parsimony_mle_support_score',
  'mp.opt.bs_\u865a\u6784\u5916\u7ec4_ver4_NAed_\u5916\u7ec4=95_1st.rda'), envir = e2)
bs.ml <- get('mp.opt.bs', envir = e2)$trees
as.multi <- function(l){ class(l) <- 'multiPhylo'; l }
bs.mp <- as.multi(lapply(bs.mp, renames))
bs.ml <- as.multi(lapply(bs.ml, renames))
cat('bs replicates:', length(bs.mp), '/', length(bs.ml), '\n')
orig.mp <- bs.mp[[1]]$tip.label   # already renamed by renames() at load
bad <- bs.mp[[1]]$tip.label[is.na(bs.mp[[1]]$tip.label)]
if(length(bad)) cat('UNMAPPED TIPS:', paste(bad, collapse=' | '), '\n')

# ---- 3) fixed TipDate topology ----
td <- read.tree(file.path(BASE, 'tipdate', 'runs_T', 'TB_456F', 'start_td.nwk'))
td$tip.label <- sub('_[0-9]+$', '', td$tip.label)
td <- root(td, 'OC_ZGY', resolve.root = TRUE)
cat('tip sets identical:', setequal(td$tip.label, bs.mp[[1]]$tip.label), '\n')

# ---- 4) compare fixed topology vs 2024 ratchet / MLE trees (if present) ----
pf <- list.files(EXP, pattern = 'screened.pratchet.*rda$', full.names = TRUE)[1]
if(!is.na(pf)){
  e3 <- new.env(); load(pf, envir = e3)
  pr <- get(ls(e3)[1], envir = e3)
  pr <- renames(pr); pr <- root(pr, 'OC_ZGY', resolve.root = TRUE)
  cat('start_td == 2024 pratchet tree:', all.equal.phylo(td, pr, use.edge.length=FALSE), '\n')
}

# ---- 5) support on the fixed topology ----
td2 <- reorder(td, 'postorder')
grp <- vapply(strsplit(td2$tip.label, '_'), function(p)
        if(p[1] == 'M') paste(p[1:2], collapse = '_') else p[1], character(1))
N <- length(td2$tip.label); NN <- td2$Nnode
sup.mp <- prop.clades(td2, bs.mp, rooted = FALSE)
sup.ml <- prop.clades(td2, bs.ml, rooted = FALSE)

# tips below each internal node via explicit traversal (numbering-order independent)
tips_of <- vector('list', N + NN)
for(k in (N + 1):(N + NN)) tips_of[[k]] <- unlist(phangorn::Descendants(td2, k, type = 'tips'))
rows <- list()
for(k in (N + 1):(N + NN)){
  ts <- tips_of[[k]]; gs <- unique(grp[ts])
  rows[[length(rows)+1]] <- data.frame(
    node = k - N, n_tips = length(ts), n_groups = length(gs),
    groups = paste(sort(gs), collapse = '+'),
    exact_single_group = ifelse(length(gs) == 1, gs[1], ''),
    BS_parsimony = sup.mp[k - N], BS_MLE = sup.ml[k - N],
    stringsAsFactors = FALSE)
}
out <- do.call(rbind, rows)
out <- out[order(-out$n_tips), ]
write.table(out, file.path(BASE, 'parsimony_mle_support_score',
  'support_on_TipDate_topology.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)

# ---- 6) per-group MRCA node support ----
G <- c('M_BJ','M_JL','M_JO','M_NE','M_LY','M_CP','M_SW','M_JH','JIN','HUI','WU','XG','HK','GAN','PT','MIN','YUE')
lines <- c()
for(g in G){
  idx <- which(grp == g)
  cand <- (N + 1):(N + NN)
  cand <- cand[vapply(cand, function(k) all(idx %in% tips_of[[k]]), logical(1))]
  mr <- cand[which.min(lengths(tips_of[cand]))[1]]   # deepest node containing all group tips
  gs <- unique(grp[tips_of[[mr]]])
  lines <- c(lines, sprintf('%s\t%d tips\tMRCA node %d\tBS_par=%d\tBS_MLE=%d\tclade groups=%s',
    g, length(idx), mr - N, sup.mp[mr - N], sup.ml[mr - N], paste(sort(gs), collapse='+')))
}
cat('--- group MRCA support on fixed topology ---\n'); cat(paste(lines, collapse='\n'), '\n')
cat('written: support_on_TipDate_topology.tsv\n')
