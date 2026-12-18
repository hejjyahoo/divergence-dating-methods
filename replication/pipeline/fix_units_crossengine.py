# -*- coding: utf-8 -*-
"""fix_units_crossengine.py — 单位修正：跨引擎表中 mcmctree 列原为 CE 年（tree_2000.txt 的 D），
统一换算为 BP（BP = 2000 − CE），并重算所有 Δ 列（Δ = BEAST − mcmctree_BP）。"""
import io, re

BEAST = r'<WORK>\beast'

def ce2bp(s):
    """'1671[1553,1751]' -> '329[249,447]'; '1671' -> '329'"""
    m = re.match(r'^(-?\d+)(?:\[(-?\d+),(-?\d+)\])?$', s.strip())
    if not m: return s
    mean = 2000 - int(m.group(1))
    if m.group(2):
        return '%d[%d,%d]' % (mean, 2000 - int(m.group(3)), 2000 - int(m.group(2)))
    return str(mean)

def mean_of(s):
    m = re.match(r'^(-?\d+)', s.strip())
    return int(m.group(1)) if m else None

# ---- three_way_group_ages.tsv ----
p = BEAST + r'\three_way_group_ages.tsv'
rows = io.open(p, encoding='utf-8').read().splitlines()
hdr = rows[0].split('\t')
out = ['群\tmcmctree_cont456_BP\tBEAST2_binary_fix\tBEASTX_fix_无根先验\tBEASTX_fix_根先验\tΔ_根先验\tBEASTX_PCA20_free\tΔ_free']
for r in rows[1:]:
    c = r.split('\t')
    if c[0] == 'rootHeight' or len(c) < 8:
        out.append(r); continue
    mcmc = ce2bp(c[1])
    d_root = mean_of(c[4]) - mean_of(mcmc)
    d_free = mean_of(c[6]) - mean_of(mcmc)
    out.append('\t'.join([c[0], mcmc, c[2], c[3], c[4], '%+d' % d_root, c[6], '%+d' % d_free]))
io.open(p, 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('three_way fixed')

# ---- disc9_ladder.tsv ----
p = BEAST + r'\disc9_ladder.tsv'
rows = io.open(p, encoding='utf-8').read().splitlines()
out = ['群\tmcmctree_cont456_BP\tBEAST2_二值\tBEAST2_disc9\tΔ_disc9\tBEASTX_PCA20_根先验']
for r in rows[1:]:
    c = r.split('\t')
    if c[0] == 'rootHeight' or len(c) < 6:
        out.append(r); continue
    mcmc = ce2bp(c[1])
    d = mean_of(c[3]) - mean_of(mcmc)
    out.append('\t'.join([c[0], mcmc, c[2], c[3], '%+d' % d, c[5]]))
io.open(p, 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('disc9_ladder fixed')
