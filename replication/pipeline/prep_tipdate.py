# -*- coding: utf-8 -*-
"""Generate tip-dating trial package for run_40 (mcmctree TipDate=1).
Date convention (PAML 4.10.7 GetTipDate, treesub.c):
  - sampling date = trailing digits of taxon name (CE year, positive)
  - time 0 = youngest sample; ages = (young - own)/timeunit
  - every tip needs a positive date; RootAge must be bounded
"""
import re, os, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

SRC = r'<ARCHIVE>\Chinese_dialects_paml+mcmc3r\run_40_outgroup=ZGY'
OUT = r'<WORK>\tipdate'
os.makedirs(OUT, exist_ok=True)

YOUNG = 2000   # modern dialects treated as sampled 2000 CE
DATES = {'OC_ZGY': 601, 'RB_ZYYY': 1324}
UNIT = 100     # timeunit = 100 years

def newname(n):
    return f"{n}_{DATES.get(n, YOUNG)}"

# ---- 1) alignment ----
names = []
with open(os.path.join(SRC, 'midC_continuous_ZGY.aln'), encoding='utf-8', errors='replace') as f:
    lines = f.read().splitlines()
hdr_i = next(i for i, l in enumerate(lines) if l.strip().startswith('266'))
outl = []
for i, l in enumerate(lines):
    if i < hdr_i or i == hdr_i or not l.strip():
        outl.append(l); continue
    t = l.split(None, 1)
    if len(t) < 2: outl.append(l); continue
    nm, rest = t
    names.append(nm)
    outl.append(f"{newname(nm)} {rest}")
open(os.path.join(OUT, 'midC_continuous_ZGY_td.aln'), 'w').write('\n'.join(outl) + '\n')
assert len(names) == 266, len(names)
assert all(re.search(r'[0-9]+$', newname(n)) for n in names)
print('aln written, ntax =', len(names))

# ---- 2) starting trees: topology only, renamed ----
def topo_only(nwk):
    s = re.sub(r'\[[^\]]*\]', '', nwk)          # NHX comments
    s = re.sub(r':[0-9.eE+-]+', '', s)          # branch lengths
    s = re.sub(r'\s+', '', s)
    return s

def rename_tree(nwk):
    for nm in sorted(names, key=len, reverse=True):  # longest first
        nwk = re.sub(re.escape(nm) + r'(?![A-Za-z0-9_])', newname(nm), nwk)
    return nwk

for tag, fn in [('cont', 'parsimony_ZGY_mcctree_prefixed.nwk'),
                ('disc', 'parsimony_ZGY_mcctree_discretized-data_prefixed.nwk')]:
    raw = open(os.path.join(SRC, fn), encoding='utf-8', errors='replace').read()
    lines = [l for l in raw.splitlines() if l.strip()]
    header = lines[0] if re.match(r'^\s*\d+\s+\d+', lines[0]) else None
    tree_src = '\n'.join(lines[1:] if header else lines)
    t = rename_tree(topo_only(tree_src))
    out_txt = (header + '\n' if header else '') + t.strip() + '\n'
    open(os.path.join(OUT, f'start_{tag}_td.nwk'), 'w').write(out_txt)
    missing = [n for n in names if newname(n) not in t]
    print(f'start_{tag}_td.nwk: header={header!r}, tips={t.count(",")+1}, missing={missing}')

# ---- 3) ctls ----
CTL = """      seed = {seed}
    seqfile = midC_continuous_ZGY_td.aln
   treefile = start_{tree}_td.nwk
    outfile = out

    usedata = 1
     ndata = 1
    clock = 2
  TipDate = 1 {unit}
  RootAge = 'B(13.99, 25, 0.01, 0.01)'

    model = 4
    alpha = 0.5
    ncatG = 5
cleandata = 0

 BDparas = 0.056 0.028 0.1 1
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 360 1 1
sigma2_gamma = 1 1 1

    print = 2
   noisy = 3
   burnin = {burnin}
 sampfreq = {sampfreq}
  nsample = {nsample}
"""
open(os.path.join(OUT, 'mcmctree_td_smoke.ctl'), 'w').write(
    CTL.format(seed=456, tree='cont', unit=UNIT, burnin=500, sampfreq=1, nsample=2000))
open(os.path.join(OUT, 'mcmctree_td_full.ctl'), 'w').write(
    CTL.format(seed=456, tree='cont', unit=UNIT, burnin=20000, sampfreq=4, nsample=80000))
print('ctls written. OC age =', (YOUNG-601)/UNIT, 'units; RB age =', (YOUNG-1324)/UNIT, 'units')
