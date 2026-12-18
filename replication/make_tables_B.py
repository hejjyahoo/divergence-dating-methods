# -*- coding: utf-8 -*-
"""make_tables_B.py — generate LaTeX tables for Paper B from ./data/*.tsv.
Writes ./tables/tab_groupages.tex, tab_coding.tex, tab_support.tex, tab_recipes.tex
(the group-age, recipe, coding-ladder and bootstrap-support tables).
Self-contained: stdlib only. Run from the paperB directory:  python make_tables_B.py
All ages in years before 2000 CE (BP)."""
import csv, os, re, statistics

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
TAB  = os.path.join(HERE, 'tables')
os.makedirs(TAB, exist_ok=True)

EN = {'北京官话': 'Beijing Mandarin', '冀鲁/石济': 'Ji-Lu / Shijiazhuang', '胶辽': 'Jiao-Liao',
      '东北': 'Northeastern', '兰银': 'Lan-Yin', '中原官话': 'Central Plains', '西南官话': 'Southwestern',
      '江淮官话': 'Jiang-Huai', '晋语': 'Jin', '徽语': 'Hui', '吴语': 'Wu', '湘语': 'Xiang',
      '客家话': 'Hakka', '赣语': 'Gan', '平话': 'Pinghua', '闽语': 'Min', '粤语': 'Yue'}
ORDER = list(EN.keys())

def read_any(p):
    raw = open(p, 'rb').read()
    return raw.decode('utf-16') if raw[:2] in (b'\xff\xfe', b'\xfe\xff') else raw.decode('utf-8-sig', errors='replace')

def parse_mcct(path, col):
    """mcmctree tsv -> {group: (bp_mean, bp_lo, bp_hi)}; CE years converted via 2000-CE."""
    d = {}
    for ln in read_any(path).splitlines()[1:]:
        c = ln.split('\t')
        if len(c) <= col: continue
        m = re.match(r'^(-?\d+) \[(-?\d+),(-?\d+)\]', c[col].split('/')[0].strip())
        if m: d[c[0].strip()] = (2000 - int(m.group(1)), 2000 - int(m.group(3)), 2000 - int(m.group(2)))
    return d

def avg(a, b):
    return {g: (round((a[g][0] + b[g][0]) / 2), min(a[g][1], b[g][1]), max(a[g][2], b[g][2]))
            for g in a if g in b}

def parse_beast(path):
    d = {}
    for ln in read_any(path).splitlines()[1:]:
        c = ln.split('\t')
        if len(c) < 6: continue
        m = re.match(r'^\[(-?\d+),(-?\d+)\]', c[5].strip())
        if m: d[c[0].strip()] = (int(float(c[3])), int(m.group(1)), int(m.group(2)))
    return d

def cell(v):
    return '%d [%d, %d]' % v if v else '--'

def w(name, body):
    with open(os.path.join(TAB, name), 'w', encoding='utf-8') as f:
        f.write(body)
    print('wrote tables/' + name)

# ---------------- Table: group MRCA ages across recipes ----------------------
n4  = parse_mcct(os.path.join(DATA, 'group_ages_n4.tsv'), 2)
raw = avg(parse_mcct(os.path.join(DATA, 'group_ages_raw.tsv'), 2), parse_mcct(os.path.join(DATA, 'group_ages_raw.tsv'), 3))
tb  = avg(parse_mcct(os.path.join(DATA, 'group_ages_TF.tsv'), 2), parse_mcct(os.path.join(DATA, 'group_ages_TF.tsv'), 3))
tc  = avg(parse_mcct(os.path.join(DATA, 'group_ages_TF.tsv'), 4), parse_mcct(os.path.join(DATA, 'group_ages_TF.tsv'), 5))
bxt = parse_beast(os.path.join(DATA, 'tdx_tb_group_ages.tsv'))
bx25 = parse_beast(os.path.join(DATA, 'tdx_fixrp2_25m_group_ages.tsv'))  # 25M n4 ladder arm (r2 revision, reviewer R1)
rows = sorted(ORDER, key=lambda g: -n4[g][0])
lines = [r'% Table 2: group MRCA posterior ages (BP) under mcmctree recipes and BEAST.X TB',
         r'% m5 revision: TA pilot column removed from the main table (pilot chain, 0/265',
         r'% ESS); TA values remain in tab_recipes.',
         r'\begin{table}[t]', r'\centering\small',
         r'\caption{Posterior group MRCA ages (years BP, 95\% HPD) under four mcmctree preprocessing recipes and under BEAST.X multivariate BM on the TB data. Raw/TB/TC are seed-averaged full-length chains (minimum node ESS 305--1297). The BEAST.X column pools two 25M-generation chains (root-height ESS 217 and 80 per chain). The TA pilot chain fails the ESS screen and is excluded here; its values appear in Table~\ref{tab:recipes}.}',
         r'\label{tab:groupages}',
         r'\resizebox{\textwidth}{!}{%',
         r'\begin{tabular}{l r l l l l l}', r'\toprule',
         r'Group & $n$ & \shortstack{mcmctree\\n4 (main)} & \shortstack{mcmctree\\raw} & \shortstack{mcmctree\\TB} & \shortstack{mcmctree\\TC} & \shortstack{BEAST.X\\TB} \\',
         r'\midrule']
# sample sizes read from the n4 tsv (col 2) rather than hardcoded
NPTS = {}
for ln in read_any(os.path.join(DATA, 'group_ages_n4.tsv')).splitlines()[1:]:
    c = ln.split('\t')
    if len(c) > 2 and c[1].strip().isdigit():
        NPTS[c[0].strip()] = c[1].strip()
for g in rows:
    lines.append('%s & %s & %s & %s & %s & %s & %s \\\\' %
                 (EN[g], NPTS.get(g, '--'), cell(n4.get(g)), cell(raw.get(g)),
                  cell(tb.get(g)), cell(tc.get(g)), cell(bxt.get(g))))
lines += [r'\bottomrule', r'\end{tabular}}', r'\end{table}']
w('tab_groupages.tex', '\n'.join(lines) + '\n')

# ---------------- Table: coding ladder (BEAST2) + cross-engine ----------------
lines = [r'% Table 3: coding ladder (same topology, same tip-date anchors)',
         r'\begin{table}[t]', r'\centering\small',
         r'\caption{Coding ladder on the fixed topology with identical OC/RB tip-date anchors: mcmctree continuous (n4), BEAST2 binary and 9-level discretized, and BEAST.X PCA-20 with transferred root prior (25M-generation chains, pooled over two chains). Ages in BP.}',
         r'\label{tab:coding}',
         r'\begin{tabular}{l l l l l}', r'\toprule',
         r'Clade & mcmctree cont.\ (n4) & BEAST2 binary & BEAST2 disc-9 & BEAST.X PCA-20 \\', r'\midrule']
for ln in read_any(os.path.join(DATA, 'disc9_ladder.tsv')).splitlines()[1:]:
    c = ln.split('\t')
    if len(c) < 6: continue
    lab = EN.get(c[0], c[0])
    if c[0] == 'rootHeight':
        lab = r'\textit{Root}'
        # ladder file stores the cont456 summary-tree height (1965); the paper
        # consistently uses the posterior mean over both seeds (1968, mcmc.txt)
        c[1] = '1968[1445,2480]'
        bx = '2648 [2426, 2893]'  # 25M fixrp2 root (root_ages_summary.csv)
    else:
        bx = cell(bx25[c[0].strip()])
    lines.append('%s & %s & %s & %s & %s \\\\' % (lab, c[1].replace('[', ' [').replace(',', ', '),
                 c[2].replace('[', ' [').replace(',', ', '), c[3].replace('[', ' [').replace(',', ', '),
                 bx.replace('[', ' [').replace(',', ', ')))
lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
w('tab_coding.tex', '\n'.join(lines) + '\n')

# ---------------- Table: bootstrap support summary ----------------------------
sup = list(csv.DictReader(open(os.path.join(DATA, 'support_on_TipDate_topology.tsv'), encoding='utf-8'), delimiter='\t'))
par = [int(r['BS_parsimony']) for r in sup if r['BS_parsimony'] not in ('NA', '')]
mle = [int(r['BS_MLE']) for r in sup if r['BS_MLE'] not in ('NA', '')]
npar = [int(r['BS_parsimony']) for r in sup if r['BS_parsimony'] not in ('NA','') and int(r['BS_parsimony']) >= 95]
nmle = [int(r['BS_MLE']) for r in sup if r['BS_MLE'] not in ('NA','') and int(r['BS_MLE']) >= 95]
core = [r for r in sup if r['exact_single_group']]
core_hi = [r for r in core if r['BS_MLE'] not in ('NA','') and int(r['BS_MLE']) >= 95]
lines = [r'% Table 4: bootstrap support on the fixed TipDate topology',
         r'\begin{table}[t]', r'\centering\small',
         r'\caption{Split-based bootstrap support of the fixed TipDate topology (265 internal nodes), computed from 100 parsimony and 100 maximum-likelihood replicate trees recovered from the 2024 searches on 9-bin-discretized n4 data (B=100).}',
         r'\label{tab:support}',
         r'\begin{tabular}{l r r}', r'\toprule',
         r'Statistic & Parsimony BS & MLE BS \\', r'\midrule',
         r'Nodes scored (of 265) & %d & %d \\\\' % (len(par), len(mle)),
         r'Mean support & %.1f & %.1f \\\\' % (statistics.mean(par), statistics.mean(mle)),
         r'Nodes with support $\geq 95$ & %d & %d \\\\' % (len(npar), len(nmle)),
         r'Single-group clades with MLE $\geq 95$ & -- & %d (of %d) \\\\' % (len(core_hi), len(core)),
         r'Group-MRCA / backbone nodes & $\approx 1$ & mostly absent \\',
         r'\bottomrule', r'\end{tabular}', r'\end{table}']
w('tab_support.tex', '\n'.join(lines) + '\n')

# ---------------- Table: preprocessing recipes (curated) ----------------------
lines = [r'% Table 1: preprocessing recipes (curated; see Methods)',
         r'\begin{table}[t]', r'\centering\small',
         r'\caption{The five preprocessing recipes applied to the same $266\times 296$ u2 matrix before tip-dating. Root age: mcmctree posterior mean (raw/TB/TC seed means). Group bands span the per-seed minima and maxima before seed averaging; Table~\ref{tab:groupages} reports seed-averaged point estimates, so band edges differ by up to 2~yr.}',
         r'\label{tab:recipes}',
         r'\begin{tabular}{l p{4.6cm} p{3.2cm} r r}', r'\toprule',
         r'Recipe & Operation & Targets fixed & Root (BP) & Group band (BP) \\', r'\midrule',
         r'raw & native per-column scale, no rescaling & --- (baseline) & 1953 & 284--977 \\',
         r'n4 & per-column affine map to $[0,1]$ (equalizes column spread) & cross-column equalization & 1968 & 329--979 \\',
         r'TA & $\arcsin\sqrt{u2}$, re-scaled to $[0,1]$ & boundedness / variance (failed: skew $0.83\to0.92$) & 1972 & 323--987 (pilot) \\',
         r'TB & per-column normal scores (ranks $\to\Phi^{-1}$), re-scaled & marginal distributions (skew $\to0.14$); destroys metric spacing & 1966 & 308--937 \\',
         r'TC & TB + greedy thinning of $|r|>0.7$ column pairs ($296\to164$) & inter-column correlation ($-45\%$ features) & 1927 & 298--924 \\',
         r'\bottomrule', r'\end{tabular}', r'\end{table}']
w('tab_recipes.tex', '\n'.join(lines) + '\n')

print('all tables written')
