# -*- coding: utf-8 -*-
"""tipdate_04_dated.py — TipDate 版 oneinall_04.dated.py + ESS 嵌入。
对每个试次：FigTree.tre(含 [&95%HPD] 与分支长度) + out(FigTree 行含 t_n 标签) + mcmc.txt
→ tree_2000.txt(中文标签 NHX: D=年份 B=HPD年份区间 E=ESS) + FigTree_2000_ybp.tre + ess.tsv
年份映射（TipDate 精确）：year = 2000 - 100*t。
"""
import io, os, re, sys, array, shutil

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

RUNS = r'<WORK>\tipdate\runs_T'
OUT = r'<WORK>\tipdate\plot_T'
CODING = r'<ARCHIVE>\Chinese_dialects_paml+mcmc3r\run_40_outgroup=ZGY\dialect_coding_zyyy_zgy.csv'
PREFIXED = r'<ARCHIVE>\Chinese_dialects_paml+mcmc3r\run_40_outgroup=ZGY\dialect_coding_prefixed+zh_zyyy_zgy.csv'
POP = r'<ARCHIVE>\Chinese_dialects_paml+mcmc3r\run_40_outgroup=ZGY\931_discretized_parsimony-mcctree_80000_clock=2_burnin=20000_nsamples=80000_seed=456_t_origin=1_sampfreq=4\population.csv'
TIMEUNIT, ENDTIME, BURNIN = 100.0, 2000.0, 20000

code2zh, zh2pref = {}, {}
for l in io.open(CODING, encoding='utf-8'):
    it = l.strip().split(',')
    if len(it) == 2: code2zh[it[1]] = it[0]
for l in io.open(PREFIXED, encoding='utf-8'):
    it = l.strip().split(',')
    if len(it) == 2: zh2pref[it[0]] = it[1]

def base_name(nm):
    return re.sub(r'_(2000|601|1324)$', '', re.sub(r'^\d+_', '', nm.strip()))

def zh_label(nm):
    b = base_name(nm)
    if b in code2zh and code2zh[b] in zh2pref:
        return zh2pref[code2zh[b]]
    return nm

def parse_figtree(s):
    pos = [0]
    def skip():
        while pos[0] < len(s) and s[pos[0]] in ' \t\n': pos[0] += 1
    def parse():
        if s[pos[0]] == '(':
            pos[0] += 1; ch = []
            while True:
                ch.append(parse()); skip()
                if s[pos[0]] == ',': pos[0] += 1; skip(); continue
                if s[pos[0]] == ')': pos[0] += 1; break
            skip()
            m = re.match(r'\[\s*&95%HPD=\s*\{\s*([\d.eE+-]+),\s*([\d.eE+-]+)\s*\}\s*\]', s[pos[0]:])
            hpd = None
            if m: hpd = (float(m.group(1)), float(m.group(2))); pos[0] += m.end()
            skip()
            m = re.match(r':\s*([\d.eE+-]+)', s[pos[0]:])
            ln = float(m.group(1)) if m else 0.0
            if m: pos[0] += m.end()
            return {'k': 'n', 'len': ln, 'hpd': hpd, 'ch': ch}
        m = re.match(r"[^,()\[\]:]+", s[pos[0]:]); nm = m.group(0).strip(); pos[0] += m.end()
        skip()
        m = re.match(r':\s*([\d.eE+-]+)', s[pos[0]:])
        ln = float(m.group(1)) if m else 0.0
        if m: pos[0] += m.end()
        return {'k': 'l', 'name': nm, 'len': ln}
    return parse()

def parse_out_figtree(s):
    """out 的 FigTree 行：叶名带 NN_ 前缀，内部节点带 t_n 标签 ') 313'。返回 clade->tn。"""
    pos = [0]
    def parse():
        if s[pos[0]] == '(':
            pos[0] += 1; ch = []
            while True:
                ch.append(parse()); 
                while pos[0] < len(s) and s[pos[0]] in ' \t': pos[0] += 1
                if s[pos[0]] == ',': pos[0] += 1; continue
                if s[pos[0]] == ')':
                    pos[0] += 1
                    m = re.match(r'\s*(\d+)', s[pos[0]:]); lab = m.group(1) if m else None
                    if m: pos[0] += m.end()
                    return frozenset().union(*[c for c in ch]), lab
        m = re.match(r"[^,()\[\]:]+", s[pos[0]:]); nm = base_name(m.group(0)); pos[0] += m.end()
        return frozenset([nm]), None
    clade2tn = {}
    def walk(r):
        cl, lab = r
        if lab: clade2tn[cl] = lab
        if isinstance(r[0], frozenset): pass
        return r
    # recursive walk needed: re-parse collecting
    def skip_ann():
        while pos[0] < len(s) and s[pos[0]] in ' \t': pos[0] += 1
        if pos[0] < len(s) and s[pos[0]] == '[':
            pos[0] = s.index(']', pos[0]) + 1
    def parse_collect():
        if s[pos[0]] == '(':
            pos[0] += 1; ch = []
            while True:
                ch.append(parse_collect())
                while pos[0] < len(s) and s[pos[0]] in ' \t': pos[0] += 1
                if s[pos[0]] == ',': pos[0] += 1
                while pos[0] < len(s) and s[pos[0]] in ' \t': pos[0] += 1
                if s[pos[0]] == ')':
                    pos[0] += 1
                    m = re.match(r'\s*(\d+)', s[pos[0]:]); lab = m.group(1) if m else None
                    if m: pos[0] += m.end()
                    skip_ann()
                    cl = frozenset().union(*[c[0] for c in ch])
                    if lab: clade2tn[cl] = lab
                    return cl, lab
        m = re.match(r"[^,()\[\]:]+", s[pos[0]:]); nm = base_name(m.group(0)); pos[0] += m.end()
        skip_ann()
        return frozenset([nm]), None
    parse_collect()
    return clade2tn

def clades_of(node, out):
    if node['k'] == 'l': return frozenset([base_name(node['name'])])
    s = frozenset()
    for c in node['ch']: s |= clades_of(c, out)
    out.append((node, s))
    return s

def ess_fast(vals, thin=8, maxlag=600):
    v = vals[::thin]
    n = len(v)
    if n < 50: return None
    mean = sum(v)/n
    var = sum((x-mean)**2 for x in v)/n
    if var == 0: return None
    tau = 1.0
    for lag in range(1, min(n//2, maxlag)):
        s = sum((v[i]-mean)*(v[i+lag]-mean) for i in range(n-lag))/(n-lag)/var
        if s <= 0: break
        tau += 2*s
        if tau > n/2: break
    return max(1, round(n/tau*thin))

_args = sys.argv[1:]
_here = (_args == ['--here'])
_runs = [os.path.basename(os.path.dirname(os.path.abspath(sys.argv[0])))] if _here else _args
for run in _runs:
    rd = os.path.join(RUNS, run)
    od = os.path.dirname(os.path.abspath(sys.argv[0])) if _here else os.path.join(OUT, run)
    os.makedirs(od, exist_ok=True)
    ft = io.open(os.path.join(rd, 'FigTree.tre'), encoding='utf-8').read()
    m = re.search(r'UTREE\s+\d+\s*=\s*(.+);', ft, re.S)
    tree = parse_figtree(m.group(1).strip())
    out_txt = io.open(os.path.join(rd, 'out'), encoding='utf-8', errors='replace').read()
    i = out_txt.find('Species tree for FigTree')
    seg = out_txt[i:].splitlines()
    fl = next(l for l in seg[1:6] if '(' in l)
    clade2tn = parse_out_figtree(fl.split(';')[0])
    # ESS from mcmc.txt (cached in ess.tsv from previous runs)
    ess_path = os.path.join(od, 'ess.tsv')
    if os.path.exists(ess_path):
        ess_tn = {}
        for l in io.open(ess_path, encoding='utf-8').read().splitlines()[1:]:
            k, v = l.split('\t')
            ess_tn[k] = int(v) if v not in ('None', '') else None
    else:
        cols = {}
        with io.open(os.path.join(rd, 'mcmc.txt'), encoding='utf-8') as f:
            hdr = f.readline().split()
            idx = {h: j for j, h in enumerate(hdr)}
            series = {h: array.array('d') for h in hdr if h.startswith('t_n')}
            for k, line in enumerate(f):
                if k < BURNIN: continue
                it = line.split()
                for h in series: series[h].append(float(it[idx[h]]))
        ess_tn = {h: ess_fast(v) for h, v in series.items()}
    # out summary: t_n -> (mean_t, hpdlo_t, hpdhi_t, year_mean, year_lo, year_hi)
    summ = {}
    for line in out_txt.splitlines():
        m = re.match(r'\s*(t_n\d+)\s+([\d.]+)\s+\(\s*([\d.,\s-]+?)\s*\)', line)
        if not m: continue
        lo, hi = [float(x) for x in m.group(3).split(',')]
        tm = re.search(r'time:\s+([-\d.]+)\s*\(\s*([-\d.,\s-]+?)\s*\)', line)
        ymean = float(tm.group(1)); ylo, yhi = [float(x) for x in tm.group(2).split(',')]
        summ[m.group(1)] = (float(m.group(2)), lo, hi, ymean, ylo, yhi)
    def tip_age(nm):
        m = re.search(r'_(\d{4})$', nm)
        return (2000 - int(m.group(1)))/100.0 if m else 0.0
    # map FigTree.tre nodes to clades & t_n
    nodes = []
    clades_of(tree, nodes)
    nmap = {}
    for node, cl in nodes:
        tn = clade2tn.get(cl)
        nmap[id(node)] = (tn, ess_tn.get('t_n'+tn) if tn else None)
    viol = [0]
    def setage(node, parent_age):
        if node['k'] == 'l':
            node['age'] = min(tip_age(node['name']), parent_age)
        else:
            tn, ess = nmap[id(node)]
            a = summ['t_n'+tn][0]
            if parent_age is not None and a > parent_age:
                viol[0] += 1
                a = parent_age
            node['age'] = a
            for c in node['ch']: setage(c, node['age'])
    setage(tree, None)
    def emit(node, zh, parent_age):
        if node['k'] == 'l':
            nm = zh_label(node['name']) if zh else node['name']
            return f"{nm}: {parent_age - node['age']:.6f}"
        inner = ','.join(emit(c, zh, node['age']) for c in node['ch'])
        tn, ess = nmap[id(node)]
        _, _, _, ym, ylo, yhi = summ['t_n'+tn]
        b = f"{round(ylo)}x{round(yhi)}"
        e = f' :E="{ess}"' if ess else ''
        ln = parent_age - node['age'] if parent_age is not None else 0.0
        return f"({inner}) [&&NHX:D=\"{round(ym)}\" :B=\"{b}\"{e}]: {ln:.6f}"
    with io.open(os.path.join(od, 'tree_2000.txt'), 'w', encoding='utf-8') as f:
        f.write(emit(tree, True, None) + ';\n')
    with io.open(os.path.join(od, 'FigTree_2000_ybp.tre'), 'w', encoding='utf-8') as f:
        f.write('#NEXUS\nBEGIN TREES;\n\n\tUTREE 1 = ' + emit(tree, False, None) + ';\n\nEND;\n')
    with io.open(os.path.join(od, 'ess.tsv'), 'w', encoding='utf-8') as f:
        f.write('node\tess\n')
        for node, cl in nodes:
            tn, ess = nmap[id(node)]
            if tn: f.write(f't_n{tn}\t{ess}\n')
    shutil.copy(POP, os.path.join(od, 'population.csv'))
    rootage = tree['age']
    print(f"{run}: root t={rootage:.4f} -> {summ['t_n267'][3]:.1f} CE; nodes mapped {len(nmap)}; summ {len(summ)}; ESS ok {sum(1 for v in ess_tn.values() if v)}/{len(ess_tn)}; monotonicity clamps {viol[0]}")
