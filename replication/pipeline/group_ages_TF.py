# -*- coding: utf-8 -*-
"""group_ages.py — 从各试次 tree_2000.txt 提取方言群分歧时序。
输出：每群 {样本数, 群内MRCA年[95%], 附着年龄(与最近姐妹系分歧), 姐妹系成分} + 全节点世纪分布。"""
import io, os, re, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

PLOT = r'<WORK>\tipdate\plot_T'
RUNS = ['TB_456F', 'TB_654F', 'TC_456F', 'TC_654F']
GROUPS = ['M_BJ', 'M_JL', 'M_JO', 'M_NE', 'M_LY', 'M_CP', 'M_SW', 'M_JH', 'JIN', 'HUI', 'WU', 'XG', 'HK', 'GAN', 'PT', 'MIN', 'YUE']
GNAME = {'M_BJ': '北京官话', 'M_JL': '冀鲁/石济', 'M_JO': '胶辽', 'M_NE': '东北', 'M_LY': '兰银', 'M_CP': '中原官话', 'M_SW': '西南官话',
         'M_JH': '江淮官话', 'JIN': '晋语', 'HUI': '徽语', 'WU': '吴语', 'XG': '湘语', 'HK': '客家话',
         'GAN': '赣语', 'PT': '平话', 'MIN': '闽语', 'YUE': '粤语'}

def parse_newick(s):
    pos = [0]
    def parse():
        if s[pos[0]] == '(':
            pos[0] += 1; ch = []
            while True:
                ch.append(parse())
                while pos[0] < len(s) and s[pos[0]] in ' \t\n': pos[0] += 1
                if s[pos[0]] == ',': pos[0] += 1; continue
                if s[pos[0]] == ')': pos[0] += 1; break
            m = re.match(r'\s*\[&&NHX:D="(-?\d+)"\s+:B="(-?\d+)x(-?\d+)"[^\]]*\]', s[pos[0]:])
            d, lo, hi = (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else (None, None, None)
            if m: pos[0] += m.end()
            m2 = re.match(r'\s*:\s*[\d.]+', s[pos[0]:])
            if m2: pos[0] += m2.end()
            return {'ch': ch, 'D': d, 'lo': lo, 'hi': hi}
        m = re.match(r"[^,()\[\]:]+", s[pos[0]:])
        if m is None:
            raise ValueError(f"parse fail at {pos[0]}: ...{s[max(0,pos[0]-40):pos[0]+40]!r}")
        nm = m.group(0).strip(); pos[0] += m.end()
        m2 = re.match(r'\s*:\s*[\d.]+', s[pos[0]:])
        if m2: pos[0] += m2.end()
        return {'leaf': nm}
    return parse()

def leaves(n):
    if 'leaf' in n: return [n['leaf']]
    out = []
    for c in n['ch']: out += leaves(c)
    return out

def group_of(tip):
    for g in GROUPS:
        if tip.startswith(g + '_'): return g
    return None

def walk(n, parent=None):
    yield n, parent
    for c in n.get('ch', []): yield from walk(c, n)

def sister_desc(sib):
    gs = sorted({group_of(t) or t for t in leaves(sib)})
    return '/'.join(GNAME.get(g, g if len(g) < 12 else g[:10] + '…') for g in gs[:4]) + ('…' if len(gs) > 4 else '')

results = {}
for run in RUNS:
    p = os.path.join(PLOT, run, 'tree_2000.txt')
    tree = parse_newick(io.open(p, encoding='utf-8').read().strip().rstrip(';'))
    tipcount = {}
    for n, par in walk(tree):
        if 'leaf' in n:
            g = group_of(n['leaf'])
            if g: tipcount[g] = tipcount.get(g, 0) + 1
    rows = {}
    for g in GROUPS:
        tips = [n for n, _ in walk(tree) if 'leaf' in n and group_of(n['leaf']) == g]
        if len(tips) < 2: continue
        # MRCA: smallest node containing all group tips
        gset = set(t['leaf'] for t in tips)
        mrca = None
        for n, par in walk(tree):
            if 'leaf' in n: continue
            ls = set(x for x in leaves(n) if x in gset)
            if ls == gset: mrca = (n, par)
        if not mrca: continue
        n, par = mrca
        sib = ''
        if par:
            sibs = [c for c in par['ch'] if c is not n]
            sib = ' + '.join(sister_desc(s) for s in sibs[:2])
        rows[g] = dict(n=len(tips), D=n['D'], lo=n['lo'], hi=n['hi'],
                       attach=par['D'] if par else None, sib=sib)
    # century histogram of internal node ages
    ages = [n['D'] for n, _ in walk(tree) if 'leaf' not in n and n['D'] is not None]
    hist = {}
    for a in ages:
        c = (a // 100 + 1) * 100 if a > 0 else -100
        hist[c] = hist.get(c, 0) + 1
    results[run] = (rows, hist, tipcount)

hdr = ['群', '样本'] + [f'{r.split("_")[0][:4]}{r.split("_")[-1][:3]} MRCA[95%] / 附着(姐妹)' for r in RUNS]
print('\t'.join(hdr))
for g in GROUPS:
    line = [GNAME[g], str(results[RUNS[0]][2].get(g, 0))]
    for r in RUNS:
        rows = results[r][0]
        if g in rows:
            x = rows[g]
            line.append(f"{x['D']} [{x['lo']},{x['hi']}] / {x['attach']} ({x['sib']})")
        else:
            line.append('-')
    print('\t'.join(line))
print('\n世纪分布（内部节点数）:')
cents = sorted({c for r in RUNS for c in results[r][1]})
print('世纪\t' + '\t'.join(RUNS))
for c in cents:
    print(f"{c if c>0 else '公元前'}\t" + '\t'.join(str(results[r][1].get(c, 0)) for r in RUNS))
print('\n样本数：', results[RUNS[0]][2], ' 合计', sum(results[RUNS[0]][2].values()))
