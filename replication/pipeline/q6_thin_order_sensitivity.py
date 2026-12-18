# -*- coding: utf-8 -*-
"""Q6: TC greedy thinning -- order sensitivity + dropped-column list.
Reproduces u2_transform.thin() (drop-from-worst-pair greedy, |r|>0.7) on the
TB matrix under 5 scan orders (original ascending, reverse, 3 random perms);
reports kept-set overlap and writes the dropped-column list with rhyme-category
names where the value signature matches the source matrix uniquely.
Paths use <WORK> (matrix working dir) and <ARCHIVE> (source matrix CSV).
"""
import csv, os, sys
import numpy as np

BASE = r'<WORK>\tipdate'
TB = os.path.join(BASE, 'midC_TBrank_ZGY_td.aln')
RAW = os.path.join(BASE, 'midC_continuous_ZGY_notscaled_td.aln')
CSV = r'<ARCHIVE>\midC_平土军+客家_na_zgy.csv'
OUT = '.'

def read_aln(p):
    ls = open(p, encoding='utf-8', errors='replace').read().splitlines()
    hd = ls[0].split(); n, m = int(hd[0]), int(hd[1])
    names, rows = [], []
    for l in ls[1:]:
        if not l.strip(): continue
        parts = l.split(); names.append(parts[0]); rows.append([float(v) for v in parts[1:]])
    return names, np.array(rows), n, m

names, TBm, n, m = read_aln(TB)
C = np.abs(np.corrcoef(TBm.T))
np.fill_diagonal(C, 0.0)

def greedy(order, thr=0.7):
    keep = list(range(m)); dropped = []
    while True:
        worst, wv = None, thr
        for a in range(len(order)):
            i = order[a]
            if i not in keep: continue
            for b in range(a + 1, len(order)):
                j = order[b]
                if j not in keep: continue
                if C[i, j] > wv: worst, wv = (i, j), C[i, j]
        if worst is None: break
        i, j = worst
        mi = sum(C[i, k] for k in keep if k != i)
        mj = sum(C[j, k] for k in keep if k != j)
        bad = i if mi >= mj else j
        keep.remove(bad); dropped.append(bad)
    return keep, dropped

variants = {'orig(asc)': list(range(m)), 'desc': list(range(m - 1, -1, -1))}
for s in (11, 22, 33):
    r = np.random.default_rng(s); p = list(range(m)); r.shuffle(p)
    variants[f'perm{s}'] = p
res = {k: greedy(v) for k, v in variants.items()}
base_keep = set(res['orig(asc)'][0])
for k, (keep, dropped) in res.items():
    ks = set(keep)
    print(f'{k}: kept={len(ks)} overlap_with_orig={len(ks & base_keep)} '
          f'Jaccard={len(ks & base_keep)/len(ks | base_keep):.3f}')

# name mapping: raw aln column -> CSV column by value-multiset containment
_, RAWm, _, _ = read_aln(RAW)
rd = [l for l in open(CSV, encoding='utf-8-sig').read().splitlines() if l.strip()]
hdr = next(csv.reader([rd[0]]))
csv_rows = list(csv.reader(rd[1:]))
csv_mat = {}
for ci, cname in enumerate(hdr[1:], start=1):
    vals = []
    for r in csv_rows:
        v = r[ci].strip() if ci < len(r) else ''
        if v not in ('', 'NA', 'nan'):
            try: vals.append(round(float(v), 6))
            except ValueError: pass
    csv_mat[cname] = vals

from collections import Counter
raw_d = RAWm[:264]
colname, used = {}, set()
for j in range(m):
    target = sorted(round(v, 6) for v in raw_d[:, j])
    best, bs, b2 = None, -1.0, -1.0
    for cname, vals in csv_mat.items():
        if cname in used: continue
        sv = sorted(vals)
        if len(sv) < len(target): continue
        ct, cv = Counter(target), Counter(sv)
        inter = sum((ct & cv).values()); union = sum((ct | cv).values())
        sc = max(inter / len(target), inter / union)
        if sc > bs: best, bs = cname, sc
        elif sc > b2: b2 = sc
    if best and bs > 0.9 and bs - b2 >= 0.02:
        colname[j] = best; used.add(best)

keep0, dropped0 = res['orig(asc)']
with open(os.path.join(OUT, 'q6_dropped_columns.csv'), 'w', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['aln_col_index', 'rhyme_category', 'in_all_variants'])
    for j in sorted(dropped0):
        w.writerow([j + 1, colname.get(j, '?'), all(j in res[k][1] for k in res)])
print('dropped list written; n_dropped =', len(dropped0))
