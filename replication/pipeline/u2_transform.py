# -*- coding: utf-8 -*-
"""T-route: transform raw u2 matrix (Gini-Simpson, bounded [0,1), zero-inflated,
n-dependent) into BM-compatible continuous traits for mcmctree TipDate.
Three recipes, all rescaled to [0,1] so the tuned rate priors (rgene_gamma 2 360) stay valid:
  TA = arcsin(sqrt(x)) variance-stabilizing, then per-column min-max
  TB = per-column normal scores (rank -> Phi^-1), then min-max  [distribution-free]
  TC = TB + column thinning (greedy drop while max|r|>0.7) for the independent-traits model
Outputs PHYLIP aln files next to the source; report column stats."""
import math, os

BASE = r'<WORK>\tipdate'
SRC = os.path.join(BASE, 'midC_continuous_ZGY_notscaled_td.aln')

def read_aln(p):
    ls = open(p, encoding='utf-8', errors='replace').read().splitlines()
    hd = ls[0].split()
    n, m = int(hd[0]), int(hd[1])
    names, rows = [], []
    for l in ls[1:]:
        if not l.strip(): continue
        parts = l.split()
        names.append(parts[0])
        vals = [float(v) for v in parts[1:]]
        assert len(vals) == m, 'expected sequential format, got %d vals' % len(vals)
        rows.append(vals)
    assert len(names) == n and all(len(r) == m for r in rows), (len(names), len(rows), m)
    return names, rows, n, m

def write_aln(p, names, rows, n, m):
    out = ['%6d%6d  M  0  0' % (n, m)]
    for nm, r in zip(names, rows):
        out.append('%-20s ' % nm + ' '.join('%.9g' % v for v in r))
    open(p, 'w').write('\n'.join(out) + '\n')

def minmax_cols(rows, n, m):
    # rows: n taxa x m cols -> per-column min-max over the n taxa
    cols = list(zip(*rows))
    out = []
    for c in cols:
        lo, hi = min(c), max(c)
        out.append([(v - lo) / (hi - lo) if hi > lo else 0.0 for v in c])
    return list(map(list, zip(*out)))

def arcsine(rows):
    return [[math.asin(math.sqrt(min(max(v, 0.0), 1.0))) for v in r] for r in rows]

def probit(p):  # inverse normal CDF (Acklam rational approximation)
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447766047794474e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137437289e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    if p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    q = p - 0.5; r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)

def normalscores(rows, n, m):
    # per-column rank -> Phi^-1(rank/(N+1)), N = number of taxa
    cols = list(zip(*rows))
    out = []
    for c in cols:
        N = len(c)
        order = sorted(range(N), key=lambda i: c[i])
        ranks = [0.0] * N
        i = 0
        while i < N:  # average ties
            k = i
            while k + 1 < N and c[order[k+1]] == c[order[i]]: k += 1
            avg = (i + k) / 2.0 + 1
            for t in range(i, k + 1): ranks[order[t]] = avg
            i = k + 1
        out.append([probit(r / (N + 1.0)) for r in ranks])
    return list(map(list, zip(*out)))

def corr(c1, c2):
    n = len(c1)
    m1, m2 = sum(c1)/n, sum(c2)/n
    s1 = math.sqrt(sum((v-m1)**2 for v in c1)); s2 = math.sqrt(sum((v-m2)**2 for v in c2))
    if s1 == 0 or s2 == 0: return 0.0
    return sum((a-m1)*(b-m2) for a, b in zip(c1, c2)) / (s1*s2)

def thin(rows, n, m, thr=0.7):
    cols = [list(c) for c in zip(*rows)]
    keep = list(range(m))
    dropped = []
    while True:
        worst, wv = None, thr
        for i in keep:
            for j in keep:
                if i >= j: continue
                r = abs(corr(cols[i], cols[j]))
                if r > wv: worst, wv = (i, j), r
        if worst is None: break
        i, j = worst
        # drop the column with higher mean |r| to others
        mi = sum(abs(corr(cols[i], cols[k])) for k in keep if k != i)
        mj = sum(abs(corr(cols[j], cols[k])) for k in keep if k != j)
        bad = i if mi >= mj else j
        keep.remove(bad); dropped.append(bad)
    return [ [r[j] for j in keep] for r in rows ], keep, dropped

names, rows, n, m = read_aln(SRC)
print('source: %d taxa x %d cols' % (n, m))
zeros = sum(1 for r in rows for v in r if v == 0.0)
print('zeros: %d / %d (%.1f%%)' % (zeros, n*m, 100.0*zeros/(n*m)))

ta = minmax_cols(arcsine(rows), n, m)
write_aln(os.path.join(BASE, 'midC_TArcsin_ZGY_td.aln'), names, ta, n, m)
tb_rows = minmax_cols(normalscores(rows, n, m), n, m)
write_aln(os.path.join(BASE, 'midC_TBrank_ZGY_td.aln'), names, tb_rows, n, m)
tc_rows, keep, dropped = thin(tb_rows, n, m, 0.7)
write_aln(os.path.join(BASE, 'midC_TCrankthin_ZGY_td.aln'), names, tc_rows, n, len(keep))
print('TA/TB: %d cols | TC: kept %d cols, dropped %d (|r|>0.7 greedy)' % (m, len(keep), len(dropped)))

def skew(c):
    n_ = len(c); mu = sum(c)/n_
    s = math.sqrt(sum((v-mu)**2 for v in c)/n_)
    return 0 if s == 0 else sum((v-mu)**3 for v in c)/n_/s**3
raw_c = list(zip(*rows)); ta_c = list(zip(*ta)); tb_c = list(zip(*tb_rows))
print('mean |skew| per col: raw %.2f  TA %.2f  TB %.2f' % (
    sum(abs(skew(list(c))) for c in raw_c)/m,
    sum(abs(skew(list(c))) for c in ta_c)/m,
    sum(abs(skew(list(c))) for c in tb_c)/m))
