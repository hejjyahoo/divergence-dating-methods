# -*- coding: utf-8 -*-
"""root_hpd_from_mcmc.py — compute root-age point estimates and 95% HPD
(percentile) intervals from mcmctree mcmc.txt files, for data/root_ages_summary.csv.

Root node column: t_n267 (266 tips -> root internal node #267).
Seed convention matches the tables: mean = average of per-chain means,
interval = union of per-chain 2.5/97.5 percentile intervals.

Inputs live in the full replication package (not in this folder):
  TB/TC full-length chains : <project>/tipdate/runs_T/{TB_456F,TB_654F,TC_456F,TC_654F}/mcmc.txt
  n4 main chains           : <project>/tipdate/runs/{cont_456,cont_654}/mcmc.txt
Usage: python root_hpd_from_mcmc.py <project_root>   # prints rows for the CSV
"""
import os, sys

def root_stats(path):
    with open(path) as f:
        hdr = f.readline().split()
        k = hdr.index('t_n267')
        vals = []
        for ln in f:
            c = ln.split()
            if len(c) > k:
                vals.append(float(c[k]))
    vals.sort()
    n = len(vals)
    q = lambda p: vals[min(n - 1, int(round(p * (n - 1))))]
    mean = sum(vals) / n
    return round(100 * mean), round(100 * q(0.025)), round(100 * q(0.975))

def combine(a, b):
    return (round((a[0] + b[0]) / 2), min(a[1], b[1]), max(a[2], b[2]))

if __name__ == '__main__':
    root = sys.argv[1] if len(sys.argv) > 1 else '..'
    T = os.path.join(root, 'tipdate')
    for label, runs in [('TB', ['runs_T/TB_456F', 'runs_T/TB_654F']),
                        ('TC', ['runs_T/TC_456F', 'runs_T/TC_654F']),
                        ('n4 (check)', ['runs/cont_456', 'runs/cont_654'])]:
        stats = [root_stats(os.path.join(T, r, 'mcmc.txt')) for r in runs]
        m, lo, hi = combine(*stats)
        print(f'{label}: per-chain {stats} -> CSV row mean={m}, lo={lo}, hi={hi}')
