# -*- coding: utf-8 -*-
"""_m5_ess.py — ESS screen for the M5 robustness arms (rate-prior sweep m5a,
random 164-column subsets m5b, SD^alpha family m5c).

Same estimator and convention as the main-chain audit (ess_fast in
tipdate/_fix/dated_fix.py): burn-in 25% of stored samples, thin 8,
initial-positive-sequence autocorrelation sum, lag cap 600. Reports, per arm,
the minimum ESS over all node-height series (t_n*), the median, and the root
(t_n267) ESS. Writes data/m5_scan_ess.tsv next to this file's ../data/.

Usage: python _m5_ess.py <runs_m5_dir> [out_tsv]
"""
import io, os, sys
import numpy as np

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
THIN, MAXLAG, BURN = 8, 600, 0.25

def ess_fast_np(v):
    """Vectorised replica of ess_fast (first-negative-sequence cutoff)."""
    v = np.asarray(v[::THIN], float)
    n = len(v)
    if n < 50:
        return None
    v = v - v.mean()
    var = float((v * v).mean())
    if var == 0:
        return None
    f = np.fft.rfft(v, n=2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n].real / (var * n)
    tau = 1.0
    for lag in range(1, min(n // 2, MAXLAG)):
        s = ac[lag]
        if s <= 0:
            break
        tau += 2 * s
        if tau > n / 2:
            break
    return max(1, round(n / tau * THIN))

def screen(path):
    hdr = None
    rows = []
    with io.open(path, encoding='utf-8') as f:
        hdr = f.readline().split()
        tcols = [j for j, h in enumerate(hdr) if h.startswith('t_n')]
        for line in f:
            it = line.split()
            if len(it) > max(tcols):
                rows.append([float(it[j]) for j in tcols])
    arr = np.array(rows)
    arr = arr[int(len(arr) * BURN):]
    nsamp = len(arr)
    out = {}
    for k, j in enumerate(tcols):
        e = ess_fast_np(arr[:, k])
        out[hdr[j]] = e
    vals = np.array([e for e in out.values() if e is not None], float)
    return out, vals, nsamp

runs = sys.argv[1]
out_tsv = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'm5_scan_ess.tsv')
arms = sorted(d for d in os.listdir(runs) if os.path.isdir(os.path.join(runs, d)))
lines = ['arm\tsamples\tmin_ESS\tmedian_ESS\troot_ESS(t_n267)']
for a in arms:
    mp = os.path.join(runs, a, 'mcmc.txt')
    if not os.path.exists(mp):
        continue
    out, vals, nsamp = screen(mp)
    lines.append('%s\t%d\t%d\t%d\t%s' % (
        a, nsamp, vals.min(), np.median(vals), out.get('t_n267', 'NA')))
    print(lines[-1], flush=True)
with io.open(out_tsv, 'w', encoding='utf-8') as f:
    f.write('\n'.join(lines) + '\n')
print('wrote', out_tsv)
