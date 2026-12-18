# -*- coding: utf-8 -*-
"""_rowmeans.py — reference distribution of per-row mean u2 for the n4 matrix,
to anchor the 'conservative low values' statement of Sec 2.4 (reviewer R9).
Prints the two rhyme-book row means and the dialect-row mean/quantiles."""
import io, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

path = sys.argv[1] if len(sys.argv) > 1 else r'D:\BEASTling\qwen3.8fn\tipdate\midC_continuous_ZGY_td.aln'
lines = [l for l in io.open(path, encoding='utf-8-sig', errors='replace').read().splitlines() if l.strip()]
nrow, ncol = (int(x) for x in lines[0].split()[:2])

rows, name, vals = [], None, []
def is_float(s):
    try:
        float(s); return True
    except ValueError:
        return False
for ln in lines[1:]:
    it = ln.split()
    if it and not is_float(it[0]):
        if name is not None and vals:
            rows.append((name, vals))
        name, vals = it[0], [float(x) for x in it[1:]]
    else:
        vals += [float(x) for x in it]
if name is not None and vals:
    rows.append((name, vals))
assert len(rows) == nrow, (len(rows), nrow)

books, dialects = [], []
for nm, v in rows:
    m = sum(v) / len(v)
    if nm.endswith('_601') or nm.endswith('_1324'):
        books.append((nm, m, len(v), sum(1 for x in v if x > 0)))
    else:
        dialects.append((nm, m, len(v)))
ds = sorted(m for _, m, _ in dialects)
n = len(ds)
print('rows total: %d (dialect %d, book %d)' % (len(rows), len(dialects), len(books)))
for nm, m, L, nz in books:
    print('book  %-24s mean=%.3f over %d cols (%d nonzero)' % (nm, m, L, nz))
print('dialect rows: n=%d mean=%.3f  min=%.3f q25=%.3f median=%.3f q75=%.3f max=%.3f' % (
    n, sum(ds) / n, ds[0], ds[n // 4], ds[n // 2], ds[3 * n // 4], ds[-1]))
for thr in (0.46, 0.51):
    print('fraction of dialect rows below %.2f: %.1f%%' % (
        thr, sum(1 for m in ds if m < thr) / n * 100))
