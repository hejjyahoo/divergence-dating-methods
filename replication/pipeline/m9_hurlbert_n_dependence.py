# _m9_hurlbert.py 鈥?quantify sample-size (n) dependence of u2 across columns/cells
import io, os, glob, math
import openpyxl

def ranks(x):
    idx = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0]*len(x)
    i = 0
    while i < len(idx):
        j = i
        while j+1 < len(idx) and x[idx[j+1]] == x[idx[i]]:
            j += 1
        avg = (i + j)/2 + 1
        for k in range(i, j+1):
            r[idx[k]] = avg
        i = j+1
    return r

def pearson(a, b):
    n = len(a)
    ma, mb = sum(a)/n, sum(b)/n
    num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x-ma)**2 for x in a)); db = math.sqrt(sum((y-mb)**2 for y in b))
    return num/(da*db) if da > 0 and db > 0 else None

def spearman(a, b):
    return pearson(ranks(a), ranks(b))

files = sorted(glob.glob(r'<ARCHIVE>\u2_computation\result\*_result.xlsx'))
col_rhos, pooled_u2, pooled_n, biases = [], [], [], []
for f in files:
    ws = openpyxl.load_workbook(f, read_only=True).worksheets[0]
    us, ns = [], []
    for i, row in enumerate(ws.iter_rows(values_only=True)):
        if i == 0:
            hdr = list(row); iu, inn = hdr.index('u2'), hdr.index('瀛楁暟')
            continue
        try:
            u = float(row[iu]); n = int(row[inn])
        except (TypeError, ValueError):
            continue
        if n >= 5:
            us.append(u); ns.append(n)
            pooled_u2.append(u); pooled_n.append(n)
            biases.append(u/(n-1))  # Hurlbert bias of 1-sum p^2 vs unbiased: u2/(n-1)
    if len(us) >= 30:
        rho = spearman(us, ns)
        if rho is not None:
            col_rhos.append(rho)

col_rhos.sort()
k = len(col_rhos)
print('columns analyzed:', k)
print('per-column Spearman rho(u2,n): median=%.3f q25=%.3f q75=%.3f min=%.3f max=%.3f' % (
    col_rhos[k//2], col_rhos[k//4], col_rhos[3*k//4], col_rhos[0], col_rhos[-1]))
print('pooled cells:', len(pooled_u2))
print('pooled Spearman rho(u2,n) = %.3f' % spearman(pooled_u2, pooled_n))
biases.sort()
nb = len(biases)
print('Hurlbert bias u2/(n-1): median=%.4f q90=%.4f max=%.4f' % (biases[nb//2], biases[int(0.9*nb)], biases[-1]))
med_n = sorted(pooled_n)[nb//2]
print('median cell n =', med_n)

