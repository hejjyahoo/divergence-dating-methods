# -*- coding: utf-8 -*-
"""Build BEAST 2.6 tip-dating XML from the completed binaryctmc template.

Audit fixes (see BEAST审计与调优管线 doc):
  1. no calibration        -> OC_ZGY (1399 BP) & RB_ZYYY (676 BP) dated tips:
       starting tree (TreeParser) places tips at their calendar heights
       (present = 2000 CE, same convention as mcmctree TipDate: age = 2000 - year),
       enforced by tight MRCAPrior (Normal, sigma=10 yr) + TipDatesRandomWalker
       -- the official BEAST 2.6 tip-dating mechanism (testTipDates.xml).
       NOTE: the old-format TraitSet "date-backwards" does NOT fix tip heights in
       2.6.7 (verified by diagnostic diag_trait.xml) -- do not rely on it.
  2. clock.rate had NO operator (frozen at 1.0) -> add ClockRateScaler
  3. RandomTree start      -> UPGMA starting tree from the binary data (python UPGMA)
  4. Yule + Uniform clock  -> coalescent-constant with tip dates + LogNormal popSize
  5. tracelog had 3 cols   -> add coalescent, popSize, clock.rate, rootHeight, tip dates
  6. no .trees             -> tree logger
Data: midC_continuous_ZGY_td.aln (266x296, same matrix as mcmctree TipDate), >=0.5 -> 1.
Usage: python make_dated_xml.py <out_dir> [--pilot]
"""
import io, os, re, sys

ALN = r'<WORK>\tipdate\midC_continuous_ZGY_td.aln'
TEMPLATE = r'<ARCHIVE>\BEAST_runs\Chinese_dialects_binaryctmc_corrected\Chinese_dialects.xml'
DATES = {'OC_ZGY': 1399, 'RB_ZYYY': 676}   # years before 2000 CE
SIGMA = 10.0                                # dating uncertainty of the rhyme books

out_dir = sys.argv[1]
pilot = '--pilot' in sys.argv
chain, logev, treeev = (200000, 200, 2000) if pilot else (100000000, 5000, 10000)
tag = 'pilot' if pilot else 'full'

lines = [l for l in io.open(ALN).read().splitlines() if l.strip()]
seqs = {}
for l in lines[1:]:
    r = l.split()
    seqs[r[0].rsplit('_', 1)[0]] = ''.join('1' if float(v) >= 0.5 else '0' for v in r[1:])
assert len(seqs) == 266 and all(len(v) == 296 for v in seqs.values())
names = sorted(seqs)
modern = [n for n in names if n not in DATES]

# ---------- UPGMA starting topology (Hamming distances) ----------
n = len(names)
enc = [[int(c) for c in seqs[nm]] for nm in names]
D = [[0.0] * n for _ in range(n)]
for i in range(n):
    for j in range(i + 1, n):
        d = sum(a != b for a, b in zip(enc[i], enc[j]))
        D[i][j] = D[j][i] = d

def upgma():
    active = {i: [i] for i in range(n)}
    hgt = {}
    children = {}
    nid = n
    import itertools
    while len(active) > 1:
        best, bi, bj = None, -1, -1
        ks = sorted(active)
        for a_i in range(len(ks)):
            for b_i in range(a_i + 1, len(ks)):
                i, j = ks[a_i], ks[b_i]
                m = len(active[i]) * len(active[j])
                d = sum(D[x][y] for x in active[i] for y in active[j]) / m / 2.0
                if best is None or d < best:
                    best, bi, bj = d, i, j
        node = nid; nid += 1
        active[node] = active[bi] + active[bj]
        children[node] = (bi, bj)
        hgt[node] = best
        del active[bi]; del active[bj]
    return nid - 1, children, hgt

root, children, hgt = upgma()
# target heights: tips at their dates, internals = max(children)+1
target = {}
def set_h(nd):
    if nd in children:
        a, b = children[nd]
        target[nd] = max(set_h(a), set_h(b)) + 1.0
    else:
        target[nd] = float(DATES.get(names[nd], 0))
    return target[nd]
set_h(root)
def newick(nd, ph):
    if nd not in children:
        return f'{names[nd]}:{ph - target[nd]:.4f}'
    a, b = children[nd]
    inner = f'({newick(a, target[nd])},{newick(b, target[nd])})'
    return inner + (f':{ph - target[nd]:.4f}' if ph is not None else '')
nw = newick(root, None) + ';'
assert nw.count(',') == 265

# ---------- patch template ----------
xml = io.open(TEMPLATE, encoding='utf-8').read()

data_block = '  <data id="data_dialect" name="data_dialect" dataType="integer">\n'
for nm in names:
    data_block += f'    <sequence id="language_data_dialect:{nm}" taxon="{nm}" value="{seqs[nm]}"/>\n'
data_block += '  </data>'
xml = re.sub(r'  <data id="data_dialect".*?\n  </data>', data_block, xml, count=1, flags=re.S)

xml = xml.replace('    </plate>\n  </taxonset>',
                  '    </plate>\n    <taxon id="OC_ZGY" />\n    <taxon id="RB_ZYYY" />\n  </taxonset>')

# starting tree: RandomTree -> TreeParser with dated tip heights
xml = re.sub(
    r'    <init estimate="false" id="startingTree".*?</init>',
    '    <init estimate="false" id="startingTree" initial="@Tree.t:beastlingTree"\n'
    '         spec="beast.util.TreeParser" IsLabelledNewick="true" adjustTipHeights="false"\n'
    f'         newick="{nw}"/>', xml, count=1, flags=re.S)

# Yule -> coalescent constant + tip-date priors
xml = xml.replace('      <parameter id="birthRate.t:beastlingTree" name="stateNode">1.0</parameter>',
                  '      <parameter id="popSize.t:beastlingTree" name="stateNode">1000.0</parameter>')
tipdate_priors = ''.join(
    f'        <distribution id="{k}.date.prior" spec="beast.math.distributions.MRCAPrior" tipsonly="true" monophyletic="false" tree="@Tree.t:beastlingTree">\n'
    f'          <taxonset id="{k}.tips" spec="TaxonSet"><taxon idref="{k}" /></taxonset>\n'
    f'          <Normal name="distr" mean="{d}" sigma="{SIGMA}" />\n'
    f'        </distribution>\n'
    for k, d in DATES.items())
xml = re.sub(
    r'        <distribution id="YuleModel\.t:beastlingTree".*?</prior>\n',
    '        <distribution id="CoalescentConstant.t:beastlingTree" spec="Coalescent">\n'
    '          <populationModel id="ConstantPopulation.t:beastlingTree" spec="ConstantPopulation">\n'
    '            <popSize idref="popSize.t:beastlingTree" />\n'
    '          </populationModel>\n'
    '          <treeIntervals id="TreeIntervals.t:beastlingTree" spec="TreeIntervals" tree="@Tree.t:beastlingTree" />\n'
    '        </distribution>\n'
    '        <prior id="popSizePrior.t:beastlingTree" name="distribution" x="@popSize.t:beastlingTree">\n'
    '          <LogNormal name="distr" M="1000.0" S="2.5" meanInRealSpace="true" />\n'
    '        </prior>\n'
    + tipdate_priors, xml, count=1, flags=re.S)
xml = xml.replace('      <parameter idref="birthRate.t:beastlingTree" name="down" />',
                  '      <parameter idref="popSize.t:beastlingTree" name="down" />')
xml = xml.replace(
    '    <operator id="YuleBirthRateScaler.t:beastlingTree" spec="ScaleOperator" parameter="@birthRate.t:beastlingTree" scaleFactor="0.5" weight="3.0" />',
    '    <operator id="popSizeScaler.t:beastlingTree" spec="ScaleOperator" parameter="@popSize.t:beastlingTree" scaleFactor="0.5" weight="3.0" />\n'
    '    <operator id="ClockRateScaler.c:default" spec="ScaleOperator" parameter="@clockRate.c:default" scaleFactor="0.75" weight="3.0" />\n'
    + ''.join(
        f'    <operator id="{k}.date.RW" spec="TipDatesRandomWalker" tree="@Tree.t:beastlingTree" taxonset="@{k}.tips" windowSize="50" weight="10.0" />\n'
        for k in DATES))

# logging
xml = xml.replace(
    '    <logger id="tracelog" fileName="Chinese_dialects.log" logEvery="1000" sort="smart">\n'
    '      <log idref="prior" />\n      <log idref="likelihood" />\n      <log idref="posterior" />',
    f'    <logger id="tracelog" fileName="td_{tag}.log" logEvery="{logev}" sort="smart">\n'
    '      <log idref="prior" />\n      <log idref="likelihood" />\n      <log idref="posterior" />\n'
    '      <log idref="CoalescentConstant.t:beastlingTree" />\n'
    '      <log idref="popSize.t:beastlingTree" />\n'
    '      <log idref="clockRate.c:default" />\n'
    + ''.join(f'      <log idref="{k}.date.prior" />\n' for k in DATES) +
    '      <log id="rootHeight" spec="beast.evolution.tree.TreeHeightLogger" tree="@Tree.t:beastlingTree" />')
xml = xml.replace(
    '    <logger mode="tree" fileName="Chinese_dialects.nex" logEvery="1000" id="treeLogger">',
    f'    <logger mode="tree" fileName="td_{tag}.trees" logEvery="{treeev}" id="treeLogger">')
xml = xml.replace('chainLength="10000000"', f'chainLength="{chain}"')
# tuning: pilot showed treeScaler acceptance 3% -> raise scaleFactor
xml = xml.replace('<operator id="treeScaler.t:beastlingTree" scaleFactor="0.5"',
                  '<operator id="treeScaler.t:beastlingTree" scaleFactor="0.75"')
xml = xml.replace('<logger id="screenlog" logEvery="1000">', f'<logger id="screenlog" logEvery="{logev}">')
xml = xml.replace('<state id="state" storeEvery="5000">', f'<state id="state" storeEvery="{max(logev*50,10000)}">')

out = os.path.join(out_dir, f'td_{tag}.xml')
io.open(out, 'w', encoding='utf-8').write(xml)
print('wrote', out, '| chain =', chain, '| starting root height =', target[root])
