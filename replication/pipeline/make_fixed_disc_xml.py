# -*- coding: utf-8 -*-
"""make_fixed_disc_xml.py — BEAST 2.6 fixed-topology tip-dating on 9-level discretized data.

Discretization (user's R recipe): data already scaled to [0,1] per column,
then x %/% (1/9) = floor(9x) -> 10 ordered levels 0..9 (R: quotient.data <- rawdata_scaled %/% (1/n), n=9).
Model: same pipeline as make_fixed_xml.py (fixed parsimony topology, OC/RB tip dates,
strict clock + coalescent), only the data encoding + substitution model change:
Binary datatype -> Standard 10 states; 2-state rates(1.0 1.0) -> 45 symmetric rates all 1.0 (Mk-style).
Usage: python make_fixed_disc_xml.py <out_dir> [--pilot]
"""
import io, os, re, sys

ALN = r'<WORK>\tipdate\midC_continuous_ZGY_td.aln'
NW = r'<WORK>\tipdate\start_cont_td.nwk'
TEMPLATE = r'<ARCHIVE>\BEAST_runs\Chinese_dialects_binaryctmc_corrected\Chinese_dialects.xml'
DATES = {'OC_ZGY': 1399, 'RB_ZYYY': 676}
SIGMA = 10.0
N = 9  # levels = N+1 = 10

out_dir = sys.argv[1]
pilot = '--pilot' in sys.argv
chain, logev, treeev = (200000, 200, 2000) if pilot else (5000000, 5000, 5000)
tag = 'pilot' if pilot else 'fixdisc'

lines = [l for l in io.open(ALN).read().splitlines() if l.strip()]
seqs = {}
for l in lines[1:]:
    r = l.split()
    seqs[r[0].rsplit('_', 1)[0]] = ''.join(str(min(N, int(float(v) * N + 1e-9))) for v in r[1:])
assert len(seqs) == 266
names = sorted(seqs)
assert all(set(s) <= set('0123456789') for s in seqs.values())

# ---- parse mcmctree starting topology (names carry _year suffix, no branch lengths) ----
raw = io.open(NW).read().strip()
if not raw.lstrip().startswith('('):
    raw = raw.split('\n', 1)[1]  # drop "266  1" header line
raw = raw.split('//')[0].strip().rstrip(';').strip()
raw = re.sub(r"\)[^():,\s]+(?=:|\)|,|$)", ')', raw)  # drop internal labels like '<1.0'
pos = [0]
kids = {}
leafname = {}
def parse():
    idx = len(kids)
    kids[idx] = []
    if raw[pos[0]] == '(':
        pos[0] += 1
        while True:
            kids[idx].append(parse())
            while pos[0] < len(raw) and raw[pos[0]] in ' \t\n': pos[0] += 1
            if raw[pos[0]] == ',': pos[0] += 1; continue
            if raw[pos[0]] == ')': pos[0] += 1; break
        m = re.match(r'\s*:\s*[\d.eE+-]+', raw[pos[0]:])
        if m: pos[0] += m.end()
    else:
        m = re.match(r"[^,()\[\]:\s]+", raw[pos[0]:])
        leafname[idx] = m.group(0).rsplit('_', 1)[0]
        pos[0] += m.end()
        m2 = re.match(r'\s*:\s*[\d.eE+-]+', raw[pos[0]:])
        if m2: pos[0] += m2.end()
    return idx
root = parse()
tips = set(leafname.values())
assert tips == set(names), (len(tips), len(tips - set(names)), list(tips - set(names))[:5])
target = {}
def set_h(nd):
    if nd in leafname:
        target[nd] = float(DATES.get(leafname[nd], 0))
    else:
        target[nd] = max(set_h(c) for c in kids[nd]) + 1.0
    return target[nd]
set_h(root)
def newick(nd, ph):
    if nd in leafname:
        return f'{leafname[nd]}:{ph - target[nd]:.4f}'
    inner = '(' + ','.join(newick(c, target[nd]) for c in kids[nd]) + ')'
    return inner + (f':{ph - target[nd]:.4f}' if ph is not None else '')
nw = newick(root, None) + ';'
assert nw.count(',') == 265

# ---- patch template (same fixes as make_fixed_xml, plus datatype/model swap to 10 states) ----
xml = io.open(TEMPLATE, encoding='utf-8').read()
data_block = '  <data id="data_dialect" name="data_dialect" dataType="integer">\n'
for nm in names:
    data_block += f'    <sequence id="language_data_dialect:{nm}" taxon="{nm}" value="{seqs[nm]}"/>\n'
data_block += '  </data>'
xml = re.sub(r'  <data id="data_dialect".*?\n  </data>', data_block, xml, count=1, flags=re.S)
# datatype: Binary -> Standard with 10 states
xml = xml.replace('<userDataType id="BinaryDatatype" spec="beast.evolution.datatype.Binary" />',
                  '<userDataType id="StandardData10" spec="beast.evolution.datatype.StandardData" nrOfStates="10" />')
# substitution model: 2-state rates -> 45 symmetric rates (Mk-style, all 1.0)
xml = xml.replace('<parameter id="rates.s:dialect" dimension="2" estimate="false" name="rates">1.0 1.0</parameter>',
                  '<parameter id="rates.s:dialect" dimension="90" estimate="false" name="rates">' + ' '.join(['1.0'] * 90) + '</parameter>')
xml = xml.replace('    </plate>\n  </taxonset>',
                  '    </plate>\n    <taxon id="OC_ZGY" />\n    <taxon id="RB_ZYYY" />\n  </taxonset>')
xml = re.sub(
    r'    <init estimate="false" id="startingTree".*?</init>',
    '    <init estimate="false" id="startingTree" initial="@Tree.t:beastlingTree"\n'
    '         spec="beast.util.TreeParser" IsLabelledNewick="true" adjustTipHeights="false"\n'
    f'         newick="{nw}"/>', xml, count=1, flags=re.S)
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
# remove topology operators (fixed topology)
for op in ['SubtreeSlide.t:beastlingTree', 'narrow.t:beastlingTree', 'wide.t:beastlingTree',
           'WilsonBalding.t:beastlingTree', 'UniformOperator.t:beastlingTree']:
    xml = re.sub(rf'    <operator id="{re.escape(op)}".*?/>\n', '', xml, count=1)
xml = xml.replace(
    '    <operator id="YuleBirthRateScaler.t:beastlingTree" spec="ScaleOperator" parameter="@birthRate.t:beastlingTree" scaleFactor="0.5" weight="3.0" />',
    '    <operator id="popSizeScaler.t:beastlingTree" spec="ScaleOperator" parameter="@popSize.t:beastlingTree" scaleFactor="0.5" weight="3.0" />\n'
    '    <operator id="ClockRateScaler.c:default" spec="ScaleOperator" parameter="@clockRate.c:default" scaleFactor="0.75" weight="3.0" />\n'
    + ''.join(
        f'    <operator id="{k}.date.RW" spec="TipDatesRandomWalker" tree="@Tree.t:beastlingTree" taxonset="@{k}.tips" windowSize="50" weight="10.0" />\n'
        for k in DATES))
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
xml = xml.replace('<logger id="screenlog" logEvery="1000">', f'<logger id="screenlog" logEvery="{logev}">')
xml = xml.replace('<state id="state" storeEvery="5000">', f'<state id="state" storeEvery="{max(logev*50,10000)}">')
xml = xml.replace('<operator id="treeScaler.t:beastlingTree" scaleFactor="0.5"',
                  '<operator id="treeScaler.t:beastlingTree" scaleFactor="0.75"')

out = os.path.join(out_dir, f'td_{tag}.xml')
io.open(out, 'w', encoding='utf-8').write(xml)
print('wrote', out, '| chain =', chain, '| starting root height =', target[root])
