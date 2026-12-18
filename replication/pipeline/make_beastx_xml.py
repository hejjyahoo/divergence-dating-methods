# -*- coding: utf-8 -*-
"""make_beastx_xml.py — BEAST X (10.6) continuous-trait tip-dating XML generator.

Model: multivariate Brownian diffusion (296 traits, Wishart precision + Gibbs)
 + coalescent(constant) prior + OC/RB tip dates (1399/676 BP, backwards).
Starting tree: mcmctree parsimony topology (start_cont_td.nwk), time-scaled.
Two variants:  tdx_free.xml (topology free)  /  tdx_fix.xml (fixTree="true").
Usage: python make_beastx_xml.py <out_dir> [--pilot]
"""
import io, os, re, sys

ALN = r'<WORK>\tipdate\midC_continuous_ZGY_td.aln'
NW = r'<WORK>\tipdate\start_cont_td.nwk'
DATES = {'OC_ZGY': 1399, 'RB_ZYYY': 676}
TRAIT = 'dialect'

out_dir = sys.argv[1]
pilot = '--pilot' in sys.argv
_extra = [a for a in sys.argv[2:] if not a.startswith('--')]
if _extra: ALN = _extra[0]
chain, logev, treeev = (200000, 200, 2000) if pilot else (5000000, 5000, 5000)

# ---- data: 266 x 296 continuous -> PCA top-K standardized (keeps 296-dim Wishart/CDI in double range) ----
import numpy as np
NPC = 20
lines = [l for l in io.open(ALN).read().splitlines() if l.strip()]
raw_names, raw_rows = [], []
for l in lines[1:]:
    r = l.split()
    raw_names.append(r[0].rsplit('_', 1)[0])
    raw_rows.append([float(v) for v in r[1:]])
X = np.array(raw_rows)
X = X - X.mean(0)
U, S, Vt = np.linalg.svd(X, full_matrices=False)
P = (X @ Vt[:NPC].T)
P = P / P.std(0)                      # unit variance per PC
names = sorted(raw_names)
order = [raw_names.index(nm) for nm in names]
seqs = {nm: ' '.join(f'{v:.6g}' for v in P[order[i]]) for i, nm in enumerate(names)}
nch = NPC

# ---- starting tree: parsimony topology, time branch lengths ----
raw = io.open(NW).read().strip()
if not raw.lstrip().startswith('('):
    raw = raw.split('\n', 1)[1]
raw = raw.split('//')[0].strip().rstrip(';').strip()
raw = re.sub(r"\)[^():,\s]+(?=:|\)|,|$)", ')', raw)
pos = [0]; kids = {}; leafname = {}
def parse():
    idx = len(kids); kids[idx] = []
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
assert set(leafname.values()) == set(names)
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
        return f'{leafname[nd]}:{target[nd]:.4f}'          # tip length = its date
    inner = '(' + ','.join(newick(c, target[nd]) for c in kids[nd]) + ')'
    return inner + (f':{ph - target[nd]:.4f}' if ph is not None else '')
nw = newick(root, None) + ';'
assert nw.count(',') == 265

# ---- XML blocks ----
def date_el(nm):
    if nm in DATES:
        return f'<date value="{DATES[nm]}" direction="backwards" units="years"/>'
    return '<date value="0.0" direction="forwards" units="years"/>'

taxa = '  <taxa id="taxa">\n'
for nm in names:
    taxa += f'    <taxon id="{nm}">\n      {date_el(nm)}\n      <attr name="{TRAIT}">{seqs[nm]}</attr>\n    </taxon>\n'
taxa += '  </taxa>'

ident = ' '.join('1.0' if i == j else '0.0' for j in range(nch) for i in range(nch))
DIAG = 1400.0           # unit-var PCs over 1400-yr depth -> Sigma ~ 1/1400 per yr; |Sigma| ~ 1e-64, safe
WDF = 24                # Wishart df (> dim 20)
SCALE = DIAG / WDF
cols = ''
for j in range(nch):
    col = ' '.join(f'{DIAG}' if i == j else '0.0' for i in range(nch))
    cols += f'        <parameter id="{TRAIT}.precision.col{j+1}" value="{col}"/>\n'
rows = ''.join(f'        <parameter value="{col}"/>\n' for col in
               [' '.join('1.0' if i == j else '0.0' for i in range(nch)) for j in range(nch)])
zeros = ' '.join('0.0' for _ in range(nch))

OPS_FREE = '''    <subtreeSlide id="subtreeSlide" weight="40.0" gaussian="true" size="50.0">
      <treeModel idref="treeModel"/>
    </subtreeSlide>
    <narrowExchange id="narrowExchange" weight="26.0">
      <treeModel idref="treeModel"/>
    </narrowExchange>
    <wideExchange id="wideExchange" weight="26.0">
      <treeModel idref="treeModel"/>
    </wideExchange>
    <wilsonBalding id="wilsonBalding" weight="13.0">
      <treeModel idref="treeModel"/>
    </wilsonBalding>
'''
OPS_BOTH = '''    <randomWalkOperator id="rootHeightRW" weight="40.0" windowSize="20.0">
      <parameter idref="treeModel.rootHeight"/>
    </randomWalkOperator>
    <uniformOperator id="internalHeightsUniform" weight="26.0">
      <parameter idref="treeModel.internalNodeHeights"/>
    </uniformOperator>
    <upDownOperator id="popSizeUpDown" weight="26.0" scaleFactor="0.75">
      <up><parameter idref="treeModel.rootHeight"/></up>
      <down><parameter idref="constant.popSize"/></down>
    </upDownOperator>'''

def build(tag, ops, fix):
    # fix variant only: cross-engine root prior (mcmctree TipDate root ~1965 BP) to break the rate-time ridge
    rp = ('<logNormalPrior mean="7.5834" stdev="0.06" offset="0.0" meanInRealSpace="false">'
          '<parameter idref="treeModel.rootHeight"/></logNormalPrior>') if fix else ''
    return f'''<?xml version="1.0" standalone="yes"?>
<beast version="10.6.0">
  {taxa}

  <constantSize id="constant" units="years">
    <populationSize>
      <parameter id="constant.popSize" value="1000.0" lower="0.0"/>
    </populationSize>
  </constantSize>

  <rescaledTree id="startingTree">
    <newick usingDates="true">{nw}</newick>
  </rescaledTree>

  <treeModel id="treeModel">
    <tree idref="startingTree"/>
    <rootHeight><parameter id="treeModel.rootHeight"/></rootHeight>
    <nodeHeights internalNodes="true"><parameter id="treeModel.internalNodeHeights"/></nodeHeights>
    <nodeHeights internalNodes="true" rootNode="true"><parameter id="treeModel.allInternalNodeHeights"/></nodeHeights>
  </treeModel>

  <treeLengthStatistic id="treeLength"><treeModel idref="treeModel"/></treeLengthStatistic>

  <coalescentLikelihood id="coalescent">
    <model><constantSize idref="constant"/></model>
    <populationTree><treeModel idref="treeModel"/></populationTree>
  </coalescentLikelihood>

  <multivariateDiffusionModel id="{TRAIT}.diffusionModel">
    <precisionMatrix>
      <matrixParameter id="{TRAIT}.precision">
{cols}      </matrixParameter>
    </precisionMatrix>
  </multivariateDiffusionModel>

  <multivariateWishartPrior id="{TRAIT}.precisionPrior" df="{WDF}">
    <scaleMatrix>
      <matrixParameter>
{rows}      </matrixParameter>
    </scaleMatrix>
    <data><parameter idref="{TRAIT}.precision"/></data>
  </multivariateWishartPrior>

  <traitDataLikelihood id="{TRAIT}.traitLikelihood" traitName="{TRAIT}" useTreeLength="true" scaleByTime="true" reportAsMultivariate="true" reciprocalRates="false" integrateInternalTraits="true">
    <multivariateDiffusionModel idref="{TRAIT}.diffusionModel"/>
    <treeModel idref="treeModel"/>
    <traitParameter><parameter id="leaf.{TRAIT}"/></traitParameter>
    <conjugateRootPrior>
      <meanParameter><parameter value="{zeros}"/></meanParameter>
      <priorSampleSize><parameter value="0.000001"/></priorSampleSize>
    </conjugateRootPrior>
  </traitDataLikelihood>
  <matrixInverse id="{TRAIT}.varCovar"><matrixParameter idref="{TRAIT}.precision"/></matrixInverse>
  <traitDataContinuousDiffusionStatistic id="{TRAIT}.diffusionRate" traitName="{TRAIT}" displacementScheme="linear" scalingScheme="dependent" weightingScheme="weighted">
    <traitDataLikelihood idref="{TRAIT}.traitLikelihood"/>
  </traitDataContinuousDiffusionStatistic>

  <operators id="operators" optimizationSchedule="log">
    <precisionGibbsOperator weight="{nch}">
      <wishartStatistics traitName="{TRAIT}">
        <traitDataLikelihood idref="{TRAIT}.traitLikelihood"/>
      </wishartStatistics>
      <multivariateWishartPrior idref="{TRAIT}.precisionPrior"/>
    </precisionGibbsOperator>
{ops}
  </operators>

  <mcmc id="mcmc" chainLength="{chain}" autoOptimize="true" operatorAnalysis="tdx_{tag}.ops.txt">
    <joint id="joint">
      <prior id="prior">
        <gammaPrior shape="0.001" scale="1000.0" offset="0.0"><parameter idref="constant.popSize"/></gammaPrior>
        {rp}
        <coalescentLikelihood idref="coalescent"/>
        <multivariateWishartPrior idref="{TRAIT}.precisionPrior"/>
      </prior>
      <likelihood id="likelihood">
        <traitDataLikelihood idref="{TRAIT}.traitLikelihood"/>
      </likelihood>
    </joint>
    <operators idref="operators"/>
    <log id="screenLog" logEvery="{logev}">
      <column label="Joint" dp="4" width="12"><joint idref="joint"/></column>
      <column label="Likelihood" dp="4" width="12"><likelihood idref="likelihood"/></column>
      <column label="rootHeight" sf="6" width="12"><parameter idref="treeModel.rootHeight"/></column>
      <column label="popSize" sf="6" width="12"><parameter idref="constant.popSize"/></column>
    </log>
    <log id="fileLog" logEvery="{logev}" fileName="tdx_{tag}.log" overwrite="false">
      <joint idref="joint"/>
      <prior idref="prior"/>
      <likelihood idref="likelihood"/>
      <coalescentLikelihood idref="coalescent"/>
      <parameter idref="treeModel.rootHeight"/>
      <treeLengthStatistic idref="treeLength"/>
      <parameter idref="constant.popSize"/>
      <matrixParameter idref="{TRAIT}.precision"/>
      <traitDataContinuousDiffusionStatistic idref="{TRAIT}.diffusionRate"/>
      <traitDataLikelihood idref="{TRAIT}.traitLikelihood"/>
    </log>
    <logTree id="treeFileLog" logEvery="{treeev}" nexusFormat="true" fileName="tdx_{tag}.trees" sortTranslationTable="true">
      <treeModel idref="treeModel"/>
      <joint idref="joint"/>
    </logTree>
  </mcmc>
</beast>
'''

for tag, ops, fix in (('free', OPS_FREE + '\n' + OPS_BOTH, False), ('fix', OPS_BOTH, True)):
    out = os.path.join(out_dir, f'tdx_{tag}.xml')
    io.open(out, 'w', encoding='utf-8').write(build(tag, ops, fix))
    print('wrote', out, '| chain', chain, '| topology fixed via height-only operators:', fix)
