# Paper B replication package

All scripts that generate the figures and tables of *"Engines, Not
Preprocessing: A Recipe × Engine Sensitivity Audit of Bayesian Tip-Dating
of u2, a Reflex-Diversity Character System from Historical Rhyme Books"*,
the data files they read, and the pipeline scripts
that produced those data files.

## Environment

| Component | Version used | Needed for |
|---|---|---|
| R | 4.2.0 (portable) | all `.R` scripts |
| ape / phangorn / ggtree / treeio / RColorBrewer | ape 5.8, phangorn 2.12.1, ggtree 3.6.2 | figures, E4 |
| Python | 3.12 (stdlib; numpy for `pipeline/_m5_ess.py`) | tables, pipeline, extraction |
| LaTeX | pdflatex + bibtex | compiling tables into the paper |
| mcmctree (PAML) | 4.10.7 | tip-dating arms (all recipes) |
| BEAST2 | 2.6.7 | binary-threshold arms |
| BEAST.X | 10.6.0 (the XML generator `pipeline/make_beastx_xml.py` writes `<beast version="10.6.0">`) | mvBM PCA-20 arms |

RootAge prior echo (audit B5): the mcmctree logfile records

```
Date range: (2000.000000, 601.000000) => (0, 13.990000). TimeUnit = 100.000000.
Node 267:   B ( 13.9900, 25.0000,  0.0100,  0.0100 )
```

i.e. the first parameter (13.99) equals the oldest tip date, confirming the
PAML 4.10.7 argument order `B(min, max, alpha, beta)` (source: `src/mcmctree.c`,
RootAge parse + `BOUND_F` branch: `sscanf(... "%[^()]%lf%lf%lf%lf")` maps to
`min, max, alpha, beta`).

## Chain lengths and provenance of `data/*.tsv`

| file | engine / arm | chains | used for |
|---|---|---|---|
| `group_ages_n4.tsv`, `group_ages_raw.tsv`, `group_ages_T_pilot.tsv`, `group_ages_TF.tsv` | mcmctree (recipes n4/raw/TA/TB/TC) | full-length chains, seed-averaged (ESS screen in the coding-ladder table) | group-age and recipe tables, Figs 1-3 |
| `td_fixed_group_ages.tsv`, `td_binraw_group_ages.tsv` | BEAST2 binary threshold (fixed/raw) | full-length | Fig 2 middle panel |
| `tdx_fixrp2_5m_group_ages.tsv`, `tdx_rawfix_group_ages.tsv` | BEAST.X mvBM PCA-20 (fixed/raw) | 5M generations, matched pair | Fig 2 right panel; the raw-vs-fixed comparison is deliberately kept on the matched 5M pair (paper Sec 5.2) |
| `tdx_fixrp2_25m_group_ages.tsv` | BEAST.X mvBM PCA-20, n4 ladder arm | 25M generations x2 (root 2648 [2426, 2893]) | coding-ladder table, BEAST.X column (r2 revision) |
| `tdx_tb_group_ages.tsv` | BEAST.X mvBM PCA-20, time-boundary | 25M generations x2 (root-height ESS 217/80) | group-age table, BEAST.X column |
| `m5_scan_ess.tsv` | mcmctree M5 robustness arms | ESS screen of the nine scan arms (min/median/root per arm) | paper Sec 4.2; produced by `pipeline/_m5_ess.py` from the raw `mcmc.txt` chains (not bundled, >1 GB) |
| `td_disc9_group_ages.tsv`, `disc9_ladder.tsv` | BEAST2 disc9 arm + derived snapshot | full-length | disc9 discussion |
| `root_ages_summary.csv` | derived summary | — | Fig 3 |

Note (r2 revision): the `mcmctree` and `Δ` comparison columns of
`tdx_tb_group_ages.tsv` and `tdx_fixrp2_25m_group_ages.tsv` were refreshed to
the post-fix seed-averaged n4 values reported in Table 2 (the pre-fix
comparison snapshot behind the old $-622$..$+849$ interval was superseded);
the BEAST.X posterior columns (mean/median/95%) are untouched raw output.

## Layout

```
replication/
├── make_figures_B.R        Figures 1-3   (reads data/*.tsv, data/root_ages_summary.csv)
├── make_figure_B4.R        Figure 4      (reads data/e1_MCC.tre)
├── make_figure_B5.R        Figure 5a/5b  (reads data/e3a_MCC.tre, data/e3b_MCC.tre)
├── make_tables_B.py        group-age/recipe/coding/support tables (reads data/*.tsv -> tables/*.tex)
├── make_table_example.py   worked-examples table (reads data/u2_matrix_266x300.csv,
│                           data/points_groups.tsv, data/sample_001_guokaiyi.xlsx)
├── compare_mcc.R           MCC group-composition report (Section 5.6 numbers)
├── data/                   posterior-summary inputs (mcmctree/BEAST2/BEAST.X outputs, MCC trees)
│   ├── u2_matrix_266x300.csv   the released u2 matrix (266 taxa x 300 columns)
│   ├── points_groups.tsv       locality -> province / area (quyu) / subgroup table
│   ├── feature_definitions.tsv per-column feature dictionary (300 columns)
│   ├── sources.txt             per-locality source bibliography of the character layer
│   ├── sample_001_guokaiyi.xlsx  raw character-readings table of column 001 (Panel A of Table 5)
├── pipeline/               scripts that PRODUCED data/ from the raw MCMC runs
│   ├── _exp/e1.xml, e3a.xml, e3b.xml   BEAST2 control files of the E1/E3a/E3b runs
│   ├── _e4_extract.py / _e4_extract_ord.py   matrices for E4 from those XMLs
│   ├── _m5_ess.py          ESS screen of the nine M5 robustness arms -> data/m5_scan_ess.tsv
│   ├── _rowmeans.py        rhyme-book vs dialect row-mean reference (paper Sec 2.4)
│   └── make_*.py, group_ages_TF.py, root_hpd_from_mcmc.py, support_on_fixed_topology.R, ...
├── flu_probe/              external influenza control of the tip-date pipeline: mcmctree/baseml
│   │                       control files, run log (flu.log), mcmctree output (out), commands.txt,
│   │                       and the run inputs (H1.txt alignment 289 x 1710, H1.tre fixed
│   │                       topology, mcmc.txt sample chain) so the probe is fully verifiable
└── e4_parsimony/           E4a-E4c parsimony analyses (Section "Parsimony analysis...")
    ├── _e4_phangorn.R      search + CI + bootstrap + support mapping
    ├── make_figure_E4.R    Figure 6
    ├── e4a_onehot.tnt / e4b_u2bin.tnt / e4c_u2ord.tnt   input matrices
    ├── e4{a,b,c}_stats.csv, e4{a,b,c}_mcc_support.csv, e4{a,b,c}_mpts.nwk   results
    └── e4*_x.cmd           equivalent TNT command files (not used for the reported numbers)
```

## Reproducing the figures and tables

Run from this directory:

```sh
Rscript --encoding=UTF-8 make_figures_B.R        # -> figures/fig1..fig3 .pdf/.png
Rscript --encoding=UTF-8 make_figure_B4.R        # -> figures/fig4_onehot_mcc
Rscript --encoding=UTF-8 make_figure_B5.R data/e3a_MCC.tre fig5a_u2_bin
Rscript --encoding=UTF-8 make_figure_B5.R data/e3b_MCC.tre fig5b_u2_ord10
python make_tables_B.py                          # -> tables/tab_*.tex
python make_table_example.py                     # -> tables/tab_example.tex (needs pandas + openpyxl)
Rscript compare_mcc.R data/e1_MCC.tre data/e3a_MCC.tre data/e3b_MCC.tre
```

## Reproducing E4 (parsimony) end-to-end

```sh
# 1. matrices from the BEAST2 control files (already in e4_parsimony/)
python pipeline/_e4_extract.py
python pipeline/_e4_extract_ord.py
# 2. searches (each ~5-25 min; results already committed)
cd e4_parsimony
Rscript --encoding=UTF-8 _e4_phangorn.R e4a e4a_onehot.tnt ../data/e1_MCC.tre  e4a  8 suffix 50
Rscript --encoding=UTF-8 _e4_phangorn.R e4b e4b_u2bin.tnt  ../data/e3a_MCC.tre e4b 40 prefix 50
Rscript --encoding=UTF-8 _e4_phangorn.R e4c e4c_u2ord.tnt  ../data/e3b_MCC.tre e4c 40 prefix 50 ordered
Rscript --encoding=UTF-8 _e4_phangorn.R e4c_unord e4c_u2ord.tnt ../data/e3b_MCC.tre e4c_unord 40 prefix 50 unordered
# 3. Figure 6
Rscript --encoding=UTF-8 make_figure_E4.R
```

Random seed 42 everywhere; searches are deterministic given the seed.
Expected headline numbers: E4a MP = 17 200 (CI 0.059, RI 0.607, 147/267
clades >= 50 % bootstrap); E4b MP = 7 914 (CI 0.037, RI 0.562, 31/211);
E4c ordered MP = 70 754 (CI 0.034, 147/211, backbone 22-86 %); E4c
unordered control 35/211.

## What is NOT in this package

`pipeline/` scripts read the raw MCMC outputs (mcmctree `out.t`/`.t` files,
BEAST2 `.log`/`.xml.state` files, TreeAnnotator MCCs) and the master
character matrix from the project tree; those paths appear at the top of each
script as the placeholders `<WORK>` (working directory holding run outputs) and
`<ARCHIVE>` (long-term project archive), which should be set to local
directories when re-running the pipeline. The raw logs exceed the supplementary
archive in size and will be archived on publication; the released matrix,
point--group table, feature dictionary and source bibliography are in `data/`,
and every figure and table can be regenerated from this package alone.
