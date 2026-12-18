# divergence-dating-methods

Replication package for:

> **Engines, Not Preprocessing: A Recipe × Engine Sensitivity Audit of
> Bayesian Tip-Dating of *u2*, a Reflex-Diversity Character System from
> Historical Rhyme Books** — Junjie He and Fang Wang (School of International
> Studies, Shaanxi Normal University, Xi'an, China). Submitted to *Cladistics*.

This repository mirrors the supplementary replication archive that accompanies
the manuscript. It contains every script that generates the paper's figures and
tables, the data files those scripts read, and the pipeline scripts that
produced those data files. Framing conventions of the paper apply throughout:
attribution diagnostics are not chronology, and node ages pinned at tip-date
bounds are enforced, not measured.

## Contents

| Directory | Contents |
|---|---|
| `replication/` | Main replication package (see [`replication/README.md`](replication/README.md) for the environment table, per-script map and run order) |
| `replication_v2/` | Redesign scripts for the fan-layout figures (paper Fig. 4–6) and the Supporting-Information figures |
| `figures_v2/` | Outputs of the `replication_v2/` scripts (pdf + png per figure), i.e. the published Fig. 4–6 and the two S1 panels (written here by the scripts when run from the repository root) |
| `annotated_trees/` | Full annotated consensus trees (population-curve and historical-event overlays) referenced in the figure captions — exploratory illustration, not evidence |

**Withheld pending publication.** The u2 character matrix
(`replication/data/u2_matrix_266x300.csv`) and the TNT-format inputs derived
from it (`replication/e4_parsimony/e4b_u2bin.tnt`, `e4c_u2ord.tnt`,
`e4d_u2bin_TC.tnt`, `e4e_rd1.tnt`, `e4e_rd1b.tnt`, `e4e_rd2.tnt`) ship with the
version submitted to the journal (reviewer copy) and will join this repository
upon publication. Until then, scripts that read these files exit with a
file-not-found error; all figure and table outputs are included, so every
published number can be checked without rerunning the scripts.

## Regenerating the figures

Run from the package root with a portable R (≥ 4.2, ggtree 3.6.2 / treeio
1.22.0 / ggplot2 3.4.4 / ape 5.8 / patchwork 1.3.0):

```sh
Rscript --encoding=UTF-8 replication_v2/make_figures_B45_v2.R   # Fig. 4-5
Rscript --encoding=UTF-8 replication_v2/make_figure_E4_v2.R     # Fig. 6
```

The `replication/` scripts (tables, E4 parsimony, pipeline controls) are run in
the order given in `replication/README.md`.

## Provenance

Engines used for the analyses: mcmctree (PAML 4.10.7), BEAST2 2.6.7 and
BEAST.X 10.6.0; posterior summaries and pipeline controls are included (the
character matrices join upon publication, see note above). Supporting
Information S1 (starting-topology and tip-date
attribution chains) is distributed with the manuscript as `S1_P20.pdf`; its
additional chains will join this archive at acceptance, when a versioned Zenodo
archive with DOI will also be registered.

This work was partly supported by the China National Office for Philosophy and
Social Sciences (Grant No. 17BYY164; Grant No. 25AYY019).

This repository is licensed under the Creative Commons Attribution 4.0
International license (see [LICENSE](LICENSE)): you are free to share and adapt
the materials for any purpose, including commercially, with attribution to the
authors. Citation metadata for the repository and the associated paper are
provided in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).
