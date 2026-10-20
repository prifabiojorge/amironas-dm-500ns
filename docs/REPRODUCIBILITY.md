# Reproducibility Boundaries

## Tested offline path

`scripts/reproduce.py` requires only the included small derived data. Its table
code computes rows from CSV/JSON inputs and compares them with all six main-text
and nine inline SI tables. The protocol table is documentary, copied from
`parameters/reported_protocol.md`; it is not regenerated from a new MD run.
The SI also references complete datasets for S5/S6/S8-S14/S16: these remain
machine-readable files, not invented additional Markdown tables.

The frozen tables/figures are tied to the exact v15/v14 draft hashes in
`parameters/source_versions.json`. Neither the unpublished narrative nor author
declarations are included. This repository does not update those drafts.

## Figures

Figures 1-4 use `data/core/`; Figure 5 uses chemistry similarity/PCA tables.
Figures 6-8 and S1 use `data/explanatory/`; Figure 10 and S3-S5 use
`data/structural/`; Figure 11 and S6 use `data/decomposition/`.
Figure 9, S2 and the graphical abstract are recomposed from
`data/visualization/` source panels and molecular SVG geometry. This default
path is composition reproduction, not a new PyMOL ray trace or molecular redraw.
The PyMOL rendering sources, coordinate/bond records and matched cameras are
included for a separate rendering environment; that optional rerender is not
claimed as part of the offline plotting test.

## What requires the COARACI archive

The original trajectory analysis needs the 500 ns XTCs, reference coordinates,
topologies, production TPRs, software builds, and archived endpoint frame tables.
They are deliberately excluded. The inventory retains their hashes and replaces
private roots with logical `archive/` or `archive-user/` aliases. Those aliases are
not executable paths or public URLs. Fixed atom identities/masses/bonds and
H-bond candidates are preserved in `parameters/frozen_selections.json`.

`source/trajectory_analysis.py` retains the original hash/version guards and
Linux locking. It is methodological source, not the offline entry point. To
rerun it in an authorized archive, supply its documented bundle layout
(`ENTRADAS.json`, `SELECOES.json`, `BUNDLE.json`), bind aliases to actual local
files, and verify the recorded hashes/software builds. Do not disable the guards
to make a different trajectory appear equivalent. Full trajectory reprocessing
was not rerun for R22. `source/parse_decomp.py` likewise needs the original
solver output/reference, not just the pocket summary.

## Large files and historical limits

No XTC/TRR/TPR/checkpoint, full all-residue per-frame decomposition, credentials,
remote-session helper, pickle model, executable, or historical 100 ns result is
included. Historical solver mdin files and some original docking options were
not recovered. Newly preserved decomposition inputs must not be presented as
recovering those missing historical records. Repository hashes demonstrate
package integrity, not new experimental evidence or complete provenance recovery.

## Failure behavior

Missing/modified source files, incomplete table agreement, missing figures, or
blank numerical plots stop reproduction. Outputs go to ignored `build/`; source
and accepted artifacts are not overwritten. Rendering environments may differ
in image bytes; the accepted artifacts remain independently hash-verifiable.
