# Reproducing the derived results

Run `python -B reproduce.py` in this directory (never with `-O`;
the checks rely on `assert`). Requirements: Python 3.10+, NumPy,
Matplotlib, Pillow, ReportLab, pypdfium2, and Arial regular/bold for
pixel-identical artwork (Liberation Sans fallback is recorded in
the results). Tested versions: see `TESTED_ENVIRONMENT.json`. No
network, trajectory download or remote login is required.

The entry point always rebuilds from the extracted files and never
skips a stage because a previous build exists. It verifies 45,009
frames (9 x 5,001) and 1,284 window means, the retrospective
summaries, the 208 shared-water events (B1-B5: 0/0/0/135/73),
Tables S26-S28, the historical baseline (15 tables, 18 figures),
and rebuilds Figures 3, 4, 6, S2, 7 and the graphical abstract,
comparing pixels with the accepted artwork in `../figures`.
Outputs go to `build/` (plus `baseline/build/` and
`current/shared_water/rebuilt/`); the summary is
`build/RESULTS.json`. `--strict-pixels` fails on any pixel
difference.

`baseline/` is the historical r22 package preserved intact, with its
own manifest and licenses. `current/` holds the subsequent
interdomain, retrospective and shared-water analyses.
`FIGURE_MAP.json` maps accepted figure names to baseline names;
`TABLE_MAP.md` maps every numbered table and figure to its source.
`plots.py` contains the explicit plotting routines for Figures 3,
4, 6 and S2.

Limits: this package does not reconstruct production dynamics,
docking, protein preparation or solvent extraction. Historical
tables are formatted from retained summaries and compared verbatim
with their expected outputs; they are not recomputed cell by cell
from trajectories. Full trajectories remain in the project archive
at Coaraci. This package is version r22-2.0.0.
