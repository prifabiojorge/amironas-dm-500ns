# Reproducing Tables and Figures

## Requirements and Commands

The packages and versions for plotting are listed in
[environment.yml](../environment.yml). Run commands from the repository root:

```bash
python -B scripts/reproduce.py --tables-only
python -B scripts/reproduce.py
```

The table-only command uses Python's standard library to reconstruct six
main-text and nine supplementary tables from CSV/JSON data. The protocol table
reads [reported_protocol.md](../parameters/reported_protocol.md).
Complete datasets supporting the other supplementary items are available as
machine-readable files in `data/`.

The full command also generates 18 graphical items. All outputs are written to
`build/`; the supplied data and figures are preserved. Table values are compared
with the reference tables in `expected_tables/`, and input checksums are checked
against `MANIFEST.json`. The full run writes `build/REPRODUCTION.json`.

## Figure Inputs and Formats

| Figures | Inputs |
| --- | --- |
| 1-4 | `data/core/` |
| 5 | Chemical similarity and PCA tables in `data/chemistry/` |
| 6-8 and S1 | `data/explanatory/` |
| 10 and S3-S5 | `data/structural/` |
| 11 and S6 | `data/decomposition/` |
| 9, S2, and graphical abstract | `data/visualization/` |

Numerical plots are generated as PNG/PDF, with SVG where supported by the
plotting script. Figure 9, Figure S2, and the graphical abstract are assembled as
editable SVGs from the included molecular drawings and rendered panels.
PyMOL rendering scripts and coordinates are supplied in `source/` and
`data/visualization/` for users who wish to render the molecular views again.

Original figure files are available in `figures/`. Fonts and rendering software
may affect image appearance and file bytes across environments.

## Working with Full Trajectories

The included `scripts/` reproduce tables and figures from derived data without
accessing the network or loading full trajectories. Reprocessing the trajectories
with `source/trajectory_analysis.py` requires the original 500 ns trajectories,
reference coordinates, topologies, production TPRs, and recorded software versions.
These large files are retained in the COARACI project archive.

[raw_input_inventory.json](../parameters/raw_input_inventory.json) records file
checksums and software versions. Its `archive/` and `archive-user/` prefixes are
logical locations to map to the user's local archive.
[frozen_selections.json](../parameters/frozen_selections.json) records the atom
identities, masses, bonds, and hydrogen-bond candidates used in the analyses.

For trajectory reprocessing, supply the bundle layout expected by the source
script (`ENTRADAS.json`, `SELECOES.json`, and `BUNDLE.json`), resolve the input
locations, and satisfy its input and software-version checks. The decomposition
parser, `source/parse_decomp.py`, requires the original solver output and reference
structure, including the full residue-by-frame series.

Analysis definitions, including the distinction between global endpoint scores
and residue-level MM + polar contributions, are given in [METHODS.md](METHODS.md).
