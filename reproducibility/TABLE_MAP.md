# Source map: tables and figures

How each numbered item of the manuscript and Supplementary
Information (SI) is sourced in this package. "Rebuilt" means the
reproduction entry point regenerates it and checks it; "retained"
means the underlying data are included and verified for consistency,
without cell-by-cell recomputation from trajectories (which are not
in this package). Paths are relative to the package root;
`current/` below means `reproducibility/current/` and `baseline/`
means `reproducibility/baseline/`.

## Manuscript tables

| Item | Source in this package | Status |
|---|---|---|
| Tables 1–3 | Values drawn from `current/interface/` summaries and `current/retrospective/` contrasts; historical counterparts in `baseline/expected_tables/main_01–06.md` | Retained data; summaries cross-checked by `verify_series.py` and `verify_retrospective.py` |

## Supplementary tables

| Item | Source | Status |
|---|---|---|
| S1 identities | `current/data/chemistry/Table_S1_exact_ligand_identities.csv`; `baseline/data/molecules.json` | Retained |
| S2 parameters | `baseline/parameters/reported_protocol.md`, `verified_methods.csv`, `frozen_selections.json` | Documental |
| S3 structural summary | `current/data/chemistry/Table_S3_integrated_500ns_summary.csv` | Retained |
| S4 endpoint summaries | `current/data/chemistry/Table_S4_endpoint_temporal_windows.csv` | Retained |
| S5 DSSP | `current/data/chemistry/Table_S5_DSSP_fractions.csv` | Retained |
| S6 clustering | `current/data/chemistry/Table_S6_GROMOS_clustering.csv` | Retained |
| S7 descriptors | `current/data/chemistry/Table_S7_chemical_descriptors.csv` | Retained; also a baseline table input |
| S8/S9 fingerprints | `current/data/chemistry/Table_S8*`, `Table_S9*` (matrix and pairs) | Retained |
| S10 scaffolds | `current/data/chemistry/Table_S10_Murcko_scaffolds.csv` | Retained |
| S11 descriptor PCA | `current/data/chemistry/Table_S11_descriptor_PCA_scores.csv` + metadata JSON | Retained |
| S12 residue correspondence | `current/data/core/residue_correspondence.csv` | Retained |
| S13 contacts | `current/data/explanatory/contacts_residues/*.csv.gz`, `contacts_groups.csv.gz`, `contact_figure_selection.csv`, `contact_figure_values.csv` | Retained |
| S14 direct H-bonds | `current/data/explanatory/hbonds_aggregate.csv.gz`, `hbonds_pairs.csv.gz` | Retained |
| S15 geometry/windows | `current/data/explanatory/geometry.csv.gz`, `current/interface/*.csv.gz` + `SUMMARY.csv` | Series verified (45,009 frames, 1,284 means) |
| S16 energetic components | `current/data/explanatory/energy_components.csv.gz`, `energy_contrasts.csv.gz`, `solvent_balance.csv` | Retained |
| S17 pocket flexibility | `current/data/structural/structural_summary.csv`, `rmsf_per_residue.csv`, `structural_timeseries.csv.gz` | Retained |
| S18 MM + polar | `current/data/decomposition/*.csv.gz`; `current/parameters/decomposition_checks.json` | Retained |
| S19–S23 angle/orientation | `current/retrospective/orientation/`, `current/retrospective/markers/contrastes.csv` | Cross-checked by `verify_retrospective.py` |
| S24 C3 oxygen contacts | `current/retrospective/hydration/partners.csv`, `joint.csv`, `summary.csv` | Cross-checked (Val110/Asp166 counts) |
| S25 block omission | `current/retrospective/energy/series.csv`, `contrasts.csv`, `diagnostics.csv` | Means recomputed by `verify_retrospective.py` |
| S26 geometric sensitivity | `current/shared_water/events.csv`, `grid.csv`, `confirmed.csv` | Rebuilt by `reproduce_tables.py`; geometry rechecked by `reproduce_hydration.py` |
| S27 frequency/opportunity | `current/shared_water/R53_geometry.json`, `R53_opportunity.csv`, `R53_denominators.csv` | Rebuilt; focal 208/1,663 = 12.51% asserted |
| S28 close-contact groups | `current/shared_water/R54_conditional.csv`, `R54_frames.csv` | Rebuilt into `build/Table_S28.csv`; group counts asserted |

Historical baseline tables (15: `main_01–06`, `supplement_01–09`)
are rebuilt by `baseline/scripts/tables.py` and compared verbatim
with `baseline/expected_tables/`.

## Figures

Accepted artwork is in `figures/` (Figures 1–7, S1–S15) and
`Graphical_Abstract.png`. `FIGURE_MAP.json` maps each accepted PNG
to its baseline counterpart where one exists (17 of 22) and records
its SHA-256.

| Item | Rebuilt by | Notes |
|---|---|---|
| Figures 3, 6, S2 | `plots.py` from `current/interface/NOVE_SISTEMAS.csv`, `CONTRASTES.csv` | Pixel-compared with accepted artwork |
| Figure 4 | `plots.py` from `current/retrospective/markers/` + `hydration/partners.csv` | Pixel-compared; see RESULTS.json |
| Figure 7, graphical abstract | `current/shared_water/render.py` from `R56_snapshots.json`, `R52_series.csv` | Frames 84.3 and 311.4 ns; each view centered on its own bridging water |
| Figures 1, 2, 5, S1, S3–S15 | Baseline scripts under `baseline/scripts/` rebuild the historical counterparts (18 graphics) | Accepted PNGs are byte-identical to the baseline PNGs listed in `FIGURE_MAP.json` |
