# 5-LOX / Nine Triterpenoids / 500 ns

Derived data and original analysis code for nine individually simulated
5-lipoxygenase complexes. This package accompanies manuscript **v15** and
Supplementary Information **v14**. It contains no manuscript/preprint, no
historical 100 ns results, and no trajectory downloads.

## Reproduce

From this repository root, using the packages in `environment.yml`:

```bash
python -B scripts/reproduce.py --tables-only
python -B scripts/reproduce.py
```

The first command uses only Python's standard library and reconstructs all
15 inline main-text/SI tables against frozen fixtures. The second reproduces
the 11 main figures, six SI figures, and graphical abstract from compact data.
It writes only `build/`, verifies source hashes before/after, and reports in
`build/REPRODUCTION.json`. It does not access the network or raw MD trajectories.
Use a fresh copy for an independent test; `build/` is not part of the release.

Three compositions (protein/site, ligand plate, graphical abstract) are rebuilt
as editable SVG masters from archived source panels and exact molecular vector
paths. Numerical plots are regenerated as PNG/PDF, plus SVG where supplied by
their original plotter. The original accepted PNG/PDF/SVG artifacts remain in
`figures/`. Rendering metadata, fonts, and PCA rounding can prevent byte-identical
images across environments; numerical sources and all 15 tables are checked
exactly, and the canonical artifacts have frozen SHA-256 hashes.

## Contents

- `data/`: exact chemical identities, chemical descriptors/fingerprints/scaffolds,
  joint protein-PCA projections, structural series, contacts/H-bonds/geometry,
  archived global endpoint components, and matched-frame residue decomposition.
- `parameters/`: reported protocol, nine actual decomposition inputs, fixed atom
  selections and raw-input inventory, residue correspondence, version record.
- `scripts/`: offline table/figure reproduction, with package-relative paths.
- `source/`: original trajectory-analysis, decomposition parser and PyMOL render
  code for methodological inspection; see `docs/REPRODUCIBILITY.md` before reuse.
- `expected_tables/`: comparison fixtures extracted from the frozen drafts;
  not the source used to calculate the numerical rows.
- `figures/`: accepted scientific artifacts, not generated with an image model.
- `MANIFEST.json`: hashes of every release file except itself and Git metadata.

## Interpretation

One 500 ns trajectory per ligand; structural series have 5,001 configurations.
Endpoint/decomposition series have 101 matched configurations, every 5 ns.
Temporal blocks are not independent replicas. `MM_plus_polar` consistently
excludes nonpolar terms; it is not a complete partition of the global endpoint
score. Raw nonpolar columns are preserved separately. AF7 is neutral AKBA;
alpha-amyrone denotes the actual simulated stereoisomer in `data/molecules.json`.

## Archiving and Citation

This is **R22 preparation**, version `r22-1.0.0`, not evidence of a public GitHub
upload or a Zenodo deposit. Public URL/DOI will be added only when assigned.
Raw trajectories/topologies and large all-residue intermediate series remain
in the controlled COARACI project archive; they are not publicly downloadable
from this package. See `docs/REPRODUCIBILITY.md` for the exact boundary.
Do not infer that all raw simulation files are open or that the original MD can
be reconstructed from this derived-data package alone.

Author order: Fábio J. N. Ferreira; Tallita Marques Machado;
Fernanda Guilhon-Simplicio. `CITATION.cff` contains only supplied metadata.
The author will complete affiliations, declarations and submission approval
separately. Code: MIT. Original data/figures: CC BY 4.0. See DATA_LICENSE.md and
THIRD_PARTY_NOTICES.md. No software binaries or third-party articles are included.

Acknowledgments: Coaraci Supercomputer (FAPESP 2019/17874-0) and Center for
Computing in Engineering and Sciences at Unicamp (FAPESP 2013/08293-7).
