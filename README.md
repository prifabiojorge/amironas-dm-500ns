# Nine triterpenoids at a modeled 5-lipoxygenase pocket: 500 ns derived data and reproducible figures

Derived data, parameters, analysis code and figures for nine 500 ns
molecular-dynamics systems of pentacyclic triterpenoids at a modeled
5-lipoxygenase pocket (PDB 6NCF, chain B, engineered Stable 5-LOX
construct; no catalytic iron, no substrate). The full trajectories
are not included; they remain in the project archive at Coaraci.

This package is version **r22-2.0.0** (30 December 2026). The
historical deposit is version r22-1.0.2,
DOI [10.5281/zenodo.23565306](https://doi.org/10.5281/zenodo.23565306)
(concept DOI 10.5281/zenodo.23565305), which contains the baseline
material only. The interdomain and shared-water analyses under
`reproducibility/current/` are the additional material in this
version; do not cite the historical DOI for them.

## Layout

- `figures/` — accepted Figures 1–7 and S1–S15 (PNG), plus
  `Graphical_Abstract.png` at the root.
- `reproducibility/baseline/` — the historical r22 package, preserved
  intact with its own manifest, citation file and licenses. It
  reconstructs 15 historical tables and 18 historical graphics.
- `reproducibility/current/` — subsequent interdomain, retrospective
  and shared-water analyses (data, parameters and verifiers).
- `reproducibility/reproduce.py` — single reproduction entry point.
- `reproducibility/plots.py` — explicit plotting routines for
  Figures 3, 4, 6 and S2.
- `reproducibility/FIGURE_MAP.json` — accepted figure names mapped
  to baseline figure names, with SHA-256 of the accepted PNGs.
- `reproducibility/TABLE_MAP.md` — where each manuscript and
  supplementary table/figure is sourced or rebuilt.
- `MANIFEST.json` — SHA-256 and size of every file in this package
  (except the manifest itself).

Paths in the Supplementary Information that read `data/...`,
`interface/...`, `retrospective/...` or `shared_water/...` are
relative to `reproducibility/current/` in this layout.

## Reproducing

Requirements: Python 3.10+; NumPy, Matplotlib and Pillow for the
baseline and plotting stages; ReportLab and pypdfium2 for Figure 7
and the graphical abstract; Arial regular/bold for pixel-identical
artwork (Liberation Sans is used as a metric-compatible fallback and
is recorded in the results). Tested versions are recorded in
`reproducibility/TESTED_ENVIRONMENT.json`. No network is required.

```
cd reproducibility
python -B reproduce.py
```

Do not use `python -O`: the checks rely on `assert`. The entry point
always rebuilds from the extracted files; it never skips a stage
because a previous build exists. It verifies 45,009 frames
(9 × 5,001), 1,284 window means, the retrospective summaries, the
208 shared-water events (blocks B1–B5: 0/0/0/135/73), Tables
S26–S28, the 15 baseline tables and 18 baseline figures, and it
rebuilds Figures 3, 4, 6, S2, 7 and the graphical abstract, comparing
pixels against the accepted artwork. Results are written to
`reproducibility/build/RESULTS.json`. Add `--strict-pixels` to fail
on any pixel difference.

This package does not reconstruct production dynamics, docking,
protein preparation or solvent extraction, and it adds no new
simulations or energies. The five 100 ns blocks are consecutive
segments of single trajectories, not replicas.

## Licenses and credit

Original code: MIT (`LICENSE`). Original derived data, figures and
documentation: CC BY 4.0 (`DATA_LICENSE.md`). Third-party materials
and software retain their own terms (`THIRD_PARTY_NOTICES.md`); no
proprietary fonts are redistributed. Citation metadata are in
`CITATION.cff`; the creator list matches the historical Zenodo
record (four creators). This is version r22-2.0.0; its DOI is
assigned at publication.
