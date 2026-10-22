# 5-Lipoxygenase and Nine Triterpenoids

Data and analysis code for a comparative molecular dynamics study of nine
triterpenoid complexes at the modeled allosteric pocket of human
5-lipoxygenase (5-LOX). Each complex was simulated for 500 ns.

The study combines protein and ligand dynamics, pocket contacts, hydrogen bonds,
chemical similarity, MM/GBSA and MM/PBSA endpoint scores, and per-residue energy
contributions. The ligands are alpha-amyrin, beta-amyrin, alpha-amyrone,
beta-amyrone, lupeol, 6-epicyclomusalenone (EPIC), AKBA (AF7), and the compounds
identified by PubChem CIDs 101663382 and 101685610.

## Explore the Data

- [Data](data/): chemical identities, structural profiles, interaction data,
  endpoint scores, and residue contributions.
- [Figures](figures/): main and supplementary figures, ligand structures, and
  graphical abstract.
- [Methods](docs/METHODS.md): units, analysis definitions, software, and references.
- [Parameters](parameters/): analysis inputs, atom selections, and simulation protocol.

## Reproduce Tables and Figures

Use the Python environment specified in [environment.yml](environment.yml).
From the repository root:

```bash
python -B scripts/reproduce.py --tables-only
python -B scripts/reproduce.py
```

The first command reconstructs 15 tables using only Python's standard library.
The second also generates the 11 main figures, six supplementary figures, and
graphical abstract. Outputs are written to `build/`.

See the [reproduction guide](docs/REPRODUCIBILITY.md) for input files, output
formats, and trajectory-based analysis. This repository contains derived data;
full simulation trajectories are retained in the COARACI project archive.

## Citation and Licenses

Authors: Fábio J. N. Ferreira, Tallita Marques Machado, and
Fernanda Guilhon-Simplicio. Citation metadata are available in [CITATION.cff](CITATION.cff).

Dataset identifier: [10.5281/zenodo.23565306](https://doi.org/10.5281/zenodo.23565306).
Package version: `r22-1.0.2`.

Original code: [MIT](LICENSE). Original data, figures, and documentation:
[CC BY 4.0](DATA_LICENSE.md). See [third-party acknowledgments](THIRD_PARTY_NOTICES.md)
for structural sources and software attribution.

## Acknowledgments

We thank the Coaraci Supercomputer (FAPESP grant 2019/17874-0) and the Center for
Computing in Engineering and Sciences at Unicamp (FAPESP grant 2013/08293-7).
