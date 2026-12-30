# Sources and Software Acknowledgments

## Protein Structure and Ligand Identities

The simulated Stable 5-LOX protein model derives from PDB 6NCF, chain B.
Structural source: Gilbert et al., *Nature Chemical Biology* (2020),
https://doi.org/10.1038/s41589-020-0544-7.
The supplied protein and ligand coordinates are simulation-derived structures.

Chemical identities and stereochemistry are specified in
[data/molecules.json](data/molecules.json). AF7 denotes neutral AKBA;
EPIC denotes 6-epicyclomusalenone (PubChem CID 10598443).

## Chemical-Space Analysis

The chemical-space workflow was independently implemented using RDKit APIs.
The conceptual reference was
[qsar-virtual-medchem](https://github.com/nalgirkarh-prog/qsar-virtual-medchem)
at commit `7a73ad2c455a0d56c9fb66fa7cc4b3038ee99a2b`.
Its code and trained models are not used or distributed here.

## Software and Licensing

GROMACS, gmx_MMPBSA/AmberTools, RDKit, MDAnalysis, NumPy, Matplotlib, Pillow,
and PyMOL are external dependencies with their own licenses. Scientific citations
are listed in [docs/METHODS.md](docs/METHODS.md).

Original analysis code is distributed under MIT. Original derived data,
figures, and documentation are distributed under CC BY 4.0, with attribution
to the structural source where applicable.
