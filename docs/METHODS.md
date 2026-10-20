# Data Definitions and Software

Units: structural distances nm; time ns; area nm2; energies kcal mol-1.
Residue numbers follow the simulation/PDB-author model, not an assumed UniProt
offset. `data/core/residue_correspondence.csv` records verified mappings.
Occupancies are fractions unless explicitly labeled as percent.

## Core numerical definitions

- The fixed operational pocket is Arg68, Glu108, Val109, Val110, Gln129,
  His130, Lys133, Glu134 and Thr137. The complete contact data retain all 676
  protein residues. Contact occupancy is a union, not a sum of pair occupancies.
- Direct H-bonds require chemically typed N/O donor/acceptor atoms, explicit
  bonded hydrogen, donor-acceptor distance <=0.35 nm, and D-H-A angle >=150 deg.
  No water bridge or lifetime is inferred from the 100 ps sampling stride.
- Relative heavy RMSD uses protein-CA fitting; internal RMSD uses ligand-heavy
  self-fitting. Historical all-atom ligand RMSD remains a distinct measure.
- Rg/SASA means use 5,001 configurations. Display averaging is 1 ns, with the
  final 500 ns point included. Pocket RMSF is the mean over nine fixed CA sites,
  not a pocket-center fluctuation. All 676 per-residue RMSFs are retained.
- GB: igb=5, saltcon=0.150; PB: istrng=0.150, fillratio=4.0. No entropy term.
  Global endpoint scores are not measured affinities.
- Residue decomposition: idecomp=2, dec_verbose=0, 676 residues plus ligand,
  101 configurations. `within 1000` is an all-residue technical selection, not a
  contact cutoff. MM_plus_polar = Internal + vdW + electrostatic + polar solvation.
  GB decomposed nonpolar does not close against the archived global LCPO term;
  the installed PB residue nonpolar column is zero despite nonzero global terms.
  These raw columns must not be summed to claim exact global-score decomposition.
- Sequential temporal blocks are [0,100), [100,200), [200,300), [300,400),
  [400,500] ns. SDs describe correlated temporal variation, not replicate errors.
- Chemical-space results use Morgan radius 2, 2048 bits, conventional and chiral
  variants; standardized nonconstant descriptors; descriptive PCA, not QSAR.

## Software records and citations

Historical versions are in `parameters/source_versions.json`; the plotting
environment is separate. GROMACS production: 2024.3; DSSP/clustering: 2025.3.
gmx_MMPBSA: 1.5.0.3, MMPBSA.py: 16.0; RDKit chemical analysis: 2024.09.6;
RDKit molecular depiction: 2024.03.6; PyMOL: 3.1.0. The frozen trajectory
inventory records the Python/MDAnalysis/NumPy/SciPy versions and binary hashes.

- GROMACS: https://doi.org/10.1016/j.softx.2015.06.001
- gmx_MMPBSA: https://doi.org/10.1021/acs.jctc.1c00645
- RDKit: https://www.rdkit.org
- MDAnalysis: https://doi.org/10.1002/jcc.21787 and
  https://doi.org/10.25080/Majora-629e541a-00e
- Matplotlib: https://doi.org/10.1109/MCSE.2007.55
- NumPy: https://doi.org/10.1038/s41586-020-2649-2
- PyMOL: https://github.com/schrodinger/pymol-open-source
