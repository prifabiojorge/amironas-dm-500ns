# Attribution and Third-Party Boundaries

- Protein model: prepared Stable 5-LOX model derived from PDB 6NCF, chain B;
  original structure publication: Gilbert et al., Nature Chemical Biology (2020),
  https://doi.org/10.1038/s41589-020-0544-7 . Included coordinates are simulation
  products, not a new experimental structure or an independent validation of it.
- Chemical identifiers/structures describe the actual simulated identities.
  Alpha-amyrone is the intentionally simulated stereoisomer, not substituted with
  a reference identity. AF7 is neutral AKBA. EPIC denotes CID 10598443.
- R14 chemistry was independently implemented with RDKit APIs. The conceptual
  reference was qsar-virtual-medchem at commit
  7a73ad2c455a0d56c9fb66fa7cc4b3038ee99a2b. No code, trained model, or pickle
  from that project is redistributed or loaded here.
- GROMACS, gmx_MMPBSA/AmberTools, RDKit, MDAnalysis, NumPy, Matplotlib, Pillow,
  and PyMOL are external dependencies, not bundled or relicensed by this package.
  Their scientific citations are listed in docs/METHODS.md. Original project
  analysis/plotting code is distributed under MIT; derived figures/data under
  CC BY 4.0, subject to the structural-source attribution above.

No journal PDFs, third-party illustrations, Windows installers, software binaries,
or authentication helpers are redistributed.
