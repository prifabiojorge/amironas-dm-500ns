# Shared-water analyses

Partner-resolved shared-water analysis for the focal amyrin/amyrone
pairs. This material is additional to the historical r22-1.0.2
deposit; it is not part of that DOI version.

Run `python -B reproduce_hydration.py` here with Python 3.10+
(standard library only) to recompute the geometric grid, the exact
nominal shared-water identities (208 frames) and the block counts
(B1-B5: 0/0/0/135/73) from the retained coordinates.
`local.z` is JSON/zlib with 5,001 frames: water oxygen indices,
relative coordinates in angstrom, and the simulation box. Coordinate
order: C3 O,H; Tyr142 OH,HH; Asp166 OD1,OD2; then OW,HW1,HW2 for
each candidate water. Event frame and OW indices are base zero.
Distances are in nm, angles in degrees, time is frame/10 ns. The
shared motif requires three simultaneous hydrogen bonds
(D-A <= 0.35 nm, D-H-A >= 150 degrees, three distinct hydrogens).
Negative candidate frames are retained, not only positive events.

Run `python -B reproduce_tables.py` to rebuild Tables S26/S27 and
the temporal/energy coverage in `rebuilt/`. Run
`python -B render.py` to rebuild Figure 7 and the graphical abstract
as vector PDF, editable SVG, 600 dpi PNG and small PNG previews
(dependencies: ReportLab, Pillow, pypdfium2, Arial or Liberation
Sans). The common orthographic projection shows selected heavy atoms
and centers each view on its own bridging water; the two views are
different configurations (84.3 and 311.4 ns), not the same molecule
over time. Bond lines indicate connectivity, not bond order.

File prefixes (R52-R56) are retained from the analysis sequence:
R52 temporal series and episodes, R53 geometric opportunity, R54
close-contact groups, R55 energetic coverage (not explicit-water
energy), R56 representative-configuration selection and snapshots.

B1-B5 are consecutive 100 ns segments of a single trajectory; the
final segment includes 500 ns. They are not replicas. No new
trajectories or energies are included. The five contextual ligands
were not tested for the shared motif and are not recorded as
negatives. Full trajectories remain in the project archive at
Coaraci. No network access is needed for the commands above.
