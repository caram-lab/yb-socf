# SOCF input data

Companion inputs for the yb-socf Python code accompanying DOI 10.1039/D4SC02944E.
The input files are included in the repository under `data/`.

- xyzq.inp: six equilibrium positions (angstrom) and CAS partial charges (elementary charge units) from Table S10. Atom order: o3, cl1, o1, o2, s1, s2.
- nu4_geoms/: seven recovered mode-4 MAT files copied unchanged from the author's supplied package. Each contains the array sampler (6, 3, 200) in the same atom order, with positions in angstrom relative to Yb. These are input ensembles, not calculated electronic energies.
- nu4_snapshots.txt: four displaced mode-4 snapshots extracted without numerical changes from the supplied reconstructed Python generator. Each block has seven xyz rows (yb, o3, cl1, o1, o2, s1, s2). The generator uses the coordinate offsets to construct new samples relative to xyzq.inp. These are not the original mass-weighted normal-mode vector.

The recovered configurations and newly generated configurations are separate ensembles. All energy calculations use the charges in xyzq.inp.
