# yb-socf

Python routines for point-charge spin–orbit crystal-field (SOCF) calculations of Yb(III) complexes. The code evaluates the 4f¹³ electronic energy levels and optical transition energies of (thiolfan)YbCl(THF), and investigates how ligand-charge motion affects the three lowest-energy-origin absorption transitions. It accompanies Barry Y. Li et al., “Elucidating ultranarrow ²F₇/₂ to ²F₅/₂ absorption in ytterbium(III) complexes,” *Chemical Science* **15**, 12451–12458 (2024), [doi:10.1039/D4SC02944E](https://doi.org/10.1039/D4SC02944E). The Python package is a reconstruction of the original computational routines for reproducibility and reuse.

## Contents

| **Path** | **What** |
| --- | --- |
| `src/` | Python source code; all calculations share the same SOCF routines. |
| `src/socf.py` | Crystal-field coefficients, spin–orbit Hamiltonian, energy levels, transitions and numerical utilities. |
| `src/sp.py` | Single-point electronic energy and transition calculations. |
| `src/rot.py` | Deterministic displacement of O3 and rigid rotation of the charge arrangement. |
| `src/q1_fluc.py` | Uniform cubic sampling of a selected charge with other charges fixed. |
| `src/nu4.py` | Calculation of electronic energies for sampled geometries of the 36.29 cm⁻¹ vibrational mode. |
| `src/nu4_randgen.py` | Mode-guided Gaussian sampling to generate new configurations. |
| `data/` | Small computational inputs: equilibrium geometry, CAS charges, mode-4 snapshots and seven recovered MAT geometry sets. |
| `requirements.txt` | External Python dependencies. |

## Requirements

- Python 3.12 (tested)
- Packages: NumPy, SciPy and SymPy; the tested versions are listed in `requirements.txt`.

Set up an environment from the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

## How to run

Run the commands below from the repository root. All required computational input files are included in `data/`. The scripts write their logs via standard output, and sampling runs write CSV files to the working directory.

### 1. Single-point calculation

```bash
python3 src/sp.py data/xyzq.inp > log1
```

`log1` gives the input charges and coordinates, crystal-field coefficients in cm⁻¹, seven paired energy levels and all twelve transitions between the lower and upper spin–orbit manifolds, in eV. The three transitions A1–A3 originate from the lowest level and terminate at the three upper-manifold levels.

### 2. Charge displacement and rotation

```bash
python3 src/rot.py z 45 > log2
```

`log2` reports the equilibrium arrangement, the two arrangements with O3 displaced by ±0.19 Å along the selected axis, and the arrangement rigidly rotated by 45° about the same axis through Yb. The axis (`x`, `y` or `z`) and angle (in degrees) may be changed independently. Each configuration includes the seven energy levels, the three transition energies and the changes from equilibrium.

### 3. Single-charge spatial fluctuations

```bash
python3 src/q1_fluc.py o3 0.38 > log3
```

Here `o3` selects the THF oxygen and `0.38` specifies the side length L of its cubic confinement in Å. Each Cartesian displacement is sampled independently and uniformly from −L/2 to +L/2, with the remaining charges fixed. The script evaluates 400 configurations using a fixed seed (2026).

- `log3`: mean transition energies (eV), Gaussian-equivalent FWHMs (meV), regression slopes and Pearson correlation coefficients of the excited-state energies against the ground-state energy.
- `q1_o3_0.38.csv`: one row per configuration, containing the seven absolute paired energies, A1–A3 gaps (eV), and the sampled charge Cartesian coordinates (Å).

The raw CSV can be used to construct transition-energy histograms with a common bin width and ground-/excited-state correlation plots. The reported FWHM is 2√(2 ln 2) times the population standard deviation of the gap; it is not a fitted histogram width.

### 4. Collective charge motion: vibrational mode 4

Evaluate the recovered 200-configuration geometry set for the 36.29 cm⁻¹ mode (the 0.04 Å dataset associated with the mode-4 analysis in Table S15):

```bash
python3 src/nu4.py data/nu4_geoms/nu4_200_004.mat > log4
```

- `log4`: mean transition energies (eV), Gaussian-equivalent FWHMs (meV), regression slopes and correlation coefficients.
- `nu4_200_004.csv`: one row per configuration containing the seven absolute paired energies, A1–A3 gaps (eV) and the six charge positions (Å), in input atom order.

The MAT file supplies positions only; the calculation takes the six fixed CAS partial charges from `data/xyzq.inp`. Other recovered MAT files may be supplied in the same way. The FWHM in this workflow uses the sample standard deviation (N−1 denominator).

### 5. Generate a new mode-guided ensemble

Use a separate working directory to avoid overwriting the CSV generated from the recovered configurations:

```bash
mkdir -p runs/new
(
  cd runs/new
  python3 ../../src/nu4_randgen.py 0.04 > loggen
  python3 ../../src/nu4.py nu4_200_004.mat > lognew
)
```

The numerical argument sets the O3 displacement-scale parameter in Å. The generator uses four recovered displaced snapshots to determine coordinate-wise spreads, transfers their relative offsets to the published equilibrium geometry, and generates 200 configurations using fixed-seed (2026) Gaussian draws. The implemented sampling is coordinate-wise, with Gaussian draws shifted by −0.5 before scaling; it is not a reconstruction of a mass-weighted, one-dimensional harmonic normal coordinate. The scale is set by the norm of the O3 coordinate spreads. `loggen` records these spreads, the seed and output filename. The newly generated MAT file is then processed by the same SOCF calculation as in step 4. Its ensemble and statistics differ from the recovered configurations. Change the amplitude argument to explore other scales.

### Implementation and numerical reproducibility

The implementation uses a spin–orbit coupling parameter of −2887 cm⁻¹ and the radial function ψ(r) = 895.69688 r³ exp(−7.3575 r), with r in Bohr. It retains the paired-tensor assembly of the reconstructed calculation, taking the real parts of the eigenvalues. The assembly is not strictly Hermitian and is not invariant under arbitrary rigid rotations; the rotation calculation exposes this coordinate-frame dependence and is a diagnostic, not a validation of rotational invariance.

With the supplied inputs, the tested single-point A1–A3 energies are approximately 1.264720, 1.345481 and 1.383326 eV. These differ from the Table S11 entries (1.2645, 1.3427 and 1.3830 eV) by approximately +0.22, +2.78 and +0.33 meV, respectively. The single-charge example yields Gaussian-equivalent widths of 1.8291, 14.4124 and 16.1378 meV; the recovered mode-4 example yields widths of 0.6145, 4.4569 and 6.9980 meV. These are results of the documented Python implementation, not a claim of exact reproduction of all published values.

## Data

All small computational input datasets required by the examples are included directly in the repository. The data support the calculations described in the associated publication and its Supporting Information. Generated logs, CSVs and newly sampled MAT files are not tracked.

```text
data/
  xyzq.inp
  nu4_snapshots.txt
  nu4_geoms/
    nu4_200_004.mat
    nu4_200_005.mat
    nu4_200_010.mat
    nu4_200_017.mat
    nu4_200_0185.mat
    nu4_200_019.mat
    nu4_200_022.mat
```

`xyzq.inp` contains the equilibrium geometry (Å) and CAS partial charges (in elementary charge units) from Table S10, in the order O3, Cl1, O1, O2, S1, S2. Each recovered MAT file contains the array `sampler` of shape (6, 3, 200). `nu4_snapshots.txt` contains the four displaced seven-atom snapshots used by the reconstructed mode-guided sampler. Outputs are generated locally.

## Citing

If you use these routines or the accompanying computational inputs, please cite the original article:

Barry Y. Li, Claire E. Dickerson, Ashley J. Shin, Changling Zhao, Yi Shen, Yongjia He, Paula L. Diaconescu, Anastassia N. Alexandrova and Justin R. Caram, “Elucidating ultranarrow ²F₇/₂ to ²F₅/₂ absorption in ytterbium(III) complexes,” *Chemical Science* **15**, 12451–12458 (2024). [https://doi.org/10.1039/D4SC02944E](https://doi.org/10.1039/D4SC02944E).

See `CITATION.cff` or use “Cite this repository” on the GitHub page for citation metadata.

## Authors and contact

**Code author:** Barry Y. Li.

**Contributors (authors of the associated paper):**

- Barry Y. Li
- Claire E. Dickerson
- Ashley J. Shin
- Changling Zhao
- Yi Shen
- Yongjia He
- Paula L. Diaconescu
- Anastassia N. Alexandrova
- Justin R. Caram (PI)

Department of Chemistry and Biochemistry, University of California, Los Angeles (UCLA). Correspondence: [jcaram@chem.ucla.edu](mailto:jcaram@chem.ucla.edu).

## License

MIT. See `LICENSE`.
