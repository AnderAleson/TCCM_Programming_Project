# Molecular Geometry Optimization

A Python program for calculating molecular internal coordinates and optimizing a molecular geometry using a simple molecular-mechanics energy model.

The program reads atomic coordinates and bond connectivity from an input file, constructs bonds, angles, torsions, and non-bonded van der Waals interactions, and performs geometry optimization. Results—including energy components, gradients, optimization matrices, and final atomic coordinates—are written to a `.out` file.

## Features

- Reads atomic coordinates and connectivity from a text input file.
- Builds molecular bonds, bond angles, and torsional angles from the connectivity.
- Calculates:
  - Bond-stretching energy
  - Angle-bending energy
  - Torsional energy
  - Van der Waals energy
- Computes Cartesian and internal-coordinate gradients.
- Builds the Wilson **B** matrix and **G** matrix, and calculates a filtered inverse of the G matrix.
- Updates Cartesian coordinates from steps in internal coordinates.
- Uses an inverse-Hessian update during the optimization process.
- Writes intermediate calculations and the optimized geometry to an output file.

## Requirements

- Python 3
- NumPy

Install NumPy with:

```bash
python -m pip install numpy
```

## Usage

Run the script from a terminal, passing the molecular input file as its only positional argument:

```bash
python your_script.py path/to/molecule.txt
```

Replace `your_script.py` with the name of the Python script.

The output is written to a file with the same base name as the input file and the `.out` extension. For example:

```text
molecule.txt  ->  molecule.out
```

The output file is created in the current working directory.

## Input file format

The input file is a whitespace-separated text file with the following structure:

1. **Header line:** four fields:
   - Number of atoms
   - Number of bonds
   - Number of different bonds
   - Number of bond types
2. **Atomic data:** one line per atom, containing:
   - X coordinate
   - Y coordinate
   - Z coordinate
   - Element symbol
3. **Connectivity data:** one line per bond, containing:
   - Index of the first atom
   - Index of the second atom
   - Bond type

A schematic example (the values are illustrative):

```text
3 2 1 1
0.000 0.000 0.000 C
1.500 0.000 0.000 C
2.000 1.000 0.000 H
1 2 1
2 3 1
```

Atom indices in the connectivity section are **1-based** and must correspond to the order of atoms in the coordinate section. The current implementation uses element symbols `C` and `H` in its energy parameter definitions.

## Energy model

The energy is calculated as the sum of four contributions:

\[
E_{\mathrm{total}} =
E_{\mathrm{bond}} +
E_{\mathrm{angle}} +
E_{\mathrm{torsion}} +
E_{\mathrm{VDW}}
\]

The implemented expressions and parameters are:

### Bond stretching

A harmonic potential is used:

\[
E_{\mathrm{bond}} = k_b(r-r_0)^2
\]

| Bond | Force constant \(k_b\) | Equilibrium distance \(r_0\) |
|---|---:|---:|
| C–C | 300 | 1.53 Å |
| C–H | 350 | 1.11 Å |

### Angle bending

A harmonic angle potential is used:

\[
E_{\mathrm{angle}} = k_a(\theta-\theta_0)^2
\]

The equilibrium angle used by the implementation is \(109.5^\circ\). The force constant is 60 for C–C–C angles and 35 for the supported angles involving hydrogen.

### Torsions

The torsional potential is:

\[
E_{\mathrm{torsion}} = A[1+\cos(3\phi)]
\]

with \(A=0.3\).

### Van der Waals interactions

Non-bonded pairs are assigned a 12–6 potential:

\[
E_{\mathrm{VDW}} = \frac{A}{r^{12}}-\frac{B}{r^6}
\]

The implementation uses the following parameters:

| Pair | A | B |
|---|---:|---:|
| H–H | 4382.44 | 22.932 |
| C–C | 946181.74 | 514.714 |
| C–H | 64393.99 | 108.644 |

These are the values hard-coded in the current script; they are not read from an external force-field parameter file.

## Optimization procedure

The main routine follows this general workflow:

1. Read the molecular coordinates and connectivity.
2. Construct the molecular topology (bonds, angles, and torsions).
3. Calculate the initial energy terms.
4. Construct the internal-coordinate representation and Wilson B matrix.
5. Calculate the G matrix and its filtered inverse.
6. Calculate the Cartesian and internal-coordinate gradients.
7. Initialize an approximate inverse Hessian in internal coordinates.
8. Calculate an optimization step and limit its RMS magnitude to `0.020`.
9. Convert the internal-coordinate step into Cartesian coordinate updates.
10. Recalculate energies, gradients, and matrices, and update the inverse Hessian.
11. Stop when the Cartesian gradient RMS (`GRMS`) is no longer greater than `0.001`.

The internal-to-Cartesian coordinate update uses a tolerance of `1e-5` for the maximum Cartesian displacement.

## Output

The generated `.out` file contains detailed calculation data, including:

- Initial atomic coordinates
- Bond, angle, and torsion data
- Van der Waals interaction data
- Energy contributions and total energy
- Wilson B matrix and G matrix
- Filtered inverse of the G matrix
- Cartesian and internal-coordinate gradients
- Optimization steps and inverse-Hessian matrices
- Updated coordinates and internal coordinates for each iteration
- Final optimized atomic coordinates and final energy

## Important notes and limitations

- The energy parameters are hard-coded and the current implementation explicitly handles C and H atoms. Other elements are not generally parameterized.
- The input parser expects the header, atom records, and bond records in the order described above.
- The code assumes valid connectivity and non-degenerate molecular geometry. Zero-length bonds, collinear vectors in angle/torsion calculations, or coincident non-bonded atoms can cause numerical problems.
- The optimization stopping criterion is based on Cartesian gradient RMS, not directly on the change in total energy.
- The implementation is a project-level molecular mechanics model. Its parameters and numerical behavior should be validated before using it for quantitative or research-critical predictions.
- No claim is made that the model is a complete or generally applicable molecular force field.

## Project structure

The supplied implementation is contained in a single Python script. Its main components are:

| Component | Purpose |
|---|---|
| `Atom`, `Bond`, `Angle`, `Torsion`, `VDW_interaction` | Store molecular data |
| `extract_file_data`, `get_atoms`, `get_bonds` | Read and parse molecular input |
| `get_angles`, `get_torsions`, `get_VDW_interactions` | Build molecular interactions |
| `compute_*_energies` | Calculate energy contributions |
| `derib_*`, `compute_gradient_*` | Calculate derivatives and gradients |
| `compute_wilson_B_mat`, `compute_G_mat` | Build internal-coordinate matrices |
| `internal_to_cartesians` | Convert internal-coordinate updates into Cartesian coordinates |
| `compute_step_internal`, `main` | Run the geometry optimization |

## License

No license is specified in the supplied source code. Add a license file and update this section if you intend to distribute the project.
