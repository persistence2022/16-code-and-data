# Common-grid comparison of soil reactions

This directory supplies the comparison for Table S6. The two reference releases are [OpenPile 1.0.2](https://pypi.org/project/openpile/1.0.2/) and [OpenPile 1.0.3](https://pypi.org/project/openpile/1.0.3/). The [release notes for 1.0.3](https://github.com/TchilDill/openpile/releases/tag/v1.0.3) describe a change to the PISA conic function.

## Calculation

Start in the data directory containing `run_supplement.m`. Use a writable copy. The calculation used Python 3.12.16 with NumPy 1.26.4, Numba 0.68.1, llvmlite 0.50.0, SciPy 1.17.1, pandas 2.3.3 and MATLAB R2024b on Windows. Use a fresh Python environment for the commands below.

The first command installs the dependencies for OpenPile 1.0.2. The second command regenerates the supplied file `research_base/research/pisa_model/results/openpile_reference_curves.csv` and can be skipped when using that file directly. The third command replaces only OpenPile in this environment.

```text
python -m pip install -r research_base/research/pisa_model/requirements_reference.txt
python -B research_base/research/pisa_model/generate_openpile_reference.py
python -m pip install --no-deps openpile==1.0.3
python -B conic/common_grid.py
```

Then use MATLAB in the same data directory.

```matlab
addpath('conic')
[summary,points] = compare_conic();
```

To avoid reusing compiled functions across OpenPile releases, the Python script for 1.0.3 creates a temporary Numba cache before importing the reaction functions. It writes `outputs/conic/common_grid.csv`. MATLAB reads these inputs and evaluates the beam model's `pisa_parameters` and `pisa_conic` on the common grid. It writes `reaction_comparison.csv` and `reaction_summary.csv` in `outputs/conic`. The two tables supplied here contain the corresponding results.

## Coordinates and units

The four reactions are distributed lateral force (p), distributed moment (m), toe shear (H) and toe moment (M). Their respective units are N/m, N, N and N m. The input `x_SI` is displacement in m for p and H or rotation in rad for m and M. All columns ending in `_Pa` use pascals. `Dr_fraction` is a fraction. The functions for sand take relative density in percent. Inputs to the reference functions use kN and kPa, and the script converts the returned reactions to SI units. The lateral force supplied to the sand moment law is 2 MN/m.

Each release evaluates 96 curves. Release 1.0.2 uses 41 coordinates per curve. Requesting 45 from release 1.0.3 adds four near-origin coordinates to the original grid. The script selects zero-based indices 0 and 5 through 44 and requires all 3,936 abscissae to equal the original ones exactly. It does not interpolate.

## Pointwise differences

The suffixes `102` and `103` identify the reference releases. The model and both reference values are compared at identical `x_SI`. Each difference is absolute and divided by `capacity_SI`, the ultimate reaction in the corresponding units. The normalised abscissa and its terminal value are dimensionless. `early_cap_102` marks points below the terminal value by more than one hundred-thousandth of that value and less than 0.01 on the normalised scale. At these inputs release 1.0.2 returns the ultimate reaction. The relative cutoff separates points near the terminal value due to rounding from the early plateau.

`finite_103` indicates whether release 1.0.3 returned a finite value. All inputs are retained. The three non-finite moment values and their differences appear as NaN. The `max_103` column uses finite entries only. At a nominal moment endpoint the conic shape parameter is zero, so for a nonnegative normalised input x the exact reaction is the lesser of kx and the ultimate ordinate. The beam model uses this bilinear form directly. In the quadratic expression the discriminant reduces to (1 − kx/yᵤ)² and can be sensitive to roundoff near the endpoint. Numerical libraries and hardware may affect the last digits and the evaluation of this near-zero discriminant.
