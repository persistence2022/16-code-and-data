# Reaction interactions and changes in the governing response

## Running the calculations

Use a writable copy of the full data directory. Start in the folder containing `run_supplement.m`. The two commands are independent. Both write to `outputs/design`. Tables with the same names in `design` contain the results used for the article.

Run the Python calculation in a shell with one BLAS thread. Set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to `1` before starting Python. The reference environment is Windows, Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1.

```text
python -B design/design.py
```

Run the finite element calculation in MATLAB R2024b (24.2.0.2712019).

```matlab
addpath('design')
wall_fem();
```

The Python program imports the two midpoint solvers in [joint](../joint/README.md). They read `research_base/research/soil_profiles/offshore_profiles_0p05m.csv`. The interaction calculation reads `transition/states.csv` and `transition/orders.csv` from the [load sweep](../transition/README.md). The MATLAB program uses the material laws, beam elements, equilibrium routines and design profiles in `research_base/research`.

## Response criteria and thickness

The original outer diameter is 8.75 m, the embedment is 35 m and the horizontal force acts 87.5 m above ground. The wall thickness stays fixed when the outer diameter increases. For the thickness study, the new outer diameter is 9.625 m. The frozen and updated models use the same new steel section with reaction diameters (`Ds_m`) of 8.75 and 9.625 m, respectively.

The illustrative limits are 70 mm of ground displacement, 0.25° of absolute ground rotation and 345 MPa of peak elastic bending stress. The lower of the two forces at 70 mm and 0.25° governs when the stress criterion remains satisfied. Stress is evaluated at the depth nodes in the midpoint solution and at the Gauss points in the finite element solution.

The switch occurs when the absolute rotation at 70 mm equals 0.25°. For each combination of soil, section and reaction diameter, bisection starts at 91 and 150 mm. The upper bound extends to 165 mm when the rotation at 150 mm is still at or above its limit. The reported thickness is the midpoint of the remaining interval after 22 iterations.

| File | Contents |
| --- | --- |
| `wall_switches.csv` | Switch thickness in mm, force in MN and responses for Clay D2 and Sand 55, thin walls and exact annuli, two reaction diameters and 768 or 1,536 depth intervals. |
| `wall_limits.csv` | Forces at each response limit, the other response there, the governing limit, joint limiting force and stress at seven thicknesses from 91 to 150 mm. |
| `soil_switches.csv` | Switch thickness for each reaction diameter and their difference in mm on 768 intervals. The clay strength multiplier applies throughout the profile at fixed small-strain shear modulus. The sand relative density changes both the modulus and reaction coefficients. An empty cell denotes an inapplicable parameter. |
| `load_probe.csv` | Direct midpoint solutions at 12.300 MN for a 138 mm wall. |
| `fe_endpoints.csv` | Finite element limiting forces and responses for a 138 mm wall with 40 and 80 elements. |
| `fe_force_paths.csv` | Finite element solutions at zero, 120 equal force increments up to 21.8855724205542 MN and two additional loads of 10.300 and 12.300 MN. A joint pass equals 1 when all criteria hold. |

## Contributions in Clay D2

The labels `p`, `m`, `HB` and `MB` denote distributed lateral force, distributed moment, toe shear and toe moment, respectively. Their mask values are 1, 2, 4 and 8. The sum of the values for the updated reactions gives the state mask. A mask of 0 freezes every reaction diameter and 15 updates all four.

| File | Contents |
| --- | --- |
| `clay_sensitivity.csv` | Fixed-force results on 256 and 1,024 intervals for a 91 mm thin wall. The load fractions refer to the original 21.8855724205542 MN force even when the undrained strength changes. Local percentages refer to the soil derivative at the original diameter. Integrated percentages refer to the extra reduction in displacement when updating the reactions on the widened beam. |
| `order_effect.csv` | Interaction between the two distributed reactions at each fixed toe mask. Negative values indicate that their joint displacement reduction is smaller than the sum of the two separate reductions. Each count refers to all 24 orders at the stated mesh and force, so it repeats for the four toe masks. |
| `mixed_limits.csv` | Forces at 70 mm and 0.25° and the joint limiting force for all 16 states on the widened thin-wall beam. |
| `control_shares.csv` | Frozen (F) and updated (U) limiting forces, their difference in MN, mean contribution shares in percent and counts of the largest contributor across 24 update orders. |

For the displacement analysis, perturbing each reaction diameter by ±0.000875 m gives a centred derivative from two equilibrium solutions. Composite Simpson integration over 16 equal reaction-diameter intervals gives the signed contributions. The signed closure percentage is `100 × (sum of the four contributions / direct displacement reduction − 1)`. `Ip_minus_Im_mm` gives the signed difference between the first two integrals.

For the force analysis, each state uses the same steel diameter with the four constitutive diameters set by its mask. For each update, subtract the limiting force before the update from that after it. For the joint column, select the governing force separately in each state before differencing. Each share uses the mean increment over the 24 orders divided by the full change in the corresponding limiting force.
