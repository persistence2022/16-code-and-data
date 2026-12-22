# Combined response limits and reaction contributions

## Reproducing the tables

Use a writable copy of the full data directory. Start in the directory containing `run_supplement.m`. The MATLAB routines use MATLAB R2024b. The Python calculations use Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1. For the Python calculations, use one BLAS thread. For example, set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to `1` in the shell before starting Python.

First run the finite element calculation in MATLAB.

```matlab
addpath('joint')
joint_limits();
```

Then run the sampling analysis and the two boundary-value calculations in a shell.

```text
python -B joint/force_sampling.py
python -B joint/limits_midpoint.py
python -B joint/clay_midpoint.py
```

The programs write numerical results to `outputs/joint`. The corresponding CSV files distributed here are in `joint`. The sampling analysis reads the newly computed finite element endpoints. Both midpoint programs can also run independently. They read the clay profile in `research_base/research/soil_profiles/offshore_profiles_0p05m.csv` and implement the reaction laws in Tables S3 and S4 directly. The MATLAB calculation uses the finite element model in `research_base/research`.

## Conditions and conventions

The embedment is 35 m and the horizontal load acts 87.5 m above ground. The original diameter is 8.75 m. The widened diameter is 9.625 m. On the widened steel section the frozen and updated branches use reaction diameters of 8.75 and 9.625 m, respectively. Symbols F and U distinguish these branches. Each calculation lets the reactions evolve with the pile response. Wall thickness is fixed during widening.

The two profiles are Clay D2 and Sand 55 (`Sand_D2t_Dr55`). Thin-wall and exact annular properties are evaluated for 91 and 150 mm walls. The strength multiplier `su_factor` scales the undrained shear strength throughout the clay profile while keeping its small-strain shear modulus fixed. The baseline multiplier is 1. Values of 0.90 and 1.05 specify additional scenarios for the 150 mm thin-wall model.

The illustrative criteria are a ground displacement of at most 70 mm, an absolute ground rotation of at most 0.25° and a peak elastic bending stress of at most 345 MPa. Rotation is the section rotation in Eq. (1). Bending stress is the peak absolute bending moment times the outer radius divided by the second moment of area. The sampling locations are the Gauss points for the finite elements and the depth nodes for the midpoint schemes.

## Finite elements and sampling

`joint_limits.m` uses 40 and 80 elements with four Gauss points per element. On each of the 32 baseline branches, the program increases the load from zero to the Clay D2 reference force (21.8855724205542 MN) in 120 equal steps and includes an additional point at 10.300 MN. One of the original points is 55% of this reference force (12.0370648313 MN). For the eight additional strength branches, the program uses 120 equal steps from zero to 14 MN and inserts both 10.300 and 12.0370648313 MN.

For each displacement and rotation threshold, the preceding force-controlled state supplies the starting solution. The calculation fixes the corresponding ground coordinate at 0.070 m or −0.25° and solves for the load and remaining coordinates under the same eccentricity. It uses the scaled equilibrium tolerance of 10⁻⁹, 60-iteration limit and Armijo search of the main solver. Displacement and absolute rotation increase between successive samples. Stress remains below its limit along the sampled paths and at both threshold solutions. On these branches, the earlier of the displacement and rotation limits sets the combined limiting load.

| File | Contents |
| --- | --- |
| `fe_force_paths.csv` | Force, ground displacement, absolute ground rotation, peak bending stress and joint decision at each prescribed load. The last column equals 1 when all criteria hold. |
| `fe_endpoints.csv` | Forces at 70 mm and 0.25°, the other response at each endpoint, the governing criterion, the combined limiting load and the peak stress there. |
| `force_sampling.csv` | Counts of decision changes for 20 translated grids, each with 20 load levels and 16 comparisons per level. |

`force_sampling.py` reads `Load_intervals/displacement_limits.csv` for the displacement criterion and `outputs/joint/fe_endpoints.csv` for the joint criteria. At phase φ, load k is (k − φ) times one twentieth of the reference force, for k from 1 to 20. Phase ranges from 0 to 0.95 in steps of 0.05. Each grid point counts when the applied load exceeds the frozen limiting force and is at or below the updated limiting force. The counts include both section assumptions and both meshes for each profile and wall thickness.

## Midpoint solutions

The two Python solvers discretise the first-order equations in Eq. (S37) by implicit midpoint differences and apply the head and toe conditions directly. Each Newton iteration eliminates the interior increments by transfer matrices before solving for the four increments at the head. The solvers use separate implementations for the two purposes below.

### Combined limits in clay and sand

`limits_midpoint.py` solves the baseline problems with 768 and 1,536 equal depth intervals. The state scales for displacement, rotation, moment and shear are 0.070 m, 0.005 rad, 350 MN m and 10 MN. A forward step of 10⁻⁶ in each scaled state variable gives the local Jacobian. Maximum scaled interior and boundary residuals must fall below 10⁻¹¹ and 10⁻¹⁰, respectively, within 40 iterations. The program separately prescribes ground displacement, ground rotation and, for the 91 mm walls, the horizontal force of 10.300 MN.

| File | Contents |
| --- | --- |
| `endpoints.csv` | Limiting forces for displacement and rotation, the governing criterion and peak stress at the combined endpoint. |
| `joint_intervals.csv` | Frozen and updated joint endpoints and their difference, in MN. The interval excludes the lower endpoint and includes the upper endpoint. |
| `probe_10p300_MN.csv` | Direct force-controlled responses for the 91 mm walls. True denotes compliance with all three criteria. |

### Contributions and strength scenarios in clay

`clay_midpoint.py` uses 256, 512 and 1,024 equal depth intervals for the thin-wall clay model. Variables use MN, m and rad. The program forms tangent entries with centred increments of 10⁻⁸ m and 10⁻¹⁰ rad and accepts a solution when every unscaled difference-equation and boundary residual has absolute value below 10⁻¹⁰ in these units. The maximum iteration count is 60.

At each load fraction, the program re-solves equilibrium for each reaction diameter perturbed by ±0.000875 m while holding the other three diameters and the steel section fixed. It computes local shares at the original geometry. On the widened section, it integrates the signed displacement contributions over 16 equal diameter intervals by composite Simpson quadrature. For sequential updates it solves every combination of the two diameters in the four laws, then reuses the 16 states to evaluate each of the 24 possible orders. Widths and shares use the directly computed endpoint difference.

| File | Contents |
| --- | --- |
| `clay_shares.csv` | Nominal moment and local derivative shares, finite contributions, closure and order summaries at 0.10, 0.28, 0.30 and 1.00 times the reference force, for the 91 mm wall. |
| `clay_orders.csv` | Contributions in every order. Under force control the increments are displacement reductions in mm. At 70 mm they are increases in limiting force in MN. The force cell is empty for prescribed displacement. |
| `clay_limits.csv` | Endpoints at 70 mm, their difference, mean shares and numbers of orders in which each reaction leads. |
| `clay_force_checks.csv` | Ground responses, peak stress and joint decisions at 10.300 and 10.400 MN for the 91 mm wall and 55% of the reference force for the 150 mm wall. |

The labels `p`, `m`, `HB` and `MB` represent distributed lateral force, distributed moment, toe shear and toe moment. The suffix `gap_pct` denotes a share of the additional displacement reduction from updating the reactions after widening the section. The suffix `total_pct` denotes a share of the entire reduction from the original geometry. Signed closure is 100 times the difference between the sum of the four integrals and the direct gap, divided by that gap. Order means give the same weight to each sequence. The suffix `wins` counts the orders in which a term makes the largest contribution.
