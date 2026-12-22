# Diameter changes in laterally loaded monopiles

## Environment and data

Use a writable copy of this directory and keep the relative paths intact. The primary calculations use MATLAB R2024b (24.2.0.2712019, Windows PCWIN64). Windows supports all four figure formats used here, including EMF. Install Times New Roman for the figure labels. The tabular analysis in `diameter_study/response_comparisons.py` uses Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1.

`DATA_SOURCES.csv` links inputs, derived quantities and source publications. `FIGURE_MAP.csv` identifies the data and function for each numerical figure. Published design curves are numerical benchmarks. The field comparison uses published processed response curves and metrics from four piles in two loading groups. Model inputs, reconstructed profiles and calculated responses occupy separate files. Forces, lengths, stresses and rotations use N, m, Pa and rad unless column suffixes specify other units.

The published curves, soil profiles and test metrics come from five PISA papers in *Géotechnique* 70 (2020). They comprise the [clay design model](https://doi.org/10.1680/jgeot.18.P.255) and [Cowden field tests](https://doi.org/10.1680/jgeot.18.PISA.003) by Byrne et al., the [sand design model](https://doi.org/10.1680/jgeot.18.P.277) by Burd et al., the [Dunkirk field tests](https://doi.org/10.1680/jgeot.18.PISA.004) by McAdam et al. and the [site characterisation](https://doi.org/10.1680/jgeot.18.PISA.001) by Zdravković et al. These five papers were published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived tables contain digitised coordinates, transcribed values, unit conversions and interpolated profiles. `DATA_SOURCES.csv` identifies the source of each input.

## MATLAB commands

Set the current folder to the one containing `run_supplement.m`. Each command works independently with the supplied data. The example order retains the supplied data for plotting before computing new design and field solutions.

| Command | Calculation | Main output |
| --- | --- | --- |
| `run_supplement('checks')` | Evaluate the geometric bounds of the 120 design states and solve two prescribed displacement states | MATLAB structure |
| `run_supplement('figures')` | Render Figures 3 and 5–23 and Figures S1–S19 | `outputs/figures` in FIG, PDF, SVG and EMF |
| `run_supplement('response')` | Solve the force and displacement controls, integrate tangents and vary wall thickness | `outputs/response` |
| `run_supplement('finite_update')` | Compute the two update orders, reaction contributions, equilibrium shares and mesh and quadrature effects | `outputs/finite_update` |
| `run_supplement('diameter')` | Vary common force, section model, wall thickness, graph reading and soil properties | `outputs/diameter/sensitivity.csv` |
| `run_supplement('mesh')` | Compare 40 and 80 elements at the enlarged diameter | `outputs/mesh` |
| `run_supplement('auxiliary')` | Refit the response models, calibrate intervals and repeat the allocation study with the measured cost ratio | `outputs/auxiliary` |
| `run_supplement('generate_auxiliary')` | Generate both geometry sets and solve the paired loads before repeating the analysis with new timing measurements | `outputs/generate_auxiliary` |
| `run_supplement('formal')` | Compute nominal design curves, geometry changes, adjoints, conventional baselines, field responses and refinement studies | `research_base/research/results` and the `runs` folders in `design_baselines` and `field_validation` |

The formal calculation updates four relative paths in `current_*.json` under `research_base/research`. Subsequent calls to the design, field and geometry plots use these solutions. The supplied `reference_results` directories remain available. The response, finite-update, mesh, diameter and auxiliary figure functions read the supplied tables directly. New analysis tables are written to subfolders of `outputs`.

From the `Load_intervals` folder, run `load_intervals` in MATLAB to compute `displacement_limits.csv` and `initial_tangent.csv` for the force intervals at 70 mm and the local approximation to the displacement bias. The default call writes both tables in that folder. To preserve them, use the following commands from the directory containing `run_supplement.m`.

```matlab
root = pwd;
out = fullfile(root,'outputs','load_intervals');
if ~isfolder(out), mkdir(out); end
addpath(fullfile(root,'Load_intervals'));
[limits,tangent] = load_intervals(root,out);
```

The force interval spans the two loads that give 70 mm of displacement. The tangent estimate uses the frozen-model slope evaluated at the displacement of the updated model. It reads `response_factors.csv` and `tangent_samples.csv` in `research_base/research/reference_results/response`.

## Calculations from tabulated responses

From the directory containing `run_supplement.m`, run the following command in a shell.

```text
python diameter_study/response_comparisons.py
```

The script reads the supplied design, field and layered-soil tables and writes five CSV files to `outputs/diameter`. The inverse benchmark uses the unique crossing of the target force on the digitised curve and preserves local decreases along the displacement axis. The line-width bounds describe graphical resolution. The layered comparison applies all three limits to each treatment. The other tables summarise the design scenarios, the field reaction interventions and the paired site metrics.

## Ordering of the two soil profiles

Run `python diameter_study/profile_ordering.py` from the same directory. The program uses the Python standard library. It reads `diameter_study/sensitivity.csv` and writes three CSV tables in `outputs/diameter`. After computing the sensitivity grid in MATLAB, run `python diameter_study/profile_ordering.py --input outputs/diameter/sensitivity.csv` to use those results. The optional `--output` argument sets the destination folder.

The 320 common-force rows form 160 matched pairs. Each pair combines Clay D2 and Sand 55% at the same force, wall thickness, section model and mesh. Each of the eight combinations of thickness (91 or 150 mm), section (thin wall or exact annulus) and mesh (40 or 80 elements) uses 20 distinct forces.

- `ordering_samples.csv` gives both responses, the two signed contrasts and the amplification ratio within each profile. The force contrast subtracts the clay force increase from the sand force increase. The displacement contrast subtracts the sand displacement bias from the clay displacement bias. Both differences use percentage points. A positive value in both columns means that sand has the larger force increase and clay has the larger displacement bias. Amplification equals the displacement bias divided by the relative force increase.
- `ordering_intervals.csv` lists each change in the sign of a contrast between neighbouring force samples. The signed endpoint values identify the direction of the change. These intervals describe the sampling resolution. They establish neither the number nor the exact locations of crossings between samples.
- `ordering_ranges.csv` reports the longest sequence ending at the largest sampled force for which both contrasts are positive across all eight combinations. The program determines the sequence from the data. It spans samples 12–20 (13.131–21.886 MN) and contains 72 paired comparisons. Sample 5 also exhibits the same opposing order at 91 mm. The sequence describes a common set of sampled forces and supplies no continuous load threshold.

Figure 21 uses the thin-wall, 40-element subset of these profiles. The additional combinations quantify sensitivity to section and discretisation choices. The sampled loads and model choices share the same numerical inputs and are dependent comparisons.

## Interpretation of rows and limits

- `diameter_study/sensitivity.csv` contains 360 design states. Subscripts 0, F and U denote the nominal pile, the wider beam with frozen reaction diameter and the wider beam with updated reaction diameter. Each state uses the same applied force and eccentricity in all three models. For property perturbations, the field `value` gives a material multiplier or the relative density as a fraction. Other rows use a value of one. Fields ending in `_ok` evaluate the displacement range using the named diameter. The capacity columns report loads at a displacement of one tenth of the corresponding beam diameter for the soil perturbations. Missing entries identify quantities outside the computed range or quantities omitted by design.
- Figure 21 selects `test=common`, `section=thin_wall` and `mesh=40`. The two profiles and two wall thicknesses of 91 and 150 mm each use the same 20 absolute forces. This gives 80 plotted states.
- The mesh study reports separate residuals for the two Clay D1 cases that failed to converge at a relative tolerance of 1e-9. The corresponding 80-element estimates use 3e-9. The tolerance attached to each row distinguishes these estimates from the other three profiles. The displacement and bias criteria are 1% and 0.5 percentage points.
- The seven-layer calculation uses a separate Euler–Bernoulli beam, two load pairs and four reaction treatments. The geometry split comprises 80 development, 60 calibration and 120 test cases. The allocation study uses a separate 128-candidate pool, eight initialisations, three query budgets and five methods. The development medians are 0.00354415 s and 0.02267415 s per load pair. The replay uses their ratio for selection and the measured fitting and lookup times for the cost plots. Fresh measurements can change the ratio and hence the allocations.
- The auxiliary `diagnostics` folder contains the linear smoother comparison and the allocation cost calculations. The smoother identity applies to the shared kernel, ridge and development coordinates. The operator residuals use all 260 rows. The pointwise prediction and interval table uses only the 120 test rows. The group bootstrap uses 500 resamples with seed 271828.

The reaction shares in Table 5 use the nominal states at load fractions 0.1 and 1.0 from `research_base/research/reference_results/finite_update/matched_channels.csv`. The intermediate fraction 0.5 is retained for Figure S19. The moment columns use the applied moment as denominator. The sensitivity columns use the sum of the reaction contributions to the diameter derivative.

## Refined force comparisons

For the matched profiles in Section 6.2 and Section S16.2, run these MATLAB commands from the folder containing `run_supplement.m`.

```matlab
root = pwd;
addpath(fullfile(root,'refined_forces'));
[T,B] = refine_forces(root);
```

The function reads the nominal clay reference curve and solves the widened beam in both soils. It partitions the original load increments between steps 4 and 6 and between steps 11 and 12 into 64 subintervals each. Each unit of `coarse_step` is one twentieth of the original Clay D2 reference force. The 129 low-load and 65 higher-load points together give 194 forces per wall, section model and mesh.

The two supplied tables are in `refined_forces`. Fresh calculations go to `outputs/refined_forces`. In `refined_responses.csv`, both differences subtract Sand 55 from Clay D2. The coarse table `ordering_samples.csv` labels each direction explicitly and uses the reverse order for the force difference. Opposite rankings correspond to **opposite** signs in the refined table and **equal nonzero** signs in the coarse table. In `sign_changes.csv`, the lower and upper forces are adjacent solved points within a single band. Force denotes the resistance contrast and bias denotes the displacement contrast. Both are measured in percentage points.

## Reaction attribution and load limits

From the directory containing `run_supplement.m`, the following commands reproduce the tables in `response_analysis`. They read the supplied inputs and write to `outputs/response_analysis`. Python 3.12.16 and NumPy 2.3.5 were used for the first two programs. The third uses the Python standard library. A single BLAS thread was used for the beam calculations.

```text
python -B response_analysis/clay_order.py
python -B response_analysis/limit_orders.py
python -B response_analysis/compare_responses.py
```

### Equilibrium solutions and order effects

Both beam programs solve Clay D2 on 40 and 80 elements using the clay profile at 0.05 m spacing, linear interpolation in depth, four Gauss points per element and a scaled residual tolerance of 1e-9. The thin-walled beam has diameter 9.625 m, embedment 35 m and load height 87.5 m. The soil reaction diameters take either 8.75 or 9.625 m. In `mask`, the four bits from least to most significant correspond to lateral force p, distributed moment m, toe shear HB and toe moment MB. A set bit selects 9.625 m. Masks 0 and 15 give the frozen and updated endpoints. The mixed assignments isolate individual contributions.

- For Table S32, `clay_order.py` uses a wall thickness of 91 mm and 40 force levels including zero. The two target forces are 0.1 and 1.0 times 21.8855724205542 MN. Each marginal displacement reduction is the displacement immediately before a reaction update minus that immediately after it. Shares use the endpoint difference in displacement, in mm.
- For Table S33, `limit_orders.py` imports the beam from `clay_order.py`. With walls of 91 or 150 mm, it prescribes 121 ground displacements from zero to 70 mm, solving simultaneously for the applied force and all remaining coordinates. Each marginal increase is the force after a reaction update minus the preceding force. Shares use the endpoint difference in force, in MN. Rotation in `limit_states.csv` is signed and expressed in degrees.
- For each wall or target force and each mesh, the 24 orders reuse the same 16 static states. The `*_states.csv` files give these states, `*_orders.csv` gives the marginal changes along each order, and `*_summary.csv` gives the minimum, equally weighted mean and maximum shares. The `*_wins` columns count the orders in which a reaction contributes the largest increment.

### Comparisons from supplied curves and solutions

`compare_responses.py` produces six tables.

| Table | Calculation and conventions |
| --- | --- |
| `contributions.csv` | Composite Simpson integration on 17 nodes of the simultaneous reaction update. Figure 19(a,b) expresses both reductions relative to v0. Panels (c,d) divide each integral by the direct gap vF − vU (`_pct_gap`). Panels (e,f) divide each integral and the beam contribution by the total reduction v0 − vU (`_pct_total`). Both denominators come directly from the endpoint displacements, so any quadrature error remains in the sum of the shares. |
| `moment_origins.csv` | At the nominal equilibrium, transfer the moment balance from ground to toe. For each reaction, add L/h times its lateral force share to its ground moment share, then divide by 1 + L/h. The toe shear has zero lever arm about the toe. |
| `matched_decisions.csv` | Pair the 320 common-force solutions from `sensitivity.csv` by force, thickness, section and mesh. Compare F and U at 70 mm alone and jointly with 0.25° absolute rotation and 345 MPa peak elastic bending stress. A pass is 1 and a fail is 0. Each change equals the U indicator minus the F indicator. |
| `refined_differences.csv` | Compute signed contrasts for all 1,552 pairs in `refined_responses.csv`. Filter to H below 6 MN and `relative_reversal=1` for the low-load comparison. The two `all_variants` columns require agreement over all eight combinations or the four at a given thickness. |
| `limit_scenarios.csv` | Table S34. Repeat the displacement and joint decisions on the 320 common-force states for three displacement and three rotation limits, keeping stress fixed at 345 MPa. The last column counts the profile, force and thickness combinations with a changed joint decision after pooling meshes and section models. |
| `nominal_forces.csv` | Interpolate the nominal three-dimensional force linearly at 70 mm and evaluate the nominal beam curve with piecewise cubic Hermite interpolation. For the lower and upper readings, shift both axes by the maximum half-width of the plotted trace. The scale ratio divides the absolute nominal force discrepancy by the widened force interval for the corresponding profile and wall. |

For both paired comparison tables, the contrasts subtract Sand 55 from Clay D2. The resistance and bias differences are in percentage points. The gap contrast compares vF − vU in mm. `relative_reversal` identifies opposite signs of the resistance and bias contrasts. `absolute_gap_reversal` uses the gap contrast in place of the bias contrast.

## Numerical comparisons

From `research_base/research/pisa_model`, run `run_pisa_validation`, `run_pisa_crosschecks` and `run_cowden_profile_verification` in MATLAB. These functions write to `results` in that folder. They compare response curves, analytical derivatives, published tables and a collocation solution of the same equations. The collocation comparison distinguishes the full mesh range from the default and finer meshes. Its relative force error exceeds 0.001 on the coarsest discretisation. The default and finer meshes satisfy this limit. The Cowden profile comparison uses the C1 geometry because the available modulus profile extends only to 50 m.

The MATLAB comparisons read the supplied OpenPile curves and boundary-value solutions. To regenerate these two inputs, use a separate Python environment in the `pisa_model` folder. The numerical dependencies include OpenPile 1.0.2 and SciPy 1.17.1. For the common-grid comparison in Table S6, see [the reaction functions](conic/README.md). OpenPile 1.0.3 is evaluated at the same 3,936 abscissae as 1.0.2.

```text
python -m pip install -r requirements_reference.txt
python generate_openpile_reference.py
python independent_bvp_reference.py
```

These commands replace the two corresponding CSV files in `pisa_model/results`. Run the MATLAB comparisons again to use the regenerated curves.

## Load dependence and combined limits

- For Figure 22a and Table S35, run `python -B transition/transition.py` from this directory. The [load sweep](transition/README.md) covers 100 positive forces on each of two meshes. The shaded range uses paired differences within each update order.
- For Equation (17) and Tables S36 and S37, use `addpath('joint')` and then `joint_limits()` in MATLAB. Run `python -B joint/force_sampling.py` in a shell to count changes on shifted load grids. The commands `python -B joint/limits_midpoint.py` and `python -B joint/clay_midpoint.py` solve the first-order equations by implicit midpoint differences. See the [combined limits and reaction contributions](joint/README.md) for settings and outputs.
- Figure 22b uses the 1,536-interval solutions. The figure command reads the supplied tables. To plot new results, replace `transition/transition.csv` and `joint/joint_intervals.csv` in a working copy with the corresponding files from `outputs` before running `run_supplement('figures')`.
- For Figure 23, Equation (18), Equation (S51) and Tables S38–S41, run `python -B design/design.py` and, in MATLAB, `addpath('design')` followed by `wall_fem()`. See [reaction interactions and changes in the governing response](design/README.md). To render the figure with recomputed values, copy `wall_switches.csv` and `wall_limits.csv` from `outputs/design` into `design` in the working copy before running the figure command.
