# Load dependence of the leading soil reaction

From the folder containing `run_supplement.m`, run

```text
python -B transition/transition.py
```

The calculation uses Python 3.12.16 and NumPy 2.3.5. Up to six processes handle independent paths, with one BLAS thread per process. The program imports the element and soil laws in `response_analysis/clay_order.py` and reads `research_base/research/soil_profiles/offshore_profiles_0p05m.csv`. It writes six tables to `outputs/transition`. The tables supplied here use the same column names and units.

## Conditions

Clay D2 has an embedment of 35 m, a load height of 87.5 m and a wall thickness of 91 mm. Increasing the outer diameter from 8.75 m to 9.625 m at fixed wall thickness changes the thin-wall bending and shear stiffnesses in proportion to the diameter cubed and the diameter, respectively. The ground-level force and moment are H and −87.5 H in SI units. Each of the 40- and 80-element meshes uses four Gauss points per element. On each path of fixed geometry, 100 equal force increments lead from zero to the reference force of 21.8855724205542 MN. Each equilibrium starts from the preceding solution and uses full Newton steps with a scaled residual tolerance of 10⁻⁹ and at most 60 iterations.

Every table identifies the mesh by element count, the force fraction by H divided by the reference force, and the applied force in MN. The reaction symbols p, m, HB and MB denote distributed lateral force, distributed moment, toe shear and toe moment. A reduction in displacement is positive. All contributions retain their signs. The soil increment is the frozen displacement minus the updated displacement at the same applied force on the widened beam.

## Tables

| File | Quantities |
| --- | --- |
| `transition.csv` | One row per force and mesh. The original, frozen and updated ground displacements are v0, vF and vU in mm. The soil increment is `gap_mm`. The four `local_pct` fields give the contributions to the nominal soil derivative. The `integral_pct` fields give contributions to the soil increment from a simultaneous update of the four reaction diameters with 64 integration intervals. The order statistics give counts of first place (`wins`), means, minima and maxima of the 24 individual shares. The two `p_minus_m` fields give the extreme differences in percentage points within the same order. |
| `states.csv` | Ground displacement for each of the 16 mixed assignments of reaction diameter on the widened beam. The four bits of `mask` select p, m, HB and MB from least to most significant. A set bit indicates 9.625 m, a clear bit 8.75 m. Masks 0 and 15 give vF and vU. |
| `orders.csv` | Each of the 24 permutations visits five states. Subtracting the displacement after each switch from that before it gives the incremental reduction in mm. Each percentage uses the soil increment as its denominator. `leader` gives the largest contribution at full numerical precision. |
| `path.csv` | Ground displacement and four local reduction slopes at 65 equally spaced reaction diameters on the widened beam. Nodes 0 and 64 correspond to 8.75 and 9.625 m. |
| `integrals.csv` | Composite Simpson integrals on nested grids of 16, 32 and 64 intervals. Each integral is reported in mm and as a percentage of the soil increment. The signed closure percentage is 100 times the sum of the integrals divided by the direct soil increment, minus 100. |
| `terms.csv` | Components of the p and m reduction slopes at both endpoints of the simultaneous update on the widened beam. The two `cap_fraction` fields give the fraction of embedment at zero tangent, weighted by the Gauss integration lengths. |

## Slopes and normalisation

At fixed steel diameter, solve the transposed equilibrium tangent system for the adjoint of ground displacement. For each reaction c, the reduction slope (m/m) equals −g_c in the manuscript. It is the adjoint projection of the corresponding residual partial derivative at fixed state. Centred differences use a reaction diameter step of 0.000875 m. For the nominal local shares, both steel and reactions use 8.75 m and the denominator is the sum of the four reduction slopes. For the finite contributions, the steel diameter is 9.625 m throughout and each slope is integrated over the common reaction diameter Ds. The denominator for these shares is vF − vU.

For p, the direct derivative of the resistance scale is p/Ds. The displacement normalisation contributes −v(∂p/∂v)/Ds. For m in clay, the corresponding terms are 2m/Ds and zero because the normalised rotation is independent of Ds. Columns `direct` and `normalisation` contain their signed adjoint projections, in m/m. Subtracting both terms from the net projected derivative leaves the contribution of the depth-dependent coefficients up to finite-difference error. The quantity `p_offset_pct` is −100 times the normalisation term divided by the direct term for p.
