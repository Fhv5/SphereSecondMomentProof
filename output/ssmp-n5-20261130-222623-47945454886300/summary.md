# SSMP five-sphere verification report

Requested branches: both. General critical-system coverage: 87/91; status: unresolved.
Five-sphere minimum result: five_sphere_value_and_equality_closed. General critical-system coverage and the minimum conclusion are recorded separately.
Leaf exclusions use the spatial five-sphere argument. The analytic family exclusion and exact/outward moment comparisons are recorded separately from general solver coverage.

Planar candidates are interval objects; duplicate angular boxes are retained. Spatial objects use exact algebraic distance keys.

| graph6 | Leaf exclusion | Planar | Spatial | Retained candidates | First-order pending |
| --- | --- | --- | --- | ---: | ---: |
| ``D?{`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``DBc`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``D@{`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``Dh_`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``Dx_`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``DbW`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``DjW`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``D]o`` | — | covered 1/1 | covered 8/8 | 0 | 0 |
| ``DF{`` | — | covered 1/1 | covered 7/7 | 0 | 0 |
| ``DJc`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``Db[`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``DJ{`` | excluded_from_local_minima | — | — | 0 | 0 |
| ``D`{`` | — | covered 1/1 | unresolved 4/8 | 2 | 2 |
| ``Dhc`` | — | covered 1/1 | covered 9/9 | 1 | 0 |
| ``Dlc`` | — | covered 1/1 | covered 8/8 | 1 | 0 |
| ``Djs`` | — | covered 1/1 | covered 7/7 | 2 | 0 |
| ``D]w`` | — | covered 1/1 | covered 7/7 | 0 | 0 |
| ``Df{`` | — | covered 1/1 | covered 6/6 | 0 | 0 |
| ``Dl{`` | — | covered 1/1 | covered 6/6 | 1 | 0 |
| ``Dn{`` | — | covered 1/1 | covered 5/5 | 1 | 0 |

## Pending cases
- g6-44607b-rank3-regular-minor1: special_treatment_required; positive algebraic dimension; complex-system decomposition unresolved; minimum excluded by prop:family
- g6-44607b-rank3-regular-minor2: special_treatment_required; positive algebraic dimension; complex-system decomposition unresolved; minimum excluded by prop:family
- g6-44607b-rank3-regular-minor3: special_treatment_required; positive algebraic dimension; complex-system decomposition unresolved; minimum excluded by prop:family
- g6-44607b-rank3-regular-minor4: special_treatment_required; positive algebraic dimension; complex-system decomposition unresolved; minimum excluded by prop:family

## Minimum-candidate verdicts

Connected minimum-candidate comparison: candidate_comparison_closed. Global result: five_sphere_value_and_equality_closed. Equality: unique_triangular_bipyramid_orbit.
Candidate decisions test second order before moment comparison. Any moment comparison uses exact linear algebraic roots or outward rational interval endpoints.
For graph6 ``D`{``, Proposition `prop:family` in `proof/five-sphere-results.tex` excludes every admissible critical realization by a feasible second variation of `-12/5`; positive-dimensional general-solver cases remain recorded separately.

| graph6 | Minimum route | Minimum verdict | General solver | Citation |
| --- | --- | --- | --- | --- |
| ``D?{`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``DBc`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``D@{`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``Dh_`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``Dx_`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``DbW`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``DjW`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``D]o`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``DF{`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``DJc`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``Db[`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``DJ{`` | spatial_leaf_proposition | excluded_from_local_minima | — | prop:leaves |
| ``D`{`` | analytic_critical_family | excluded_from_local_minima | unresolved | prop:family |
| ``Dhc`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``Dlc`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``Djs`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``D]w`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``Df{`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``Dl{`` | planar_and_spatial_search | excluded_from_global_minimum | covered | — |
| ``Dn{`` | planar_and_spatial_search | target_candidate | covered | — |

## Isolated-root decisions

| graph6 | Search | Second order | Minimum verdict | Moment relation |
| --- | --- | --- | --- | --- |
| ``DF{`` | first_order_discarded | not_applicable | excluded_by_first_order | not_needed |
| ``D`{`` | first_order_pending | not_applicable | excluded_by_family_proposition | not_needed |
| ``D`{`` | first_order_pending | not_applicable | excluded_by_family_proposition | not_needed |
| ``Dhc`` | candidate | negative_direction | excluded_by_second_order | not_needed |
| ``Dlc`` | candidate | negative_direction | excluded_by_second_order | not_needed |
| ``Djs`` | candidate | negative_direction | excluded_by_second_order | not_needed |
| ``Djs`` | candidate | negative_direction | excluded_by_second_order | not_needed |
| ``Df{`` | first_order_discarded | not_applicable | excluded_by_first_order | not_needed |
| ``Dl{`` | candidate | negative_direction | excluded_by_second_order | not_needed |
| ``Dn{`` | candidate | rolling_rigid | attains_target | equal |

The equality record checks the nine-contact pattern, rank three, the exact moment and all nine positive algebraic multipliers; rigidity and disconnected equality follow from `prop:target` and `thm:five-sphere-global` in the same manuscript.
Per-case and per-candidate decisions: `case-verdicts.tsv`, `candidate-verdicts.tsv`, and `minimum-verdicts.toml`.
