# S5h protocol: the array decisions over the periphery box

Frozen before the smoke run. Plan: `experiments/S5h_config.json`; code: `experiments/S5h_robust.py`.

Inputs, read only:
- the S5f run `results/S5f_20261210_1835`: U_n and M_{u,n} of the 48 groups (`selections.json`) and its array choices (`decision.json`);
- the clean layouts of S4s, S4x, S5e and S5f (`cells.json`, `area_um2`);
- the S5g run named in the plan: the box of the node-specific periphery (`periphery.json`);
- E6 `overhead.csv`: the five array sizes.

## Why
- The array decisions of S5c, S5e and S5f use one table area and no area at the supply node. S5g replaces these by intervals, and the S5f table lies below the table interval.
- A decision that depends on where the periphery falls inside the intervals is not a result. This plan separates the decisions that hold over the whole box from those that do not.

## Rule
- Selections: the S5f records, unchanged. No new search.
- Point of the box: p = (T, M0, S), the areas of one rewritable table, one fixed map and the supply-line DACs.
- Cost of an array of N cells of a design with layout area A, with c table copies (1 shared, or one per feature column):
  - input remap: N A + c T;
  - supply node: N A + c M0 + S.
- At a point p, as in S5e and S5f:
  - U* is the cheapest U_n;
  - M* is the cheapest M_{u,n} for the node u of U*;
  - r_eff = cost(M*) / cost(U*).
- Ties: where two designs cost the same, both count. A statement "at every point" must hold for both.
- Boxes:
  - **full**: T in [T_lo, T_hi], M0 in [0, M0_hi], S in [0, S_hi];
  - **external supplies**: as full with S = 0;
  - **low corner** and **high corner**: the single points (T_lo, 0, 0) and (T_hi, M0_hi, S_hi).
- Classes of a group, dataset and table bound over a box:
  - **robust**: r_eff <= 0.80 at every point;
  - **possible**: r_eff <= 0.80 at some point.
- Evaluation, exact up to the tolerance of the linear programs:
  - For a baseline node u, the points where U_u is the cheapest form a convex region (the box cut by a half-space).
  - There, r_eff <= 0.80 means min_n [cost(M_{u,n}) - 0.80 cost(U_u)] <= 0, a minimum of functions linear in p.
  - Its largest value over the region is a linear program (maximize t with t <= every function). Its smallest value is the smallest of one linear program per n.
  - robust: the largest value is <= 0 in every non-empty region, and every non-empty region has a co-design.
  - possible: the smallest value is <= 0 in some region.

## Checks
- **R1h.** At (T, M0, S) = (40 999.3216, 0, 0) and (51 249.152, 0, 0) the code reproduces the 480 S5f choices with the 8-bit and the 10-bit table: U*, M* and r_eff (1e-12 relative), with no tie.
- **R2h.** For every group, dataset and table bound on the full box:
  - on a grid of 9 x 9 x 9 points (corners included), evaluated directly with the rule: a robust case has no grid point above 0.80, and a case that is not possible has none at or below 0.80;
  - the points returned by the linear programs, evaluated directly, lie in their region and give the reported value.
  - No two layouts of the same cell differ in area.
- **R3h.** Independent check, written from this protocol without reading `S5h_robust.py`: the classes of every case over the four boxes and the labels, by its own method.

The labels are written only if R1h and R2h pass. They stand only if R3h passes.

## Criteria (each scenario, table bound and dataset)
- **Q1h.** ARRAY_ADVANTAGE_ROBUST_k/24 and POSSIBLE_k/24 over the full box.
- **Reported:**
  - the counts for the other three boxes and the S5f count;
  - per case the worst and best values with their points, and the largest and smallest r_eff on the grid;
  - which groups are robust in every dataset.

## Known before the freeze
- The S5g intervals: T [50 528, 145 299], M0 [0, 39 097], S [0, 105 772] um^2.
- S5e post hoc 1: with an area charged to the supply node, the C decisions of iris and wine fall first; the large arrays change little.
- The S5f decisions (Q3f).
- Dev run in a scratch copy with the code of these files and the S5g run `results/S5g_20261211_0031` (before its independent check): R1h (960 comparisons) and R2h (480 cases) passed. Counts seen (robust over the full box, of 24):
  - C, one shared table: iris 0, wine 0, breast cancer 7, synthetic 10, digits 12; one table per feature column: 0 in every dataset;
  - G, one shared table: iris 0, wine 1, breast cancer 19, synthetic 22, digits 24; one table per feature column: 0 in every dataset.

## Not modelled
- As S5g: the intervals are not bounds of every implementation.
- A re-selection with the periphery in the search (the S5f records are kept).
- Periphery common to both nodes, and the drivers of the divider current.

## Record (after the freeze)
