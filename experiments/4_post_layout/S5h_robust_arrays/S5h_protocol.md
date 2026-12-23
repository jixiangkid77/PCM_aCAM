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

### Run
- Frozen at commit e5619f5, after the S5g run and before its independent check had returned. The independent check (R3h) was written without reading `S5h_robust.py`.
- Smoke run `results/S5h_20261211_0037_smoke` (W15|linear|0.2, C and G): R1h (40 comparisons) and R2h (20 cases) pass.
- Main run `results/S5h_20261211_0037` (arithmetic on stored records; linear programs with scipy 1.18.1, HiGHS). Its labels equal those of the dev run.

### Checks
- R1h passes: 960 comparisons at the two S5f points, no mismatch and no tie.
- R2h passes: 480 cases, no violation; no layout conflict.
- R3h passes (`independent_check.json`):
  - method: exact rational arithmetic and vertex enumeration of the cut boxes, without a linear-programming solver;
  - 480 cases, 3840 classes (4 boxes x robust and possible) and 20 labels: no mismatch;
  - R1h repeated: 960 comparisons, no mismatch;
  - the stored worst and best values differ from the exact ones by at most 1.9e-9 um^2;
  - the check fails as it should on a perturbed copy (one class and one label changed).
- Nearest to the boundary (value relative to the baseline array cost at the point): 2.9e-4.
  - G W15 linear 0.3, synthetic, one shared table: not robust by +176 um^2 at T_hi with M0 + S = 37 344 um^2, in the region of the supply-node baseline. With one table copy M0 and S have the same weight, so the point is not unique: `decision.json` stores (T_hi, 0, 37 344) and the independent check (T_hi, 37 344, 0).
  - No value is exactly 0, so the inclusive threshold decides no case.

### Decisions
- Q1h, groups of 24: robust over the full box; in brackets, possible.

| set | table copies | iris | wine | breast cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | one shared | 0 (8) | 0 (11) | 7 (19) | 10 (16) | 12 (16) |
| C | one per feature column | 0 (8) | 0 (8) | 0 (8) | 0 (8) | 0 (8) |
| G | one shared | 0 (12) | 1 (24) | 19 (24) | 22 (24) | 24 (24) |
| G | one per feature column | 0 (6) | 0 (6) | 0 (6) | 0 (18) | 0 (16) |

### Reported
- The other boxes are in the labels: robust with external supplies (S = 0), the two corner points, and the S5f count with the 8-bit table.
  - With S = 0 the robust counts of one shared table are: C 0, 0, 7, 10, 15 and G 0, 5, 19, 22, 24 (iris, wine, breast cancer, synthetic, digits).
- An array advantage that holds over the whole box exists only with one shared table and the three larger arrays.
  - G: 19 groups are robust in breast cancer, synthetic and digits alike; all 24 in digits (largest r_eff on the grid 0.40-0.69).
  - C: 7 groups are robust in all three, all at 0.2 LSB (the six W15 v1 and v0.6 groups and W15 v2_b+0); 12 in digits (largest r_eff 0.70-0.79).
- No decision of iris, and none with one table per feature column, holds over the box. Where S5f counted 6-13 such groups, the count depends on where the periphery falls.
- C, digits, one shared table, the 12 groups that are not robust:
  - 8 are not possible either (r_eff 0.805-0.971 on the grid);
  - 4 (W15 linear and v2 at 0.3 LSB) reach 0.61 on the grid where the supply-node baseline is the cheapest, and 0.815-0.817 at large T where the baseline moves to the input remap.
- The S5f table (40 999 um^2) lies below T_lo, so the S5f counts are not a point of this box. At the low corner the counts are close to them (C 8, 8, 14, 16, 16; G 7, 19, 23, 24, 24).
- Per case, `decision.json` (`rows`) holds the worst and best values with their points for every region, and the largest and smallest r_eff on the grid.

### Wording of this protocol (found by the independent check)
- The label lists counts "external supplies", "low corner", "high corner" and "S5f" without saying which class and which table. They are the robust counts of those boxes, and the S5f count with the 8-bit table (r_eff <= 0.80). Only this reading reproduces the labels.
- N is the `cells` column of E6 as stored (a rounded decimal for three datasets). With exact thirds no class changes.
- At the supply node S is not multiplied by the number of table copies. R1h cannot test this, because M0 = S = 0 at its points.

### Limitations
- As in the protocol and in S5g: the box is made of two concrete table netlists, a multiplexer ROM and the outline of a published DAC layout. It is not a bound of every implementation, and a decision called robust here is robust over this box only.
- The selections are those of S5f. A search with the periphery in the cost could choose other cells.

### Post hoc (after the decisions; not part of the plan)
- **The other published outline of the DAC** (`S5h_posthoc_dac_outline.py`, `posthoc_dac_outline.json`).
  - The author's repository of the 8-bit DAC holds a LEF with a larger outline than the copy pinned for S5g (15 770.3 against 13 221.5 um^2; see the S5g Record).
  - With S_hi = 2 x 4 x 15 770.3 = 126 162 um^2 and the rest of the box unchanged, the script first reproduces the 480 S5h classes of the full box, and then finds no class that changes: the robust and possible counts of Q1h are the same.
