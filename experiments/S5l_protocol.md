# S5l protocol: the array decisions and the cell-level numbers of the final cells

Frozen before the smoke run. Plan: `experiments/S5l_config.json`; code: `experiments/S5l_final_arrays.py`, which uses the functions of `experiments/S5h_robust.py` unchanged.

Inputs, read only:
- the selection folder of the S5i run, `results/S5i_20261211_0436/sel`: the final U_n and M_{u,n} of the 48 groups (`selections.json`) and the array choices of the S5f rule on them, written by the S5i decide phase (`decision.json`);
- the clean layouts of S4s, S4x, S5f, S5e and of the S5i selection folder (`cells.json`, `area_um2`);
- the S5g run (`periphery.json`) and E6 `overhead.csv`, as in S5h;
- for the comparisons: the S5h run `results/S5h_20261211_0037` and the S5f run `results/S5f_20261210_1835`.

## Why
- S5i changed 30 of the 254 slots of S5f, and one slot has no co-design any more. The S5h classes and every number of the paper that comes from S5f or S5h describe cells that are no longer the final ones.
- The S5i decide phase recomputed the S5f labels on the final selections (Q1f and Q2f unchanged, eight Q3f labels of G lower). The S5h classes over the periphery box were not recomputed.

## What is done
- **Part A, the S5h rule on the final selections.** The plan of S5h with two changes: the selections and array choices are those of the S5i selection folder, and its layouts are added to the layout runs. Rule, boxes, classes, linear programs and grid are those of the S5h protocol, without change. The S5h-format output is written to `<run>/arrays/decision.json`.
- **Comparison with S5h.** For every group, dataset and table bound: the class over the full box (robust, possible, not possible) in S5h and here.
- **Part B, the cell-level numbers of the final cells.** From the array choices with the 8-bit table (the S5f headline point), for every distinct chosen pair (scenario, group, U node, M node): the layout area ratio r_cell = A(M)/A(U) and the largest M/U ratio of settling, search time and energy per search in the stored delay comparison. The same from the S5f run, and the cases whose chosen pair changed.

## Checks
- **R1l.** As R1h: at (T, M0, S) = (40 999.3216, 0, 0) and (51 249.152, 0, 0) the code reproduces the 480 stored array choices of the final selections with the 8-bit and the 10-bit table (U*, M*, r_eff within 1e-12 relative, no tie).
- **R2l.** As R2h on the full box; no two layouts of the same cell differ in area.
- **R3l.** The S5h independent check (`experiments/S5h_independent/s5h_independent_check.py`, written from the S5h protocol without reading `S5h_robust.py`), run on `<run>/arrays` with this plan as its `--config`.
- **R4l.** Part B: for every chosen pair the stored r_cell equals the ratio of the layout areas within 1e-12 relative, and the stored delay comparison of the choice equals that of the selection record of M_{u,n}.

The labels are written only if R1l, R2l and R4l pass. They stand only if R3l passes.

## Criteria (each scenario, table bound and dataset)
- **Q1l.** ARRAY_ADVANTAGE_ROBUST_k/24 and POSSIBLE_k/24 over the full box (the Q1h label on the final selections), with the counts of the other boxes and of the S5f rule at the 8-bit table.
- **Reported:**
  - the class transitions against S5h, and every case that changed;
  - the groups robust in every dataset, and in the three larger datasets (breast cancer, synthetic, digits);
  - the ten cases nearest to the boundary of the full box;
  - part B: quartiles of r_cell and of the delay ratio over the distinct chosen pairs, per scenario, final against S5f; the number of pairs with r_cell <= 0.80; the cases whose chosen pair changed; the Q1f and Q2f labels of both.

## Known before the freeze
- The S5i results, including the eight Q3f labels of G that fell (G shared: iris 7 -> 6, wine 20 -> 15, breast cancer 24 -> 23; G per feature column: 6 -> 5 and 13 -> 12).
- The S5h labels: robust over the full box, of 24, C shared: iris 0, wine 0, breast cancer 7, synthetic 10, digits 12; G shared: 0, 1, 19, 22, 24; one table per feature column: 0 everywhere.
- Dev runs in a scratch copy with the code of these files (smoke and full; arithmetic on stored records, 23 s):
  - R1l (960 comparisons), R2l (480 cases) and R4l (480 choices) passed; the S5h independent check with this plan passed on the output (3840 classes, 20 labels, no mismatch).
  - Robust counts over the full box: equal to S5h in every scenario, table bound and dataset.
  - Possible counts changed. 11 of the 480 cases changed class: 1 from not possible to possible (C W15|v2_b-0.5|0.2, wine, shared) and 10 from possible to not possible (G W15|linear|0.3 in iris shared and in five datasets per feature column; G W15|linear|0.2 synthetic per feature column; three G W15|v0.6 groups at 0.3 LSB, wine shared).
  - Groups robust in the three larger datasets with one shared table: C 7, G 19 (as S5h).
  - Part B: 78 distinct chosen pairs (S5f 80); r_cell median 0.661 (S5f 0.594), largest 1.489 (S5f the same); 74 pairs with r_cell <= 0.80 (S5f 76); delay ratio median 0.784, largest 0.993 (S5f the same).
  - The first dev run reported only the groups robust in every dataset (none, because no iris case is robust); the count over the three larger datasets, which S5h reported, was added.

## Not modelled
- As S5h: the periphery intervals of S5g are not bounds of every implementation; a re-selection with the periphery in the search is not made; periphery common to both nodes and the drivers of the divider current.
- Part B takes the delay comparisons stored by the selections (the S5a conditions and both drift ends); no new simulation.

## Record (after the freeze)
