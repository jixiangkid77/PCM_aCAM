# S5t protocol: the array decisions and the cell-level numbers of the final cells of S5p

Frozen before the smoke run. Plan: `experiments/S5t_config.json`; code: `experiments/S5t_final_arrays.py`, which uses the functions of `experiments/S5h_robust.py` and the code of `experiments/S5l_final_arrays.py` unchanged, apart from the loop of part A (below).

Inputs, read only:
- the selection folders of the confirmed S5p runs of both forms, `results/S5p_each_20261216_1142/sel` and `results/S5p_life_20261216_1441/sel`: the final U_n and M_{u,n} of the 48 groups (`selections.json`) and the array choices of the S5f rule on them, written by the S5p decide phase (`decision.json`);
- the clean layouts of S4s, S4x, S5f, S5e, of the S5i selection folder and of the S5p selection folder of the form (`cells.json`, `area_um2`);
- the S5g run (`periphery.json`) and E6 `overhead.csv`, as in S5h and S5l;
- for the comparisons: the S5l run `results/S5l_20261211_1619` and the selection folder of the S5i run.

## Why
- S5l gave the S5h classes over the periphery box and the cell-level numbers for the final selections of S5i. S5p chose the co-design cells again with the leakage condition. Under the form `each` the cheapest baseline of 149 of the 480 array cases (8-bit table) has no co-design cell any more; under `life`, of 3. The classes and the cell numbers of S5l describe cells that are no longer the final ones.
- S5p reported the array choices at the point of the S5f rule (Q1p). The classes over the periphery box were not recomputed.

## What is done
- **Part A, the S5h rule on the final selections of each form.** The plan of S5l with two changes: the selections and array choices are those of the S5p selection folder, and its layouts are added to the layout runs. Rule, boxes, classes, linear programs and grid are those of the S5h protocol, without change. By that rule a non-empty region whose baseline has no co-design cell makes the case not robust, and it does not make it possible. The S5h-format output is written to `<run>/arrays/decision.json`.
- **The loop of part A.** It is the loop of S5l (`part_a`) with one difference. S5l compared every stored array choice with a chosen co-design cell and its r_eff. A stored choice without a co-design cell has the status `no_M` and holds neither; the loop here reads it as such in R1t, and the count of the S5f rule in the labels (r_eff at most 0.80 with the 8-bit table) does not count such a case. Everything after the loop is the S5l code: the comparison of the classes, part B and the decision.
- **Comparison with S5l.** For every group, dataset and table bound: the class over the full box (robust, possible, not possible) in the S5l run and here.
- **Part B, the cell-level numbers.** From the array choices with the 8-bit table, for every distinct chosen pair (scenario, group, U node, M node): the layout area ratio r_cell = A(M)/A(U) and the largest M/U ratio of settling, search time and energy per search in the stored delay comparison. The same from the final selections of S5i, and the cases whose choice changed: a case counts as changed if its chosen cells (U, M) or its r_cell differ, and a case that lost its co-design cell counts. A case without a co-design cell has no pair. Quartiles are those of the S5l code (n, smallest, quartiles by linear interpolation, largest).
- **Names in the files.** The S5l code writes its own format. In `decision.json` of a run, `against_s5h` is the comparison with the S5l run and `s5f` stands for the final selections of S5i; `run_info.json` names the experiment S5l and holds the hashes of the S5l and S5h files. `decision_s5t.json` holds the checks and labels of this step and the hashes of its own plan and code. `config_used.json` is the plan that the S5h functions and the S5l code read: the S5h keys of this plan, `smoke_groups`, `compare`, `s5f_run` (the selection folder of the form) and `layout_runs` with that folder added.
- **Nearest to the boundary** (as the S5l code has it): per case the largest value, over the non-empty regions of the full box that have a co-design cell, of the worst-point margin in um^2; the ten cases with the smallest absolute value. Cases with the same value at the tenth place are not told apart.
- **Reference run** (form `s5i`): the plan of S5l itself through this code, for R5t.
- **Smoke.** The groups W15|linear|0.2 and W14|nonlinear|0.3 of both scenarios (40 cases). The code writes labels for a smoke as for a main run; they are not read.

## Checks
- **R1t.** As R1l: at (T, M0, S) = (40 999.3216, 0, 0) and (51 249.152, 0, 0) the code reproduces the 480 stored array choices with the 8-bit and the 10-bit table: U*, and either M* and r_eff (within 1e-12 relative, no tie) where a co-design cell is chosen, or no co-design cell where the stored status is `no_M`.
- **R2t.** As R2l on the full box; no two layouts of the same cell differ in area.
- **R3t.** The S5h independent check (`experiments/S5h_independent/s5h_independent_check.py`, written from the S5h protocol without reading `S5h_robust.py`; unchanged), run on `<run>/arrays` with `config_used.json` of the run as its `--config`. It has no smoke mode (S5l Record): on a smoke run it evaluates all 48 groups and reports the cases that the run does not hold, and the labels, as differences; of a smoke only its classes on the cases of the run are read.
- **R4t.** As R4l: for every case with a chosen co-design cell (8-bit table) the stored r_cell equals the ratio of the layout areas within 1e-12 relative, and the stored delay comparison of the choice equals that of the selection record of M_{u,n}.
- **R5t.** The reference run reproduces the stored S5l run: `arrays/decision.json` and `decision.json` equal field for field, numbers within 1e-12 relative, dates left out. This shows that the loop of this step is the loop of S5l where every case has a co-design cell. The gate of the reference run is R1t, R2t, R4t and R5t; it writes no labels.
- **R6t.** At the start: the S5p run is of the form, is confirmed, and passed its gate and R7p, R8p, R10p and R11p; the S5l run passed its gate and R3l.
- **R7t.** Independent check of what this step adds and of part B (`experiments/S5t_independent/s5t_independent_check.py`, written without reading `S5t_final_arrays.py`, `S5l_final_arrays.py` or `S5h_robust.py`): the array choices of every case from the stored choices of the S5p decide phase (status, U, M, r_eff, the cases without a co-design cell); the class changes against the S5l run from the two stored outputs; part B from the selections, the layout areas and the stored delay records (pairs, r_cell, delay ratios, quartiles, changed cases); the groups robust in every dataset and in the three larger ones; the labels and the entries of `decision_s5t.json`.

The labels are written only if R1t, R2t, R4t and R6t pass. They stand only if R3t and R7t pass and the reference run passes R5t.

## Criteria (each form, scenario, table bound and dataset)
- **Q1t.** ARRAY_ADVANTAGE_ROBUST_k/24 and POSSIBLE_k/24 over the full box (the Q1h label on the final selections of S5p), with the counts of the other boxes and of the S5f rule at the 8-bit table. Counts with no pass mark, as in S5h and S5l.
- **Reported:**
  - the class transitions against S5l, and every case that changed, with the cases that have no co-design cell;
  - the groups robust in every dataset, and in the three larger datasets (breast cancer, synthetic, digits);
  - the ten cases nearest to the boundary of the full box;
  - part B: quartiles of r_cell and of the delay ratio over the distinct chosen pairs, per scenario, against the final selections of S5i; the number of pairs with r_cell at most 0.80; the cases whose chosen pair changed.
- **What the restatement says.** The array-level statement of the paper is the one of the form `each` (the main rule of S5p). Where its robust counts over the full box are lower than those of S5l, the difference is the price of the leakage condition at array level, and it is stated as such next to the cell-level result of S5p. The form `life` is reported as the trade-off reading.

## Known before the freeze
- S5l (Record of its protocol): robust over the full box, of 24, with one shared table: C iris 0, wine 0, breast cancer 7, synthetic 10, digits 12; G 0, 1, 19, 22, 24; one table per feature column: 0 everywhere. Groups robust in the three larger datasets: C 7, G 19. 78 distinct chosen pairs, r_cell median 0.661, 74 at most 0.80; delay ratio median 0.784, largest 0.993.
- S5p (Record of its protocol): Q1p of the form `each` REDUCED in C at 0.2 and 0.3 LSB and in G at 0.2 LSB, HOLDS in G at 0.3 LSB; array cases with a co-design cell 86, 61, 84 and 100 of 120; 52 chosen pairs (`each`) and 70 (`life`).
- Dev runs (2026-12-18; their folders are removed before the freeze):
  - The S5l code itself on the selection folder of the `each` run stopped at the first case without a co-design cell: its comparison of R1l looks up the co-design cell of the stored choice. This led to the loop of this step.
  - Reference run: R5t without a difference (480 cases); 12 s.
  - `each`: R1t (960 comparisons), R2t (480 cases) and R4t (331 cases with a chosen co-design cell) passed. Cases without a co-design cell: 149 with the 8-bit and 150 with the 10-bit table (C W15|v2_b-0.5|0.3, digits, shared: the cheapest baseline is at the input remap with the 8-bit table and at the supply node with the 10-bit table). The S5h independent check on the output passed (480 cases, 3840 classes, 20 labels), as it did on the output of `life` and of the reference run.
    - Robust over the full box, of 24, one shared table: C iris 0, wine 0, breast cancer 7, synthetic 9, digits 10; G 0, 1, 9, 11, 20; one table per feature column: 0 everywhere. Possible: C 3, 3, 14, 12, 10; G 8, 11, 15, 21, 20.
    - 112 of the 480 cases changed class against S5l: 84 from possible to not possible, 16 from robust to not possible, 12 from robust to possible. Groups robust in the three larger datasets with one shared table: C 7, G 9 (S5l 7 and 19).
    - Part B: 52 distinct chosen pairs, r_cell median 0.672, largest 0.797, all 52 at most 0.80; delay ratio median 0.760, largest 0.957. 400 of the 480 cases changed their choice against the final selections of S5i; 149 of them lost the co-design cell.
  - `life`: R1t (960), R2t (480) and R4t (477) passed; 3 cases without a co-design cell (both tables). Robust, one shared table: C 0, 0, 7, 10, 10; G 0, 1, 9, 13, 23; possible: C 3, 7, 19, 16, 16; G 11, 15, 18, 24, 24. 76 cases changed class (54 possible to not possible, 16 robust to possible, 6 robust to not possible). Groups robust in the three larger datasets: C 7, G 9. Part B: 70 pairs, r_cell median 0.672, 69 at most 0.80 (largest 0.892); delay ratio median 0.760, largest 0.969; 338 cases changed their choice, 3 lost the co-design cell.
  - Smoke-kind run of `each`: 40 cases, 23 without a co-design cell; R1t (80), R2t (40) and R4t (17) passed. The S5h independent check on it: the 320 classes of the 40 cases agree; the 440 cases that the run does not hold and the 20 labels are reported as differences, as expected of a smoke.
  - R6t with the two S5p runs exchanged in the plan fails, as it should (form of the source against the form asked for).
  - Nothing in the plan was changed after seeing these values.
- The independent check (R7t) was written from this protocol, the plan and the stored dev runs before the freeze. On the four dev runs it compares 21848 (`each`), 22549 (`life`), 2379 (smoke) and 68454 (reference, with R5t) values; none differs. Planted changes on scratch copies: 25 by its writer and 4 of mine each failed at the planted place (among them a choice set from none to a number and back, a transition count, a removed changed case, an r_cell, a quartile, a label in each of the three files, a gate flag, a flag of a row, the status of a case without a co-design cell); 3 changes of an order that the protocol does not fix and a changed date of the reference run passed, as they should.
  - Its questions about this text led to: the keys of `config_used.json`, the quartile convention, when a case counts as changed, the definition of the cases nearest to the boundary, the wording of R4t, the names in `run_info.json`, the labels of a smoke and the gate of the reference run.

## Not modelled
- As S5h and S5l: the periphery intervals of S5g are not bounds of every implementation; a re-selection with the periphery in the search is not made; periphery common to both nodes and the drivers of the divider current.
- Part B takes the delay comparisons stored by the selections; no new simulation.
- The forest accuracy and the leakage of the cells (S5q, S5r). The array advantage is an area statement; S5r gives what the leakage costs in accuracy for the pairs of both forms.

## Record (after the freeze)
