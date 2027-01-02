# S6h protocol: Monte Carlo of the extracted final cells of S6d

Plan: `experiments/S6h_config.json`; code: `experiments/S6h_postlayout_mc.py`, which runs `S6b_postlayout_mc.py` unchanged except for the supply rule (`S6_replica_rule.py`).

## What is done
- The step of S6b for the final cells of the selections of S6d: same instances (1 to 100 of the pools, plus the nominal cell), batches, verify, read, transients and statistics.
- At the supply node with a nonlinear read, the branch supplies of the netlists and the pool evaluation use the replica voltage V*, a s(V*) = s(D), of S6d.
- A case that S6b holds with the same cell, temperature pair, read law and column, at the input remap or with the linear read, is taken from there.

## Criteria
- **Q1h, Q2h.** As Q1b and Q2b of S6b, per selection, over all its final cells: cases with an extracted error within 5 % of that of the pools on the same instances, and cells whose budget with the extracted error stays within its limit. A cell without a case is not held. **Q3h**: match-line decisions at ± 0.02 and ± 0.05 LSB as in Q3b. The labels are written only if the gate passes and every final cell has a case.

## Checks
- R1b, R2b, R3b and R5b of S6b, on the new cases; the inputs of R5b include the sign-off rounds of the selections.
- **R4h.** Independent check (`experiments/S6h_independent/`), written without reading the code of this step or of S6b.

## Amendment 1 (2026-12-28, 10:25 JST; before any run on the selections of S6d)
- To limit the run time, the run takes one pair per scenario, target and node of the baseline instead of every chosen pair (`--pairs typical`): the two cells that most groups of that slot choose together, in the group where the larger of their two sign-off budgets is largest. Ties go to the smaller area ratio. The rule uses the stored selection only.
- Selection: `results/S6d_uniform_each_20261226_1500`. The rule gives eight pairs with 13 different cells. They stand for 33 of the 58 chosen pairs of groups and cells. In a slot at the input remap all groups choose the same two cells; at the supply node four to six of 10 to 12 do.
- The independent check derives the pairs with its own version of the rule (`S6d_independent/typical_pairs.py`).
- The labels Q1h to Q3h are over these cells.

## Amendment 2 (2026-12-29, 13:55 JST; after the runs on the typical pairs)
- **Every chosen pair of both final selections** (`--pairs all`): `results/S6d_uniform_each_20261228_1929` and `results/S6d_decoupled_each_20261227_0815`, with their later rounds (S6d, amendment 4) where cells exceed their limit. The labels are then over all final cells; those over the typical pairs stay in the Record as a first sample.
- Results of the earlier runs are used again where cell, read law, conditions, pools and settings are the same (`take-over`, compared by content and by the SHA-256 of the pools).
- A match-line transient in which ngspice stops converging is run again with the same time step to half its end. The decisions are read at about a third of the full end. On a finished case the two ends give the same voltages (128 decisions, difference 0). The cases concerned carry `transients_to_half_end`.

## Not modelled
- As in S6b. The replica loop is ideal.

## Record (after the freeze)

### 2026-12-28: `results/S6h_20261228_1024` (typical pairs of `S6d_uniform_each_20261226_1500`; run 2026-12-28, 15:40 to 17:05 JST)
- 13 cells in 16 cases (cell, read law and temperature pair of its sign-off); four cases come from S6b, which holds the same cells at the input remap, twelve were run here. No failed case.
- Checks: R1b to R3b and R5b pass (nominal bounds within 0.0003 LSB of the levels). R4h: 125,046 values, 0 differ; three cases with three instances each simulated again, largest deviation of a bound 4.4e-5 LSB. The field `final_pairs` of the plan counts the selections that hold a cell, not its pairs; the check had expected the pairs. No decision reads it.
- **Q1h: `EXTRACTED_AGREES_15/16`.** The error of the extracted cell over that of its pools lies between 0.995 and 1.056, median 1.001 (1.003 over the twelve cases run here).
- **Q2h: `BUDGET_HELD_11/13_CELLS`.** Two cells are above their limit:
  - M dac_remap 0.2 k8 INV_Sn2 0.84/2.8 (G, 0.2 LSB, ff 85 > -40 °C, 1.98 V): 0.979 of the limit on the pools, 1.030 (1.009 to 1.052) with the extracted error, a budget of 0.206 LSB instead of 0.2 (the error of the cell alone is 0.200 LSB). It is also the case with the ratio 1.056. This cell is the co-design cell of ten of the twelve groups of G at 0.2 LSB at the input remap (W15), at 0.471 of the area of the baseline; the target is missed there by 3 %, while the limit of the baseline is 0.22 LSB. The groups do not lose their advantage without it: the final pair of S5p for the same baseline (M dac_remap 0.2 k8 INV_Sx2 1.68/4, 0.778 of the area) has a ratio of 1.000 and 0.81 of its limit in S6b.
  - U supply 0.3 k56 INV_Sn8 3.143/1.1225 (G, 0.2 LSB): 0.997 on the pools, 1.001 (0.999 to 1.003).
- **Q3h: `DECISION_AGREES_4096/4096`** at 0.02 LSB and at 0.05 LSB.

| cells | cells / cases | ratio, lower branch | ratio, upper branch | ratio of the case: min, median, max | largest difference of an instance and level (LSB) | largest budget over limit: pools, extracted |
|---|---|---|---|---|---|---|
| U, input remap | 3 / 4 | 0.999-1.000 | 0.999-1.001 | 0.999, 0.999, 1.001 | 0.004 | 0.990, 0.990 |
| U, supply node | 3 / 4 | 1.000-1.002 | 1.001-1.005 | 1.001, 1.003, 1.005 | 0.011 | 0.997, 1.001 |
| M, input remap | 3 / 4 | 1.000-1.000 | 1.000-1.056 | 1.000, 1.002, 1.056 | 0.124 | 0.979, 1.030 |
| M, supply node | 4 / 4 | 0.999-1.000 | 0.995-1.011 | 0.995, 1.003, 1.011 | 0.030 | 0.950, 0.950 |

- As in S6b the difference comes from the upper branch, whose inverter has devices with several fingers in the layout and one merged device in the pools; the lower branch agrees within 0.2 %.

### 2026-12-28: `results/S6h_20261228_2046` (typical pairs of `S6d_uniform_each_20261228_1929`, the selection after the round of amendment 4 of S6d; run 2026-12-28, 20:46 to 21:18 JST)
- The same eight slots with 13 cells in 16 cases. Four cases come from S6b as before, nine from the first run (same cell, read law, temperature pair, pools and budget terms; `cases_taken_over.json`), three were run here: the new co-design cell, and two cells of the slot G, 0.2 LSB, supply, whose typical pair now stands in the group with the linear read. All checks pass; R4h: 125,049 values, 0 differ.
- **Q1h: `EXTRACTED_AGREES_16/16`**, ratios from 0.995 to 1.034. **Q2h: `BUDGET_HELD_13/13_CELLS`**, the largest budget with the extracted error is 0.990 of the limit. **Q3h: `DECISION_AGREES_4096/4096`** at 0.02 LSB and at 0.05 LSB.
- The new co-design cell, M dac_remap 0.2 k8 INV_Sn4 0.84/2.8, has 0.929 of its limit on the pools and 0.958 (0.943 to 0.973) with the extracted error; its ratio of 1.034 is again the largest.
- These are the cells of the typical pairs. The new baseline of the round (U supply 0.3 k64 INV_Sn4 3.36/1.2, one group) and the other final cells were not simulated after extraction.

### 2026-12-29: `results/S6h_20261228_2019` (every chosen pair of `S6d_decoupled_each_20261227_0815`; run 2026-12-28, 20:20, and 2026-12-29, 13:49 to 20:51 JST)
- All 39 cells of the 51 pairs (23 baselines, 16 co-design cells) in 52 cases (cell, read law and temperature pair of its sign-off). Four cases come from the first run (same cell, read law, temperature pair, pools and budget terms; `cases_taken_over.json`), 48 were run here.
- Checks: R1b to R3b and R5b pass (nominal bounds within 0.0005 LSB of the levels). R4h: 537,142 values, 0 differ. In one case (h013) one transient stopped converging and was run to half its end.
- **Q1h: `EXTRACTED_AGREES_52/52`.** Ratios from 0.960 to 1.020, median 1.000.
- **Q2h: `BUDGET_HELD_38/39_CELLS`.** All 16 co-design cells stay within their limit, the largest budget is 0.990. One baseline is above it: U supply 0.2 k16 INV_Sn4 3.36/1.2 (G, 0.3 LSB, 0.6 V read law), 0.999 of the limit on the pools and 1.012 (1.008 to 1.016) with the extracted error. It is the baseline of one group, which gets a further round (S6d, amendment 4).
- **Q3h: `DECISION_AGREES_13310/13310` at 0.05 LSB, `DECISION_AGREES_13302/13310` at 0.02 LSB.** The eight differences are one baseline, U supply 0.2 k8 INV_Sn4 3.143/1.1225 (ff, 1.62 V, read at -40 °C), at the upper bound of levels 14 and 15 in all four instances: 0.02 LSB outside the bound the match line is still 5 to 50 mV above the reference (0.81 V) when the reference row crosses it. The bound seen by the transient is there between 0.02 and 0.05 LSB from the static one. The limit of this cell is 0.33 LSB, and its budget with the extracted error is 0.964 of it.

| cells | cells / cases | ratio, lower branch | ratio, upper branch | ratio of the case: min, median, max | largest difference of an instance and level (LSB) | largest budget over limit: pools, extracted |
|---|---|---|---|---|---|---|
| U, input remap | 3 / 3 | 1.000-1.000 | 0.999-1.000 | 0.999, 1.000, 1.000 | 0.002 | 0.984, 0.983 |
| U, supply node | 20 / 25 | 0.998-1.011 | 0.995-1.018 | 0.995, 1.001, 1.018 | 0.044 | 0.999, 1.012 |
| M, input remap | 3 / 4 | 1.000-1.000 | 1.000-1.003 | 1.000, 1.000, 1.003 | 0.018 | 0.941, 0.941 |
| M, supply node | 13 / 20 | 0.998-1.000 | 0.960-1.020 | 0.960, 1.000, 1.020 | 0.049 | 0.995, 0.990 |

### 2026-12-30: `results/S6h_20261229_1349` (every chosen pair of `S6d_uniform_each_20261228_1929`; run 2026-12-29, 20:51, to 2026-12-30, 03:04 JST)
- All 47 cells of the 58 pairs (23 baselines, 24 co-design cells) in 60 cases. Four cases come from S6b, nine from the runs on the typical pairs (`cases_taken_over.json`), 47 were run here.
- Checks: R1b to R3b and R5b pass (nominal bounds within 0.0007 LSB of the levels). R4h: 577,756 values, 0 differ. In one case (h020) one transient was run to half its end. One baseline (U supply 0.3 k10 INV_Sn2 1.3282/0.4743) has two clean layouts in the folders of the plan, equal except for their time stamp; the check had expected the first and now accepts the second when it draws the same.
- **Q1h: `EXTRACTED_AGREES_60/60`.** Ratios from 0.994 to 1.034, median 1.002.
- **Q2h: `BUDGET_HELD_44/47_CELLS`.** Three cells are above their limit, each of them near it already on the pools:
  - M dac_remap 0.3 k2 INV_Sn4 0.84/2 (G, 0.2 LSB, read laws of 0.6 V and 1 V; two groups): 0.998 on the pools, 1.018 (1.014 to 1.022) with the extracted error.
  - U supply 0.15 k112 INV_Sn12 4.4449/1.5875 (G, 0.2 LSB; one group): 0.998 and 1.002 (0.999 to 1.005).
  - U supply 0.3 k40 INV_Sn4 2.6563/0.9487 (G, 0.3 LSB; one group): 0.994 and 1.001 (1.000 to 1.003).
- They get a further round (S6d, amendment 4). The largest budget of the other cells is 0.994 (co-design) and 0.999 (baseline).
- **Q3h: `DECISION_AGREES_15358/15358`** at 0.02 LSB and at 0.05 LSB.

| cells | cells / cases | ratio, lower branch | ratio, upper branch | ratio of the case: min, median, max | largest difference of an instance and level (LSB) | largest budget over limit: pools, extracted |
|---|---|---|---|---|---|---|
| U, input remap | 3 / 4 | 0.999-1.000 | 0.999-1.001 | 0.999, 0.999, 1.001 | 0.004 | 0.990, 0.990 |
| U, supply node | 20 / 25 | 0.998-1.002 | 0.994-1.009 | 0.994, 1.002, 1.009 | 0.016 | 0.998, 1.002 |
| M, input remap | 5 / 6 | 1.000-1.001 | 1.000-1.034 | 1.000, 1.004, 1.034 | 0.079 | 0.998, 1.018 |
| M, supply node | 19 / 25 | 0.999-1.000 | 0.994-1.020 | 0.994, 1.004, 1.020 | 0.041 | 0.989, 0.994 |

### 2026-12-30: `results/S6h_20261230_0322` (every chosen pair of `S6d_decoupled_each_20261230_0208`, the selection after its round of amendment 4 of S6d)
- All 37 cells (22 baselines, 15 co-design cells) in 50 cases. All of them were simulated for the first selection (`S6h_20261228_2019`) and are taken over. The new baseline of the round, U supply 0.2 k8 INV_Sn4 3.7566/1.3416, has no co-design cell against it and is therefore in no pair; it was not simulated. All checks pass; R4h: 516,292 values, 0 differ.
- **Q1h: `EXTRACTED_AGREES_50/50`**, ratios from 0.960 to 1.020. **Q2h: `BUDGET_HELD_37/37_CELLS`**, the largest budget with the extracted error is 0.999 (baseline) and 0.990 (co-design) of the limit. **Q3h:** 12798 of 12798 decisions agree at 0.05 LSB, 12790 at 0.02 LSB (the baseline named in the record of `S6h_20261228_2019`).

### 2026-12-30: `results/S6h_20261230_0429` (every chosen pair of `S6d_uniform_each_20261230_0305`, the selection after its second round of amendment 4 of S6d; run 2026-12-30, 04:29 to 05:04 JST)
- All 47 cells (23 baselines, 24 co-design cells) in 60 cases: four from S6b, 53 taken over from the runs before, and the three new cells of the round. All checks pass; R4h: 577,744 values, 0 differ.
- **Q1h: `EXTRACTED_AGREES_60/60`**, ratios from 0.994 to 1.034. **Q2h: `BUDGET_HELD_47/47_CELLS`**, the largest budget with the extracted error is 0.994 (co-design) and 0.999 (baseline) of the limit. **Q3h: `DECISION_AGREES_15358/15358`** at 0.02 LSB and at 0.05 LSB.
- The new cells, on the pools and with the extracted error: M dac_remap 0.3 k4 INV_S 1.2/2 0.940 and 0.952 (0.945 to 0.958); U supply 0.15 k128 INV_Sn12 4.7518/1.6971 0.976 and 0.982; U supply 0.3 k48 INV_Sn2 2.9098/1.0392 0.979 and 0.978.
- With `S6h_20261230_0322` every cell in the pairs of both final selections (84 cell entries, 110 cases) stays within its limit after extraction. A baseline without a pair is not among them; on 2027-01-02 two of these were found above their limit (records below).

### 2027-01-01: `results/S6h_20270101_0809` and `results/S6h_20270101_1252` (every chosen pair of the uniform selection of the form `life`, before and after its round of amendment 4 of S6d)
- 54 cells (24 baselines, 30 co-design cells) in 66 cases: four from S6b, 45 taken over from the runs on the form `each`, 17 simulated here; the second run simulates one case. All checks pass; R4h: 640,334 values in each run, 0 differ.
- **Q1h: `EXTRACTED_AGREES_66/66`** in both, ratios from 0.980 to 1.034.
- **Q2h:** `BUDGET_HELD_53/54_CELLS` in the first run. M dac_remap 0.3 k2 INV_Sn4 0.84/2 reaches 1.017 of its limit (95 % interval 1.013 to 1.021; 0.997 on the pools). It had exceeded before, at other read conditions (`S6h_20261229_1349`). After the round **`BUDGET_HELD_54/54_CELLS`**, at most 0.994 (co-design) and 0.999 (baseline) of the limit.
- **Q3h: `DECISION_AGREES_16894/16894`** at 0.02 LSB and at 0.05 LSB.

### 2027-01-02: `results/S6h_20270102_0431` and `results/S6h_20270102_0932` (every chosen pair of the decoupled selection of the form `life`, before and after its round of amendment 4 of S6d)
- First run: 45 cells (28 baselines, 17 co-design cells) in 56 cases: one from S6b, 47 taken over from earlier runs, eight simulated here. Second run: 46 cells (28 and 18) in 57 cases, three of them simulated here. All checks pass; R4h: 569,107 and 579,443 values, 0 differ.
- **Q1h: `EXTRACTED_AGREES_56/56` and `57/57`**, ratios from 0.960 to 1.023 (second run 1.018).
- **Q2h:** `BUDGET_HELD_43/45_CELLS` in the first run. Two baselines exceed: U supply 0.2 k8 INV_Sn4 3.7566/1.3416 (G, W15, v0.6_b+0.5, 0.3 LSB) at 1.007 of its limit (95 % interval 1.004 to 1.009; 1.000 on the pools) and U supply 0.3 k8 INV_Sn4 3.7566/1.3416 (G, W15, v2_b-0.5, 0.2 LSB) at 1.010 (1.005 to 1.015; 0.989 on the pools). After the round **`BUDGET_HELD_46/46_CELLS`**, at most 0.990 (co-design) and 0.999 (baseline) of the limit.
- **Q3h:** 14,590 of 14,590 decisions agree at 0.05 LSB, 14,582 at 0.02 LSB (before the round 14,334 of 14,334 and 14,326; the same baseline as in `S6h_20261228_2019`).
- The first of the two baselines had come into `S6d_decoupled_each_20261230_0208` by the round of 2026-12-30, in no pair and therefore not simulated (record of `S6h_20261230_0322`). Amendment 6 of S6d takes both out there as well.

### 2027-01-02: `results/S6h_20270102_1321` (every chosen pair of `S6d_decoupled_each_20270102_0922`, the selection after the round of amendment 6 of S6d)
- All 39 cells (23 baselines, 16 co-design cells) in 52 cases: 51 taken over from `S6h_20270102_0932` and `S6h_20261230_0322`, one simulated here. All checks pass; R4h: 537,102 values, 0 differ.
- **Q1h: `EXTRACTED_AGREES_52/52`**, ratios from 0.960 to 1.020. **Q2h: `BUDGET_HELD_39/39_CELLS`**, at most 0.999 (baseline) and 0.990 (co-design) of the limit. **Q3h:** 13,310 of 13,310 decisions agree at 0.05 LSB, 13,302 at 0.02 LSB.
