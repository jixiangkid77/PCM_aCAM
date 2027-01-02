# S6i protocol: the final cells of S6d on new mismatch instances

Plan: `experiments/S6i_config.json`; code: `experiments/S6i_new_instances.py` (pool builder of S4q, evaluation of S5i, supply rule of S6d).

## Why
- From S5i on, a cell whose error in its device pool exceeds the budget is rejected, and the search takes the next one. All pools use the same 2000 draws. The pool that ends a search is then no longer an independent sample of the chosen cell, and its error is biased to the low side.

## What is done
- Every final cell gets pools of 2000 new instances (another base seed) at the temperature pair of its largest budget, for every column and target that a pair of the array choice uses. Error, compensation terms, drift factor and limit are those of the sign-off. Resamples: `default_rng([seed, 0])` for the new and `[seed, 1]` for the old instances, the same for every case.

## Criteria (fixed before the run)
- **Q1i.** `HELD_<n>/<N>_CELLS`: cells whose budget on the new instances stays at or below its limit in all their uses. Reported with it: the cells whose 95 % interval (2000 resamples of the instances) lies above the limit, the cells above one within the interval, the largest budget, and the median ratio of new to old error for each design. A cell above its limit stays in the results and is named with the amount.
- How to read it: with 2000 instances the relative standard error of an error is 1.3 to 1.7 %, so a budget of up to about 1.03 is compatible with a cell at its limit; only an interval above one says more. All cells share the same new instances, so the cells are not independent trials. The bias in question is estimated at below one per cent (a simple simulation with a standard error of 1.5 % and evenly spread budgets). The median ratio is uncertain by about 3.5 %, so it can show a large bias only.

## Checks
- **R1i.** The evaluation on the old pools gives the stored sign-off errors (1e-9 LSB). **R1q** of S4q for every new pool. **R3i.** Sign-off records and old pools unchanged. All final cells bind at one year; the plan stops otherwise. The label stands only if these pass.
- **R2i.** Independent check (`experiments/S6i_independent/`), written without reading the code of this step.

## Amendment 1 (2026-12-28, 10:25 JST; before any run on the selections of S6d)
- To limit the run time, the run takes one pair per scenario, target and node of the baseline instead of every chosen pair (`--pairs typical`): the two cells that most groups of that slot choose together, in the group where the larger of their two sign-off budgets is largest. Ties go to the smaller area ratio. The rule uses the stored selection only.
- Selection: `results/S6d_uniform_each_20261226_1500`. The rule gives eight pairs with 13 different cells. They stand for 33 of the 58 chosen pairs of groups and cells. In a slot at the input remap all groups choose the same two cells; at the supply node four to six of 10 to 12 do.
- The independent check derives the pairs with its own version of the rule (`S6d_independent/typical_pairs.py`).
- Q1i is over these cells. With 13 cells the median ratio of new to old error is less certain than stated above; it can only show a large bias.

## Amendment 2 (2026-12-29, 13:55 JST; after the runs on the typical pairs)
- **Every chosen pair of both final selections** (`--pairs all`): `results/S6d_uniform_each_20261228_1929` and `results/S6d_decoupled_each_20261227_0815`, with their later rounds (S6d, amendment 4) where cells exceed their limit. The labels are then over all final cells; those over the typical pairs stay in the Record as a first sample.
- Results of the earlier runs are used again where cell, read law, conditions, pools and settings are the same.

## Record (after the freeze)

### 2026-12-28: `results/S6i_20261228_1023` (typical pairs of `S6d_uniform_each_20261226_1500`; run 2026-12-28, 16:43 to 18:25 JST)
- 13 cells in 16 uses (cell, column and limit), 31 pools of 2000 new instances. Checks: R1i (the old instances give the stored errors) 0 deviation, R1q and R3i pass. Independent check: 2301 values, 0 differ; devices of six pools simulated again.
- **Q1i: `HELD_13/13_CELLS`.** Every cell stays within its limit in all its uses, the largest budget is 0.978 of the limit (sign-off: 0.997). From sampling alone one cell above the limit would be expected (0 to 4). The upper end of the 95 % interval is above the limit in three of the 16 uses, all of baselines (1.002 to 1.007).
- The median ratio of the error on the new instances to that on the old ones is 0.982 for the baselines (95 % interval of the median 0.948 to 1.025) and 0.986 for the co-design cells (0.959 to 1.018); the single ratios run from 0.968 to 0.996 and from 0.967 to 1.030. A selection that had fitted itself to its instances would show a ratio above one; there is no sign of it, and none of a difference between the designs. The new instances are common to all cells, so the ratios below one are one draw, not 16.
- The cell that S6h finds above its limit after extraction has 0.979 on the old and 0.968 on the new instances: the excess comes from the extracted inverter, not from the pools.

### 2026-12-30: `results/S6i_20261230_0429` (every chosen pair of the final selections `S6d_uniform_each_20261230_0305` and `S6d_decoupled_each_20261230_0208`; run 2026-12-30, 05:22 to 13:51 JST)
- All 47 and 37 cells of the two selections (76 different ones) in 188 uses (cell, column and limit), 183 pools of 2000 new instances; 29 pools come from the first run (same transistors, condition and seed; `pools_taken_over.json`), 154 were built here.
- Checks: R1i (the old instances give the stored errors) 0 deviation, R1q and R3i pass. Independent check: 15,944 values, 0 differ; devices of nine pools simulated again. Two of its tests were changed. It had expected the pools of the sign-off in the folder of the last round; the plan names some in the folder of an earlier one, with the same bytes. And it had asked that a quadratic form of the draws gives every divider current within 0.2 standard deviations; for the shortest dividers (0.42/0.7 and 1.3282/0.4743) it misses the tails by up to 0.42, while it explains at least 0.9993 of the variance in every pool. The instances that are furthest away are now simulated again; they agree within 2.3e-6 in ln I.
- **Q1i: `HELD_46/47_CELLS` (uniform), `HELD_34/37_CELLS` (decoupled).** Three different cells are above their limit on the new instances, each by less than its sampling error:

| cell | limit (LSB) | budget over limit: sign-off | new instances (95 % interval) |
|---|---|---|---|
| U supply 0.15 k32 INV_Sn12 4.7518/1.6971 (decoupled) | 0.22 | 0.999 | 1.007 (0.989 to 1.026) |
| M supply 0.3 k4 INV_Sn2 0.6/1 (both selections) | 0.2 | 0.977 | 1.004 (0.974 to 1.035) |
| M supply 0.3 k8 INV_Sn4 1.2/1.4 (decoupled) | 0.2 | 0.981 | 1.003 (0.976 to 1.031) |

- From sampling alone two of the 76 cells would be expected above their limit (0 to 21). On the 4000 instances of both samples together one is.
- The median ratio of the error on the new instances to that on the old ones is 0.987 for the baselines (95 % interval of the median 0.956 to 1.018; single ratios 0.968 to 1.031) and 0.990 for the co-design cells (0.967 to 1.020; 0.967 to 1.038). The searches have not fitted themselves to their instances, and the designs do not differ in this.

### 2027-01-02: `results/S6i_20270102_1322` (every chosen pair of `S6d_decoupled_each_20270102_0922`, the selection after the round of amendment 6 of S6d)
- 39 cells in 100 uses and 100 pools: 96 pools are those of `S6i_20261230_0429` (`pools_taken_over.json`), four were built here for the two new cells. R1i, R1q and R3i pass. Independent check: 8596 values, 0 differ; devices of six pools simulated again.
- **Q1i: `HELD_36/39_CELLS`.** The three cells above their limit are those of the table above, each within its sampling error. The new pair holds: U supply 0.15 k16 INV_Sn12 2.9098/1.0392 at 0.991 of its limit (95 % interval 0.964 to 1.017) and M supply 0.15 k16 INV_Sn4 0.84/2 at 0.956 (0.933 to 0.979).
- The median ratio of the error on the new instances to that on the old ones is 1.005 for the baselines and 0.994 for the co-design cells.
