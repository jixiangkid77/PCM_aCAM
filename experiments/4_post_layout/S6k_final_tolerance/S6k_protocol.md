# S6k protocol: what the final cells of S6d tolerate (the step S5s on the cells chosen with the replica rule)

Plan: `experiments/S6k_config.json` and, unchanged, the thresholds and device options of `experiments/S5k_config.json`; code: `experiments/S6k_tolerance.py`; independent check: `experiments/S6k_independent/s6k_independent_check.py`. Frozen before the main run.

Inputs, read only: the four final selections of S6d (`S6d_uniform_each_20261230_0305`, `S6d_decoupled_each_20270102_0922`, and in the form `life` `S6d_uniform_life_20270101_1235`, `S6d_decoupled_life_20270102_0742`) with the conditions of their last round, model values, terms and device pools; `results/S5s_each_20261218_0953` for a comparison.

## Why
- S5s gave three tolerances of the final cells of S5p: the update threshold of the compensation, the activation-energy spread in the cell budget (the book-keeping of S4t), and a temperature factor common to all PCM devices. S6d replaced these cells: the replica rule at the supply node, one guard of 1.0, finer co-design dividers, and a second kind of baseline. The statements of S5s describe cells that are no longer the final ones.
- It is a restatement on the new cells, not a new question. No selection is repeated.

## What is done
For every condition of the last round of a selection (a cell with scenario, error column, limit and binding pair), as in S5k and S5s:
- **A, update threshold.** The compensation holds the drift estimate of its last update until the estimate has changed by r. Budget values at r = 0.0025, 0.005, 0.011 and 0.02, with the held estimate centred in its step or one-sided, for the model (every pair of the scenario) and the pool (binding pair), and the largest r that the budget holds.
- **B, activation-energy spread.** The spread of the activation energy of single devices that the room in the budget holds if it is charged to the cell (15 sigma / k |1/T_R - 1/T_P| times the rms of G_l / dG), smallest over all points, and the smallest temperature span at 15 meV.
- **C, temperature factor.** A factor f on the conductance of every PCM device, references included, at the binding pair in the pools. The compensation follows the product a f. Grid of 0.5 to 2; the factor of two device options (projected PCM with -0.3 % per K; Arrhenius with 0.2 eV) at the own pair and at every pair of temperatures of the scenario. A point counts as within if the budget is at or below L, the share of usable levels does not fall by more than 0.005, and the line voltage stays 50 mV below its supply.
- **What differs from S5s.** Guard 1.0 at both nodes. At the supply node with a nonlinear read the PCM gets the replica voltage V* with a f s(V*) = s(D), in the pool evaluation and in the line voltage. Range values of supply rows come from the run alone.
- **Reading.** Counts and quartiles over all conditions of a selection, per design, per design and node, per scenario and design. The definitions are those of S5k.

## Checks
R1k: at the update threshold of the selections (0.0025) the budget values are the stored ones, within 1e-9, and the limiting point at the tolerated r and spread sits at L. R2k: the activation-energy term per meV against S4t, within 1e-3 LSB. R3k: with f = 1 the pool error is the stored one, within 1e-12 LSB, and the data-line term within 2 %. R4k: the independent check; every condition for A, B and the flags of C, 40 conditions per selection for C from the pools. R5k: conditions at the input remap that S5s also holds have its values, within 1e-9 (the replica rule does not act there). R6k: the selections are confirmed, and passed their gate and their own check.

## Criteria
Counts without a pass mark, per selection, as in S5s:
- **Q1k:** conditions within the budget per update threshold (centred). **Q2k:** conditions that tolerate 15 meV. **Q3k:** linear-read conditions within at every factor of their scenario for -0.3 % per K.
- **The three statements of S5s** carry over to a selection if over all its conditions (i) every one is within at r = 0.0025 and at 0.005, (ii) none tolerates 15 meV, (iii) none is within at every Arrhenius factor and fewer than half are for -0.3 % per K. Where one does not hold, the statement is rewritten with the counts of this step. The numbers to quote are those of this step in any case.

## Known before the freeze
- S5s, form `each`, 144 conditions: 144, 144, 128 and 94 within at the four thresholds; tolerated r at least 0.0057, median 0.029; tolerated spread 0.09 to 2.3 meV; 41 of 144 within at every factor for -0.3 % per K, none for the Arrhenius factor.
- The budgets of the selections use up to 0.9987 of the limit at r = 0.0025 (S6d). Some baselines of S6d sit closer to their limit than those of S5p, so that statement (i) at r = 0.005 may fail for a few conditions.
- Two smokes (folders not kept): 4 conditions per selection, then the first condition of every design, node and read law, 8 per selection. All checks pass, the independent check included (10,331 values, 0 differ); three planted changes were each seen. In the second smoke all 32 conditions are within at r = 0.005, none tolerates 15 meV, and the criteria hold. The criteria are those of S5s and were not changed.

## Not modelled
Everything listed in S5s and S5k: the binding pair only in the pools, a factor common to all devices only, no temperature dependence of the drift, no read disturb. The error of the extracted cells (S6h) is not in the budget values.
