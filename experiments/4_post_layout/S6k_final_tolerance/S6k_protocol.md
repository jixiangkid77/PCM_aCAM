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

## Record
Main run `results/S6k_20270102_1552`, all conditions of the four selections (188, 165, 221 and 188). The run was stopped once and went on from the finished selections. Gate passed: R1k within 2.3e-16; R2k 0.1161 and 0.1815 LSB per meV; R3k pool error 0, data-line term within 0.07 %; R5k 112 conditions that S5s also holds, 56,889 values, no difference; R6k all four selections confirmed. Independent check (`independent_check.json`; A, B and the flags of C for every condition, C from the pools for 40 conditions per selection): 153,529 values, 0 differ.

| selection | set | conditions | within at r = 0.0025 / 0.005 / 0.011 / 0.02 | the same, one-sided | tolerated r: min / median / max | tolerated spread (meV): min / median / max | span at 15 meV (K): min / median / max |
|---|---|---|---|---|---|---|---|
| uniform, `each` | all | 188 | 188 / 188 / 175 / 125 | 188 / 181 / 98 / 56 | 0.0060 / 0.0242 / 0.0842 | 0.10 / 0.61 / 2.32 | 0.8 / 3.3 / 12.2 |
| uniform, `each` | U | 94 | 94 / 94 / 85 / 45 | 94 / 90 / 33 / 25 | 0.0060 / 0.0193 / 0.0842 | 0.14 / 0.46 / 2.32 | 0.8 / 2.8 / 12.2 |
| uniform, `each` | M | 94 | 94 / 94 / 90 / 80 | 94 / 91 / 65 / 31 | 0.0062 / 0.0269 / 0.0662 | 0.10 / 0.71 / 2.04 | 0.9 / 3.7 / 9.7 |
| decoupled, `each` | all | 165 | 165 / 163 / 149 / 112 | 163 / 152 / 92 / 54 | 0.0045 / 0.0226 / 0.0770 | 0.06 / 0.71 / 2.38 | 0.3 / 3.3 / 11.4 |
| decoupled, `each` | U | 94 | 94 / 92 / 81 / 49 | 92 / 84 / 41 / 19 | 0.0045 / 0.0203 / 0.0770 | 0.06 / 0.39 / 2.38 | 0.3 / 2.6 / 11.2 |
| decoupled, `each` | M | 71 | 71 / 71 / 68 / 63 | 71 / 68 / 51 / 35 | 0.0057 / 0.0382 / 0.0765 | 0.09 / 0.77 / 2.05 | 0.9 / 5.1 / 11.4 |
| uniform, `life` | all | 221 | 221 / 221 / 200 / 144 | 221 / 206 / 104 / 59 | 0.0060 / 0.0220 / 0.0842 | 0.10 / 0.54 / 2.32 | 0.8 / 3.3 / 12.2 |
| uniform, `life` | U | 94 | 94 / 94 / 85 / 45 | 94 / 90 / 33 / 25 | 0.0060 / 0.0193 / 0.0842 | 0.14 / 0.46 / 2.32 | 0.8 / 2.8 / 12.2 |
| uniform, `life` | M | 127 | 127 / 127 / 115 / 99 | 127 / 116 / 71 / 34 | 0.0062 / 0.0237 / 0.0662 | 0.10 / 0.55 / 2.04 | 0.9 / 3.3 / 9.7 |
| decoupled, `life` | all | 188 | 188 / 186 / 173 / 134 | 186 / 176 / 111 / 63 | 0.0045 / 0.0226 / 0.0770 | 0.06 / 0.69 / 2.38 | 0.3 / 3.4 / 11.4 |
| decoupled, `life` | U | 94 | 94 / 92 / 81 / 49 | 92 / 84 / 41 / 19 | 0.0045 / 0.0203 / 0.0770 | 0.06 / 0.39 / 2.38 | 0.3 / 2.6 / 11.2 |
| decoupled, `life` | M | 94 | 94 / 94 / 92 / 85 | 94 / 92 / 70 / 44 | 0.0063 / 0.0327 / 0.0765 | 0.10 / 0.74 / 2.05 | 0.9 / 4.3 / 11.4 |

"Within" counts the budget of the cell with the estimate centred in its step. The span is the largest distance between programming and read temperature at which a spread of 15 meV still fits.

| selection | set | -0.3 %/K: own pair | every factor, linear read | nonlinear read | both | 0.2 eV: own pair | every factor | replica minus array (K), -0.3 %/K: min / median |
|---|---|---|---|---|---|---|---|---|
| uniform, `each` | all | 123/188 | 9/32 | 41/156 | 50/188 | 10/188 | 0/188 | 0.53 / 2.4 |
| uniform, `each` | U | 70/94 | 4/16 | 14/78 | 18/94 | 10/94 | 0/94 | 0.53 / 2.0 |
| uniform, `each` | M | 53/94 | 5/16 | 27/78 | 32/94 | 0/94 | 0/94 | 0.55 / 2.8 |
| decoupled, `each` | all | 109/165 | 6/28 | 39/137 | 45/165 | 10/165 | 0/165 | 0.36 / 2.4 |
| decoupled, `each` | U | 60/94 | 2/16 | 18/78 | 20/94 | 10/94 | 0/94 | 0.36 / 2.2 |
| decoupled, `each` | M | 49/71 | 4/12 | 21/59 | 25/71 | 0/71 | 0/71 | 0.98 / 4.1 |
| uniform, `life` | all | 142/221 | 8/39 | 41/182 | 49/221 | 10/221 | 0/221 | 0.53 / 2.3 |
| uniform, `life` | U | 70/94 | 4/16 | 14/78 | 18/94 | 10/94 | 0/94 | 0.53 / 2.0 |
| uniform, `life` | M | 72/127 | 4/23 | 27/104 | 31/127 | 0/127 | 0/127 | 0.55 / 2.4 |
| decoupled, `life` | all | 130/188 | 7/33 | 46/155 | 53/188 | 10/188 | 0/188 | 0.36 / 2.4 |
| decoupled, `life` | U | 60/94 | 2/16 | 18/78 | 20/94 | 10/94 | 0/94 | 0.36 / 2.2 |
| decoupled, `life` | M | 70/94 | 5/17 | 28/77 | 33/94 | 0/94 | 0/94 | 0.98 / 3.6 |

- **Q1k, update threshold.** At the threshold of the selections (0.0025) every condition is within. At 0.005 every condition of both uniform selections is, and 163 of 165 (`each`) and 186 of 188 (`life`) of the decoupled ones. The two that are not are baselines that end at 1.0004 and 1.0005 of their limit: `U|supply|0.3|8|INV_Sn2|2.3759|0.8485` (C, 0.2 LSB, read at 1 V, update tolerated 0.0045) and `U|supply|0.15|32|INV_Sn12|4.7518|1.6971` (G, 0.2 LSB, read at 0.6 V, 0.0045). No co-design cell is over at 0.005. Every cell of both designs tolerates an update threshold of 0.0044; the co-design cells tolerate 0.0057. At 0.02 the co-design cells hold more often than the baselines: 80 of 94 against 45 of 94 with uniform baselines and 63 of 71 against 49 of 94 with decoupled ones (`each`).
- **Q2k, activation-energy spread.** No condition tolerates 15 meV; the largest spread held is 2.4 meV, the median 0.5 to 0.7 meV. At 15 meV the budget holds temperature spans of 0.3 to 12 K.
- **Q3k, temperature factor.** With -0.3 % per K on every device, 9 of 32 linear-read conditions are within at every factor of their scenario (uniform, `each`) and 6 of 28 (decoupled, `each`); over both reads 50 of 188 and 45 of 165. At the own temperature pair 123 of 188 and 109 of 165 are within. With the Arrhenius factor of 0.2 eV no condition is within at every factor; at the own pair 10 conditions are, baselines at the input remap in scenario C with the pair 27 to 85 °C, where the conductance grows by a factor of 3.5. Every condition tolerates a factor of 1.25 upward on the grid.
- **The three statements of S5s.** For the uniform selections all three carry over with the counts above. For the decoupled selections (ii) and (iii) carry over, and (i) is rewritten: every condition is within its budget at an update threshold of 0.0025, and all but two baselines are at 0.005.
- **Consequences.** No selection, pair or class changes: the selections use the threshold of 0.0025, at which every budget is met. The requirement that follows for the device is the one of S5s: the conductance of the PCM must be stable against temperature, or the references must follow it; a spread of the activation energy of 15 meV does not fit into the budget of a single cell at the temperature steps of the scenarios (58 K and more).
