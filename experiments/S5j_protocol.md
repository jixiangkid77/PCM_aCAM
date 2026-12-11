# S5j protocol: forests on the final cells - accuracy of baseline and co-design cells, and what the cell error costs

Frozen before the smoke run. Plan: `experiments/S5j_config.json`; code: `experiments/S5j_system.py`.

Inputs, read only:
- the S5i run `results/S5i_20261211_0436`: the final selections, their conditions (cell, error column, limit, binding pair) and the device pools (2000 instances per cell and PVT point);
- E4 and E5: datasets, forest construction, device draws, the AIHWKit PCM statistics, the replica estimate;
- the evaluation functions of E4 (`CellModel`), S4p (`forest_2`), S4r (`s_of`) and S5i (`levels_any`).

## Why
- **The cell targets are not tied to the system.** The cells are sized for 0.2 and 0.3 LSB. With the AIHWKit PCM statistics the bound error at one year is 1.42-1.46 LSB rms (S4n, S4p), and the S4p Record notes that the forest accuracy hardly reflects the cell error. The records do not say what a cell error of a given size costs, at this PCM noise or at a lower one. A reader cannot tell whether the targets are needed, conservative or irrelevant.
- **The forests were run on cells that were replaced.** S4n, S4p and S4q ran forests on their selections. S4v, S5e, S5f and S5i changed the selections.
- **Equal accuracy is assumed.** The area comparison of baseline (U) and co-design (M) cells takes for granted that both give the same accuracy. This was not shown for the final cells, and U is allowed a 10 % larger error.
- **The activation-energy spread was held against the cell budget.** S4t added the device-to-device spread of the PCM activation energy to the cell budget and found no design at the literature value of 15 meV. That result stands: no cell sizing compensates the spread. But the spread does not depend on any transistor, like programming noise, drift spread and read noise, and those were never in the cell budget. This plan keeps the cell budget for the terms a cell design controls and reports what the spread costs at system level, next to the other PCM terms and next to the cell error. This is a change of book-keeping against S4t, made here in the open.

## Definitions
- **Units.** A unit is one forest with one device draw: (dataset, split seed, device seed). 5 datasets, split seeds 0-9, 6 device seeds: 300 units. (E5 used split seeds 0-2 with 20 device seeds. Ten forests per dataset cover the choice of forest and test set better at the same cost.)
- **Reference.** The CAM with exact 4-bit bounds (level 15 of the 14-level encoding digital, as S4n). Accuracy loss: reference accuracy minus accuracy, in percent points. Changed predictions: share of the test inputs whose label differs from the reference.
- **PCM settings.**
  - `unif`: uniform drift (exponent 0.049), compensation factor a_hat = a. The setting of the budget.
  - `s` (0, 0.25, 0.5, 1): the AIHWKit statistics with the random parts scaled by s: programming noise, spread of the drift exponent, read noise. The mean drift exponent keeps its dependence on the state. s = 1 is the model of E4. a_hat comes from 1024 replicas (the reference setting of S1 and S5f), drawn with the E5 replica streams and scaled the same way.
  - `1+eaX`: s = 1, and an activation-energy spread of X meV (5, 15) between the programming and the read temperature of the pair, as in S4t: every conductance is multiplied by exp(zeta), zeta normal with sigma = (X meV / k) |1/T_R - 1/T_P|, on the bounds and on the replicas (new streams). At 15 meV sigma is 0.094 for 27 -> 85 C, 0.167 for 27 -> -40 C and 0.261 for 85 -> -40 C; it is zero for a pair with equal temperatures. The replica estimate then carries a sampling error of about sigma / 32, common to the bounds of a unit.
- **Ideal cell.** A linear cell without mismatch: bound x_id = (G / a_hat - g_lo) / (g_hi - g_lo), with G the PCM conductance now of a device programmed to the nominal target. Under `unif` it is the reference by construction. Without an activation-energy spread it is the same for every cell, because all cells share the conductance window; with one it depends on the temperatures of the pair.
- **Cell error.** For a final cell at its binding pair (programming on the pool of P, read on the pool of R, references of R): x_dev from the pool instance of each bound, with the same PCM draws applied to its programmed conductance. The cell error of a bound is x_dev - x_id. It contains the interaction of the cell with the PCM draws (the draws act on a target that absorbed the mismatch, and the cell maps a conductance change through its own slope).
  - Linear read: `CellModel.targets` and `theta_eff`, as `forest_2` of S4p.
  - Nonlinear read (s(V) = V0 sinh(V / V0)): threshold verify and read as in S5i, per bound; the PCM draws act on the conductance at D.
- **Error scale kappa.** Bounds x_id + kappa (x_dev - x_id). kappa = 0 is the ideal cell, kappa = 1 the cell itself (x_dev), kappa > 1 the same error pattern enlarged. This is a proxy: a smaller cell simulated again can have another level profile. Two things stand next to it:
  - **Gaussian error.** An independent normal error of 0.1 to 1.0 LSB rms on the bounds of the ideal cell, at every PCM setting. It answers what an unstructured error of a given size costs, without any cell.
  - **Real cells.** The final cells have different errors. Their added values at kappa = 1, binned by their error, are compared with the map read at the same error.
- **Parts of the cell error** (Part B, one year, `unif` and s = 1, kappa 1, 2, 4). Each replaces the cell error:
  - level mean: the mean over the 2000 pool instances per branch type and level under uniform drift (what every bound of a level shares at the pair);
  - rest: the cell error minus the level mean;
  - shuffled: the cell errors permuted among the bounds of the same branch type and level within the unit (same values, no link to the PCM draws or to the place in the forest);
  - Gaussian: independent normal with the rms of the unit's cell error per branch type.
- **Slot.** A chosen cell in its role: (scenario, group, U at node u) or (scenario, group, M at node n against the U of node u).
- **Statistics.**
  - A mean is the mean over the datasets of the mean over the splits of a dataset (all device seeds). Differences are paired by unit (same forest, same PCM draws).
  - Intervals: percentile, 2000 resamples of the splits within each dataset, every split with all its device seeds. They cover the choice of forest and test set among ten and the device draws, roughly (ten clusters).
  - A negative added loss is not a benefit of the cell. Bound errors act as dither on the 4-bit reference and can raise the accuracy (S4n; Known before the freeze). It is reported as no measurable cost.
  - Every added loss is also given without digits. In digits every test input sits exactly on a bound level (pixels at 0 and 1), so an error of any size flips those comparisons. This matters under `unif`; with PCM noise the ideal cell already has it.

## What is done
- **Part A, every final condition** (cell, error column, limit, binding pair): one year; `unif`, s = 0.25, s = 1 and `1+ea15`; kappa 0 and 1.
- **Part B, the map**: one day and one year; `unif`, s = 0.25, 0.5, 1, `1+ea5`, `1+ea15`; kappa 0, 0.5, 1, 2, 3, 4; and the parts.
  - Cells: every condition of the groups W15|linear|0.2 and W15|linear|0.3 (both scenarios, U and M), and the M conditions at the supply node of W15|v1_b+0.5|0.3.
  - A Part B condition supplies its Part A values from the same job.
- **The ideal cell**, per encoding: t0, 1 h, 1 d, 30 d, 1 y; `unif` and s = 0, 0.25, 0.5, 1; and the Gaussian error at one day and one year. Also the share of exact ties between test inputs and bounds per forest.
- Derived, per Part B cell and pooled over cells (mean over the cells per unit; all cells, per limit, U and M per target, per temperature pair):
  - added loss and added changed predictions against kappa, with the cell error in LSB (kappa times the forest rms of the cell error under `unif`, unclipped bounds, the larger branch type; the rms under the setting itself is given next to it);
  - the tolerable error for an added loss of 0.1, 0.25 and 0.5 pp: first crossing of the mean, linear between grid values, with the interval of the resampled curves; beyond the grid it is given as beyond the grid;
  - the equivalent time at one day: the time at which the ideal cell loses as much as the cell does at one day, by interpolation in log time (only where the ideal-cell loss does not decrease over the stored times). At one year it is not defined, because no later time is stored.
- Results with an activation-energy spread are added values against the ideal cell of the same pair, and are pooled per temperature pair only.

## Checks
- **R1j.** The evaluation of this plan reproduces earlier code and its own limits.
  - Linear-read conditions: on the units of split 0 and device seeds 0-4, with the 64 replicas of E4, the losses at uniform drift and with PCM statistics (mean and per dataset) and the uniform-drift rms per branch type equal `forest_2` of S4p within 1e-9.
  - Nonlinear-read conditions: on the level grid at one year, the errors equal `levels_any` of S5i within 1e-9 LSB, with the same clipping flags.
  - Nonlinear-read conditions and Part B conditions, same units, 1024 replicas, s = 1 and `1+ea15`: the nonlinear path with V0 = 1e4 V gives the counts of the linear path, and the cell rms within 1e-6 LSB. No earlier code covers the nonlinear read with PCM noise.
  - The replica estimate of this plan with zero spread equals the E4 estimate (difference 0 within 1e-12), at every unit, time and setting.
  - The ideal-cell formula gives the bound under uniform drift within 1e-12.
- **R2j.** The ideal cell gives the same counts in every job of an encoding at every common time and PCM setting without an activation-energy spread. This checks that jobs are deterministic and share the draws; it is not a check of the model.
- **R3j.** Independent check, written without reading `S5j_system.py`: the counts of a sample of jobs from the pools, and every statistic and label from the stored counts.

The labels are written only if R1j and R2j pass. They stand only if R3j passes. A job that fails ends its segment; the finished jobs stay.

## Criteria
Each has three outcomes from the 95 % interval: shown, open, shown otherwise. The counts by point estimate are reported next to them.
- **Q1j.** U and M of a slot, loss of M minus loss of U at one year with s = 1: equal (interval within the margin), different (interval outside it), open. Margins +-0.5 pp and +-0.25 pp. The same is reported for s = 0.25 and `unif`. U and M are compared at their own binding pairs.
- **Q2j.** Every condition, one year, s = 1: the cell adds at most 0.1 pp to the loss of the ideal cell (interval at or below), more (interval above), open.
- **Q3j.** Part B cells, one year, s = 1: kappa = 2 adds at most 0.25 pp, more, or open.
  - Many "at most": the targets are conservative at this PCM noise, as far as the kappa proxy goes, and a selection at a relaxed target is needed to judge the area comparison there.
  - Many "more": the targets are not conservative at this PCM noise.
  - The tolerable errors at s = 0.25 and 0.5 say at which PCM noise the targets start to matter.
- **Reported:**
  - per condition: losses and changed predictions per PCM setting, the added values with intervals, per dataset and without digits, the rms of the cell error and of the total error, the clipped share, the temperatures of the pair;
  - per slot: the losses of U and M, the differences in loss and in changed predictions;
  - the maps and pooled maps, the tolerable errors, the equivalent times, the parts;
  - the Gaussian error on the ideal cell, and its tolerable rms;
  - the real cells binned by error (0.05 LSB bins) against the pooled map;
  - the ideal cell over time and PCM setting; the tie shares.
- Changed predictions have no criterion: no threshold for them was fixed before the dev numbers below.

## Known before the freeze
- S4n, S4p Records: PCM error 1.42-1.46 LSB rms at one year; loss with PCM statistics 2.4-3.0 pp; under uniform drift -0.38 to +0.04 pp (a small gain); losses of the two encodings are not comparable (digits).
- S4t, S4u Records: with the spread in the cell budget, designs exist up to 1.5 meV (C) and 0.75 meV (G) and none at 15 meV; 0.116 LSB per meV for 27 -> -40 C and 0.182 LSB per meV for 85 -> -40 C (16 levels).
- Two reviews of 2026-12-11 asked for the system relevance of the targets and for a statement at the literature spread.
- A scratch probe of 2026-12-11 on one stored S4q pool pair (15-30 forests, error scaled as here): no loss up to about 0.6 LSB without PCM noise, +0.36 pp at 1 LSB; with PCM noise the loss stayed at 1.4-2.9 pp for every scale within the noise of the probe; the changed predictions rose with the scale.
- Dev runs in a scratch copy, before these files were final:
  - Smokes on the S5i smoke run (pools of 100 instances; iris and wine, 4 to 8 units; 2 Part B and 6 Part A conditions, all linear read): R1j and R2j passed (largest deviation 5.6e-15 pp; limit check 8.7e-12 LSB). With so few units the losses move in steps of about 0.5 pp and the labels mean nothing.
  - The ideal cell in the first smoke: total error with s = 1: 0.65 LSB at t0, 0.94 (1 h), 1.06-1.10 (1 d), 1.27 (30 d), 1.36-1.39 LSB (1 y); with s = 0 at most 0.02 LSB. s = 0 was therefore left out of Part B and kept for the ideal cell.
  - Nonlinear read on stored S4q pools (2000 instances), reads v1_b+0.5, v0.6_b-0.5, v2_b+0 at both nodes: equal to `levels_any` within 1.3e-10 LSB; with V0 = 1e4 V the counts equal those of the linear read (uniform drift and s = 1).
  - a_hat at one year with s = 1: 0.5005-0.5029 (1024 replicas) and 0.504-0.511 (64 replicas) against a = 0.4969 under `unif`. The PCM statistics move the operating point of the compensation by about 1 %.
  - One baseline cell of S4q (U|dac_remap|0.3|24|INV_Sn4|2.0576|0.7348, sf 27 -> 85 C at 1.62 V), 8 units per dataset, one year, added loss against kappa (0.5, 1, 2, 4): synthetic with s = 1: +0.20, +0.69, +1.52, +3.67 pp (standard deviation over the units 0.7-1.5 pp); digits with s = 1: +0.09, +0.05, +0.23, +0.39 pp; under `unif`: synthetic -0.57, -1.17, -0.97, +1.52 pp, digits +0.72, +0.76, +1.09, +1.46 pp. The cell error in these forests was 0.20-0.27 LSB rms. The synthetic values with s = 1 are larger than the rise of the total rms suggests (1.54 to 1.57 LSB at kappa = 1).
  - The level mean of one M cell at its pair: 0.007 LSB rms, against a cell error of 0.12 LSB.
  - The parts on the same baseline cell, synthetic only, 16 units (standard errors 0.2-0.4 pp), one year. With s = 1 the ideal cell loses 4.3 pp and changes 23.9 % of the predictions. Added loss at kappa 1, 2, 4: cell +0.77, +1.43, +3.63 pp; shuffled +0.41, +1.04, +3.40; Gaussian +0.15, +0.81, +2.69; rest +0.68, +1.05, +3.12; level mean +0.01, -0.01, +0.45. Under `unif` the cell changes 9.8, 13.5 and 19.0 % of the predictions, and so do all parts but the level mean (1.8-5.3 %). The shuffled and Gaussian parts follow the cell within the noise of this probe, so the large added loss is not tied to the place of the errors; it was run to look for a fault in the evaluation before the freeze.
  - The activation-energy setting in a smoke: the total error of the ideal cell at one year rises from 1.39 LSB (s = 1) to 2.10 LSB (15 meV, 27 -> -40 C) and 2.85 LSB (15 meV, 85 -> -40 C), and its loss on iris and wine from 1.2 to 1.7 and 4.6 pp (4 units).
  - Ties and dither, on the forests of splits 0 and 1 (no pools): in digits 5.8-6.4 % of the (input, bound) pairs are exact ties and every test input has one; an independent error of 0.01 LSB changes 4.2-4.3 % of the digits predictions and moves the accuracy by -0.74 to +0.78 pp depending on the split. In the other datasets at most 0.6 % of the pairs tie, and 0.01 LSB changes at most 0.9 % of the predictions. An independent error of 0.1-0.3 LSB changes 5.6-10.8 % of the synthetic predictions while the loss stays between -0.6 and 0 pp; iris and wine gain up to 2.2 pp.
  - Reference accuracy of the ten forests per dataset: iris 91-100 %, wine 94-100 %, breast_cancer 92-97 %, digits 91-94 %, synthetic 70-74 %.
  - Time: about 7 s per device seed for the five datasets on a Part B grid of 48 evaluations (synthetic 4.8 s, digits 1.6 s); the final grid has 96.
- A review of the draft (2026-12-11, a reader who had not seen the dev work) led to these changes. None of them moved a threshold.
  - Ten splits with 6 device seeds instead of 3 with 20, and intervals that resample splits.
  - Three outcomes per criterion instead of point estimates; a second margin of 0.25 pp in Q1j, because 0.5 pp is five times the 0.1 pp of Q2j; Q1j also reported at s = 0.25 and `unif`.
  - The Gaussian error, the shuffled part, the real-cell comparison, the values without digits, the tie shares, the limit and replica checks in R1j.
  - The equivalent time kept for one day only.
- Added after dev data, with no criterion on them: the activation-energy settings, the parts, the Gaussian error.
- The thresholds 0.1 pp, 0.25 pp at kappa = 2 and +-0.5 pp were written into the plan before the 8-unit numbers above and were not changed after them.

## Not modelled
- As S5i. In particular: the DAC grids and the update staleness (they are in the S5i loop, not in these forests). The input is not quantized; a data-line grid would change what a tie means.
- PCM temperature: only the device-to-device spread of the activation energy, as a factor between the two temperatures of the pair.
  - The factor common to all devices is left out as tracked. With a mean activation energy near 0.2 eV that factor is about 3.5 between 27 and 85 C and about 32 between -40 and 85 C. The compensation and the budget of the cells were checked for factors between 0.497 and 1 only. Whether a cell works at such an operating point is not part of this plan.
  - A dependence of the activation energy on the programmed state is not modelled. V0 of the nonlinear read does not depend on temperature.
- The binding pair of each condition only. U and M of a slot are compared at their own binding pairs, which are different PVT conditions.
- kappa enlarges the error pattern of the designed cell. A real cell with a larger error is a different cell. Clipped bounds and bounds at the cap of the input map are scaled like the others.
- The tolerable error is a forest rms over unclipped bounds; the limit L of the budget is an rms over levels with equal weight. Their ratio is given, but they are different measures.
- 50 forests of 16 trees (5 datasets, 10 splits). Other forests, datasets or input resolutions are not covered. The AIHWKit statistics were fitted to PCM used as network weights.
- Row-level effects (match-line timing, leakage) are not in these forests: bound violations only, as S4n.

## Record (after the freeze)

### Run
- Frozen at commit 62d57fc. Amendment 1 (d91da11, reporting) before the main run; amendment 2 (d25081e, reporting) after the main run and its first R3j (below).
- Smoke run `results/S5j_20261211_0515_smoke` on the S5i smoke run (pools of 100 instances; iris and wine, splits 0 and 1, device seeds 0 and 1: 8 units; 2 ref jobs, 2 Part B and 6 Part A conditions, all with the linear read): R1j (8 conditions, largest deviation 5.6e-15 pp; limit check 8.7e-12 LSB) and R2j (34 comparisons) pass. With 8 units the labels mean nothing.
  - Its `decision.json` was written before amendment 1: its pooled groups hold the points with an activation-energy spread. All its map cells share the temperature pair 27 -> -40 C, so those points equal the ones of the pair group.
  - Its R3j (`independent_check.json`, before both amendments): PASS, 20810 values. The smoke run has no nonlinear-read condition, so the nonlinear read with PCM draws was first checked on the main run.
  - The files are kept as they were written. Amendment 2 changes no label by construction (none depends on tie shares, equivalent times or the share of resampled curves beyond the grid).
- Main run `results/S5j_20261211_1528`: 173 jobs (2 ref, 21 Part B, 150 Part A), 300 units each, two workers, three segments with a budget of 100 min (no job starts after the budget; running jobs finish):
  - 15:28-17:17, 12 jobs. The first ten ran beside the S5k independent check and the S5l run and took 1144-1409 s; alone a Part B job took 648-689 s.
  - 17:17-18:58, 67 jobs; 18:59-19:59, 94 jobs. A Part A job took 69-89 s.
  - Process time: ref jobs 2324 s, Part B 18612 s, Part A 11460 s. No error in any segment.
- Decide phase 19:59; first R3j 20:00-20:07: FAIL (below). Amendment 2; the two ref jobs ran again 20:12-20:23 (562 and 628 s); the decide phase and R3j were repeated, the check unchanged.
  - The new ref jobs equal the first ones in every field but the tie shares of the 14-level encoding (12 values: digits, all ten splits, and wine, splits 3 and 9; ratios 1.005-1.035) and the run time.
  - The new `decision.json` differs from the first in exactly 114 values: 42 equivalent times at kappa 0 (None -> 0.9999999999999991), 59 equivalent times at one year (value -> None), the 12 tie shares, and one share of resampled curves beyond the grid (G__M_dac_remap_0.3_2_INV_S_0.84_2__e15__0.3, one day, `unif`, 0.1 pp: 0.6075 -> 0.607). Labels, means, intervals and point estimates are unchanged.
  - The first outputs are kept in `superseded_by_amendment_2/` (both ref jobs, `decision.json`, the decide output, `independent_check.json` and its output).

### Checks
- R1j passes: 171 conditions (34 linear read, 137 nonlinear read).
  - Losses against `forest_2` of S4p: largest deviation 7.1e-15 pp; uniform-drift rms 0.
  - Nonlinear read against `levels_any` of S5i: 2.4e-10 LSB, same clipping flags.
  - Limit check (V0 = 1e4 V against the linear read, 1024 replicas, s = 1 and `1+ea15`): 156 conditions, counts equal, rms within 1.4e-9 LSB.
  - Ideal-cell formula 1.1e-16; replica estimate with zero spread equal to E4 (deviation 0).
- R2j passes: 618 comparisons, no mismatch.
- R3j, first run (`superseded_by_amendment_2/independent_check.json`): FAIL, 297 of 164326 values. The labels and every criterion value agreed. The differences were in three reported quantities, all from `S5j_system.py`:
  - Equivalent times (295): the code stored 59 values at one year, which the protocol does not define, and none at kappa 0. At one day and kappa > 0 the check's own function on the axis ln(t + t0), first crossing, reproduces all 194 stored values exactly; because no reading fitted every value, the check compared with the reading ln t, hence the other 194 differences.
  - Tie shares (1): the share of pairs counted the ties with analog bounds but divided by all pairs.
  - Maps (1): one resampled curve holds 0.09999999999999999 pp at a grid point; the exact value (a ratio of counts) is the level 0.1 pp, so the curve reaches it there. A scan of the 2.57 million crossing calls of the decide phase found 8 grid values within 1e-9 pp of a level, all in resampled curves of single maps; only this one changed a stored value.
- R3j, second run (`independent_check.json`): PASS, 164326 values, none differs (478 s; `S5j_system` not imported). From the pools: both ref jobs and 51 of the 171 cell jobs (all 21 classes of read law, node and encoding; all 21 Part B jobs), split 0 with device seeds 0 and 1 (10 units), Part B at one year. Every statistic and label from the stored counts. The tie shares fit the reading over the analog bounds only; the equivalent times fit the axis ln(t + t0) only (largest deviation 1.1e-12).
- R3j, extended run (not required by the protocol; `independent_check_all_units.json`): one cell job of every class (21, three of them Part B at one year) and both ref jobs with all 300 units, so that the stored error sums are compared as well: PASS, 481026 values, none differs (3800 s). The counts `correct` and `changed` (90600 each), a_hat (42000, deviation 0), the Gaussian counts (36000 each), the error sums (784 sums of squares, deviation 0; 1568 counts), the analog and clipped counts and the tie shares of all 50 forests per encoding (200) agree.

### Decisions
| criterion | shown | open | shown otherwise | point estimates |
|---|---|---|---|---|
| Q1j, U and M of a slot, +-0.5 pp | equal 95 | 0 | different 0 | |
| Q1j, +-0.25 pp | equal 54 | 41 | different 0 | |
| Q2j, the cell adds at most 0.1 pp | 22 | 147 | above 2 | 119/171 at most |
| Q3j, kappa = 2 adds at most 0.25 pp | 11 | 8 | above 2 | 16/21 at most |

- Q1j (95 slots: 48 with both cells at the input remap, 31 with the baseline at the supply node and the co-design at the input remap, 16 with both at the supply node; 27 distinct U and 22 distinct M cells):
  - s = 1: M minus U median -0.10 pp (-0.18 to +0.21). The interval excludes 0 in 49 slots: M lower in 45 (C 24, G 21), M higher in 4, all with both cells at the supply node (C W15|linear|0.3 +0.21 pp, C W15|v2_b+0|0.2 +0.10, G W14|linear|0.2 +0.14, G W15|linear|0.2 +0.13). By scenario at +-0.25 pp: C 34 equal and 16 open, G 20 and 25.
  - s = 0.25: +-0.5 pp 95 equal; +-0.25 pp 85 equal, 10 open; M lower in 15 slots, higher in none.
  - `unif`: +-0.5 pp 94 equal, 1 open; +-0.25 pp 67 equal, 28 open; M higher in 27 slots, lower in 2 (median +0.02 pp). Without PCM noise the bound error acts as dither (Known before the freeze), and U has the larger error.
  - `1+ea15` (no criterion): 72 equal, 12 different, 11 open at +-0.5 pp. The 12 different slots are C slots whose U is bound at 27 -> -40 C and whose M at 27 -> 85 C (M minus U -1.17 to -1.43 pp). With the spread the ideal cell itself differs between these pairs (3.91 against 2.43 pp), so the difference is that of the binding pairs, not of the cells.
- Q2j (171 conditions: C U 41, C M 49, G U 38, G M 43):
  - at most: C M 14, C U 4, G U 4, G M 0; above: 2, both G U|dac_remap|0.3|48|INV_S|2.9098|1.0392 at ffm40_v162 > ff85_v162 (e14, linear and nonlinear read): +0.27 [0.12, 0.41] and +0.26 [0.12, 0.41] pp, forest error 0.28 LSB.
  - The intervals are 0.21-0.42 pp wide (median 0.27 pp), so 0.1 pp is not resolved for most conditions: "open" mostly means a small value with a wide interval (upper end median 0.19 pp).
- Q3j (21 Part B cells): at most 11 (M 9 of 13, U 2 of 8); open 8 (M 4, U 4); above 2, both U cells of the 0.3 LSB target at the input remap: C U|dac_remap|0.3|24|INV_Sn4|2.0576|0.7348 (sf27 -> sf85, forest error 0.24 LSB) +0.43 [0.26, 0.59] pp and G U|dac_remap|0.3|48|INV_Sn2|2.9098|1.0392 (ffm40 -> ff85, 0.28 LSB) +0.61 [0.39, 0.84] pp.
  - Reading of the protocol: "at most" holds for 11 of 21 and "more" for 2 (16 of 21 by point estimate). The protocol's consequence of many "at most" is that a selection at a relaxed target is needed to judge the area comparison there. The two "more" are baseline cells; no co-design cell is "more".

### Reported
- The cell error in the forests (forest rms under `unif`, larger branch type): 0.12-0.28 LSB (median 0.17), 0.39-0.87 of the limit L (median 0.76). Under s = 1 the cell-error rms is 0.12-0.29 LSB; the total error 1.41-1.48 LSB against 1.41-1.43 LSB of the ideal cell.
- Added loss per condition (mean, pp):

| setting | median | range | upper end, median | ideal cell |
|---|---|---|---|---|
| `unif` | -0.11 | -0.41 to +0.08 | 0.13 | 0 |
| s = 0.25 | +0.10 | -0.07 to +0.27 | 0.19 | 0.12 (W15), 0.35 (W14) |
| s = 1 | +0.04 | -0.09 to +0.27 | 0.19 | 1.74 (W15), 1.99 (W14) |
| `1+ea15` | -0.03 | -0.46 to +0.33 | 0.10 | 2.43-6.82 |

  - At s = 1 the cost sits in the baseline cells read at 85 C: U read at 85 C median +0.14 pp (48 conditions), U read at 27 or -40 C -0.01 (31), M +0.00 at both (47 and 45); the cell-error rms is about the same (U 0.21 and 0.22 LSB). 49 of the 52 conditions above 0.1 pp by point estimate are read at 85 C. Not analysed further.
  - Without digits (s = 1): median +0.05, largest +0.25 pp. Per dataset (s = 1, median): synthetic +0.20, the others -0.04 to +0.03 pp.
  - Added changed predictions at s = 1: median -0.005 pp; under `unif` +2.3 to +4.2 pp (dither on the reference).
- Pooled map, all 21 Part B cells, one year (forest error at kappa 1: 0.18 LSB): added loss at kappa 0.5, 1, 2, 3, 4:
  - s = 1: +0.04, +0.04, +0.15, +0.31, +0.58 pp; `unif`: 0.00, -0.16, -0.22, -0.11, +0.12 pp.
  - Tolerable error (forest rms, LSB, with interval):

| setting | 0.1 pp | 0.25 pp | 0.5 pp |
|---|---|---|---|
| one year, s = 1 | 0.28 [0.08, 0.46] | 0.48 [0.33, 0.60] | 0.67 [0.57, beyond] |
| one year, s = 0.5 | 0.39 [0.27, 0.49] | 0.53 [0.43, 0.62] | 0.71 [0.60, beyond] |
| one year, s = 0.25 | 0.26 [0.08, 0.48] | 0.52 [0.39, 0.66] | beyond 0.72 |
| one year, `unif` | 0.70 [0.05, beyond] | beyond 0.72 | beyond 0.72 |
| one day, s = 1 | 0.22 [0.13, 0.36] | 0.44 [0.32, 0.54] | beyond 0.58 |

  - Per family and target, one year, s = 1 (0.1 / 0.25 pp): U at the 0.2 LSB target 0.25 / 0.43, U at 0.3 LSB 0.28 / 0.42, M at 0.2 LSB 0.42 / beyond 0.57, M at 0.3 LSB 0.31 / 0.52.
  - Per temperature pair, one year, s = 1 (0.1 / 0.25 pp): 27 -> 85 C 0.23 / 0.39, -40 -> 85 C 0.17 / 0.31, 27 -> -40 C 0.33 / 0.53, 85 -> -40 C 0.52 / 0.65 LSB.
  - The tolerable error depends little on the PCM noise between s = 0.25 and 1. The forest errors of the final cells (0.12-0.28 LSB) are of the size of the tolerable error for 0.1 pp at every noise level tested (0.26-0.39 LSB at one year), not far below it.
- Gaussian error on the ideal cell, one year, tolerable rms for 0.1 / 0.25 pp: s = 1: W14 0.31 [0.11, 0.57] / 0.54, W15 0.25 [0.08, 0.57] / 0.55; s = 0.5: W15 0.39 / 0.49; s = 0.25: W15 0.60 / 0.76 LSB. With s = 0 (state-dependent mean drift only) every Gaussian rms up to 1 LSB lowers the loss (-0.1 to -1.1 pp at one day and one year): the error dithers the bias of the mean drift.
- Real cells against the pooled map (s = 1, one year, kappa 1, conditions binned by their forest error):

| bin (LSB) | conditions | real cells | map at the same error |
|---|---|---|---|
| 0.10-0.15 | 30 | +0.01 [-0.10, +0.12] | +0.04 |
| 0.15-0.20 | 68 | +0.05 [-0.05, +0.14] | +0.04 |
| 0.20-0.25 | 40 | +0.06 [-0.06, +0.18] | +0.07 |
| 0.25-0.30 | 33 | +0.10 [-0.03, +0.21] | +0.09 |

  The error scale kappa, read on the map, agrees with the real cells of different sizes within the range of their errors.
- Parts (all Part B cells, one year, kappa 1 / 2 / 4, pp):
  - s = 1: cell +0.04 / +0.15 / +0.58; level mean -0.03 / -0.01 / +0.08; rest +0.03 / +0.13 / +0.54; shuffled +0.08 / +0.18 / +0.63; Gaussian +0.05 / +0.14 / +0.49. The cost follows the rms of the error, not its place or its link to the PCM draws.
  - `unif`: cell -0.16 / -0.22 / +0.12; level mean +0.27 / +0.25 / +0.28; rest, shuffled and Gaussian follow the cell. The level mean alone shifts every bound of a level and costs about 0.27 pp at every scale; with the rest it is dithered away.
  - Level-mean rms per cell at its pair: 0.011-0.227 LSB (median 0.061).
- Equivalent time at one day (s = 1): kappa 1: 0.83-2.00 days (median 1.25); kappa 2: 1.3-6.7 days (median 1.9). At s = 0.5, kappa 1: 1.2-26 days (median 3.1), because the ideal cell loses little there.
- The ideal cell (loss, pp, W15 / W14): one year s = 1 1.74 / 1.99 (total error 1.40-1.42 LSB); s = 0.5 0.26 / 0.48; s = 0.25 0.12 / 0.35; s = 0 0.76 / 1.09 (0.08 LSB); one day s = 1 0.75 / 0.99.
- Activation-energy spread (pooled per temperature pair, one year, W15 cells; ideal-cell loss at 5 / 15 meV against 1.74 pp at s = 1):
  - 27 -> 85 C: 1.87 / 2.43 pp; 27 -> -40 C: 2.14 / 3.91 pp; -40 -> 85 C and 85 -> -40 C: 2.36 / 6.51 pp.
  - Cell added at 15 meV, kappa 1: 27 -> 85 C +0.04, 27 -> -40 C -0.12, -40 -> 85 C +0.25, 85 -> -40 C -0.23 pp; per condition -0.46 to +0.33 pp.
  - The spread costs the system 0.7-4.8 pp through the ideal cell; the cell adds at most a few tenths of a percent point to that. No cell sizing removes the spread (S4t); at system level it is a PCM term next to programming noise and read noise.
- Ties (after amendment 2): digits 4.4-7.7 % of the (input, analog bound) pairs are exact ties and every test input has one; iris up to 2.0 % of the pairs (2-13 % of the inputs); wine, breast cancer and synthetic at most 0.1 % of the pairs.
- Clipped bounds: at most 0.06 % of the analog bounds of a condition.

### What this means for the claims
- U and M give the same accuracy within 0.5 pp in every slot at the PCM noise of the model (s = 1), and M is lower in 45 of the 95 slots. The area comparison of U and M is a comparison at equal or better accuracy of M.
- At this PCM noise the final cells add a small loss (median +0.04 pp) to 1.7-2.0 pp of the PCM itself. The cost sits in the baseline cells read at 85 C.
- Against a cost of 0.1 pp the targets leave little margin: the cells of the 0.3 LSB target lie close to the tolerable error for 0.1 pp. Against 0.25 pp the error could about double (Q3j, and the tolerable error of 0.48 LSB). The area comparison at such a relaxed target is not covered by this experiment.
- The activation-energy spread is a system term of 0.7-4.8 pp at 15 meV, far above what the cells add.
