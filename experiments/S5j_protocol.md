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
