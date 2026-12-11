# S5k protocol: what the final cells tolerate - update threshold, activation-energy spread in the cell budget, PCM temperature factor

Frozen before the smoke run. Plan: `experiments/S5k_config.json`; code: `experiments/S5k_sensitivity.py`.

Inputs, read only: the S5i run `results/S5i_20261211_0436` (final conditions, their stored model values, pool values and terms, the device pools), the S5i functions (`Ctx`, `levels_any`), and the S5f selections for one check.

No selection is repeated here. Every number is a property of the cells that S5i chose.

## Why
- **Update threshold.** S5i amendment 2 moved the update threshold of the compensation from r = 0.011 (E5, 64 updates in the first year) to 0.0025 (280 updates) and promised the other values at the level of the design model. The amendment gave counts from the S5f records only.
- **Activation-energy spread.** S4t and S4u held the device-to-device spread of the PCM activation energy against the cell budget, for the S4q selections. Those selections were replaced. S5j moves the spread out of the cell budget and reports it at system level; that is the book-keeping of this project from S5j on. Part B restates the S4t book-keeping for the final cells only so that the two views exist for the same cells.
- **A temperature factor of the PCM itself.** Every step since S4p takes the PCM conductance as independent of temperature, except the device-to-device spread in S4t. A real device has a factor between programming and read temperature. The budget was checked for drift factors between 0.497 and 1 only. Nothing in the records says how far outside that range the final cells hold.

## What is done
For every final condition (cell, error column, limit L, binding pair) of S5i. 15 is the number of LSB per full scale, dG the 20 uS window, q the relative rms error of the replica estimate.

- **A. Update threshold.** S5i holds the estimate of the last update centred in its step: relative error uniform in [-r/2, r/2], rms r / sqrt(12). The replica term is then the estimate alone times sqrt(1 + r^2 / (12 q^2)).
  - Budget values with r = 0.0025, 0.005, 0.011, 0.02: the model lower bound (every pair of the scenario at the five stored drift factors, as in S5i) and the pool value (binding pair, four drift factors).
  - The same if the held value is the estimate at the update itself (error in [0, r], r^2 / 3 in place of r^2 / 12).
  - The largest r at which model and pool values stay at or below L (centred case).
  - Updates in the first year for drift alone: ceil(|ln a(1 y)| / -ln(1 - r)), the rule of E5.
- **B. Activation-energy spread in the cell budget** (the S4t term): T_Ea = 15 sigma_zeta rms_l(G_l / dG), sigma_zeta = (sigma_Ea / k) |1/T_R - 1/T_P|, added in quadrature to the budget of this run.
  - The largest sigma_Ea at which no stored point exceeds L (model: every pair with two temperatures; pools: the binding pair).
  - The read-temperature span at 15 meV. For a stored point with room for sigma_tol: the temperature T* toward T_R with |1/T* - 1/T_P| = (sigma_tol / 15 meV) |1/T_R - 1/T_P|; the span is |T* - T_P|, capped at the pair. The smallest span over the stored points is reported, with its programming temperature. The cell term is kept at its value for the full pair; if the cell error is not larger at temperatures in between, which was not shown, the span is a lower bound.
  - Per slot: the tolerated spread of M over that of its baseline U at node u. Both are smallest cells at their own limits; this is not the equal-area comparison of S4u.
- **C. Temperature factor of the PCM.** A factor f = G(T_R) / G(T_P) common to all devices.
  - Assumption: the compensation uses the replica estimate taken at the read temperature (an update whenever the measured estimate has moved by r, or before a read). The replicas then return a f, and the cell works at the drift factor a f in place of a. An update scheduled by time alone would not see a temperature change; then part C does not apply. With this assumption the update counts of part A are those for drift alone; the real count depends on the temperature history.
  - The pools of the binding pair are evaluated at a f, at the four drift factors. In the pool model this is exact for a common factor at both nodes (the factor enters the read current and the compensation only as a product with a).
  - Budget value: the pool error over the guard; the replica term of the drift factor a (q is a relative error and does not change with a common factor); the supply-line term at a f (its formula is proportional to the factor); the data-line term of S5i times the ratio of its formula at a f and at a, on the nominal curve of the read pool.
  - A factor counts as within the budget if, at all four drift factors, the value is at or below L, the share of instance-levels that are neither clipped nor beyond 15 LSB is not more than 0.5 percent points below its value at f = 1, and the line voltage is realisable: at the supply node V_sp,nom + D / (a f) at most min(V_DD - 0.05 V, 1.8 V) (the margin of S4j and the full scale of the supply DAC); at the input remap the data-line voltage at the top of the input range at most V_DD - 0.05 V.
  - Two device options (Giannopoulos et al., IEDM 2018):
    - a resistance coefficient of -0.3 % per K, linear and the same for all states: f = (1 + alpha (T_P - T0)) / (1 + alpha (T_R - T0)), T0 = 27 C. This is the coefficient of a projected device. The source shows it for 25-55 C and gives no T0; the use at -40 and 85 C is an extrapolation. It is combined here with the drift of an unprojected device (factor down to 0.497), although a projected device drifts far less. It is a hypothetical combination that asks only what the coefficient does to these cells.
    - Arrhenius with 0.2 eV, the mean the source assumes for unprojected PCM. The source says that the activation energy depends on the state and that array-level compensation is therefore impossible; a common factor is the best case. Its factors (3.5, 0.108, 0.031, 32) lie far outside the range the cells were sized for, so the outcome is expected to be none. It is reported, without a label.
  - For each option: the factor of the binding pair, and every factor that occurs among the pairs of the scenario (C: programmed at 27 C; G: any two temperatures), all on the pools of the binding pair. The second is a stand-in for the other pairs, whose pools do not exist.
  - A grid of factors from 0.5 to 2: the connected range around 1 that is within the budget, the grid values just outside it, whether it ends at the grid, and the coefficient (in the form of the first option) at its ends.
  - The room at the binding pair as a temperature difference between replicas and array: room / (15 |dlnG/dT| rms_l(G_l / dG)), with |dlnG/dT| = 0.003 per K and Ea / (k T_R^2).
  - Counts are given for linear-read conditions. For nonlinear-read conditions the numbers are reported with V0 held constant; in the conduction model behind s(V), V0 changes with temperature, which is not a common factor.

## Checks
- **R1k.**
  - With the update threshold of the S5i run, the budget values of this plan equal the stored ones (model lower bound and pool value of every condition) within 1e-9.
  - At the tolerated r and at the tolerated spread the budget of the limiting point equals L within 1e-9 L.
  - On the 175 chosen records of S5f the function of this plan gives the counts of S5i amendment 2 (r = 0.011: 13, largest 1.0106 L; 0.005: 2, 1.0005 L; 0.0025: 0, 0.9997 L).
- **R2k.** The activation-energy term per meV, through the tag parsing of this plan, equals the S4t values for 27 > -40 C and 85 > -40 C (0.1161 and 0.1815 LSB, 16 levels) within 1e-3 LSB.
- **R3k.**
  - With factor 1 the pool error equals the stored one of S5i at every drift point within 1e-12 LSB.
  - At the factor of the first option, for every linear-read condition with two temperatures, the pool evaluation equals `cell_levels_2` of S4p within 1e-9 LSB.
  - The data-line formula on the nominal curve of the read pool, at factor 1, is within 2 % of the stored term.
- **R4k.** Independent check, written without reading `S5k_sensitivity.py`.

The labels are written only if R1k-R3k pass. They stand only if R4k passes.

## Criteria
These are counts with no pass mark.
- **Q1k.** MEET_BUDGET_k/K per update threshold: conditions whose model lower bound and pool value stay at or below L (centred case). At r = 0.0025 this is K of K by construction, because the S5i run is confirmed. The counts of amendment 2 were over the 175 S5f records; these are over the final conditions.
- **Q2k.** S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_k/K. For continuity with S4t only.
- **Q3k.** Linear-read conditions that stay within the budget at every factor of their scenario for the -0.3 % per K coefficient, on the pools of the binding pair.
- **Reported:** per update threshold the counts for model, pools and the one-sided case; the quartiles of the tolerated r (all, and per scenario and family), of the tolerated spread and smallest span per scenario and family and per programming temperature, of the M over U ratio; per option the counts at the own pair and at every factor of the scenario, per scenario, and the worst budget values; the tolerated factor range with its censoring and per node; the replica-array temperature difference; every condition in full, with the read voltage D / (a f) at the supply node.

## Known before the freeze
- S5i amendment 2: the counts quoted in R1k.
- S4t, S4u: designs up to 1.5 meV (C) and 0.75 meV (G), none at 15 meV; spans at 15 meV of 7-9 K (M) and 0.9-4 K (U) at 0.2 LSB, for the S4q selections and in the equal-area comparison.
- The final cells sit at 0.95 L in the median (S5f). The room of a smallest cell is what the grid of sizes left over, not a design property. With 0.95 L the tolerated spread follows by arithmetic: 0.95 / 0.54 / 0.34 meV at L = 0.2 and 1.43 / 0.81 / 0.52 meV at L = 0.3 for 27 > 85, 27 > -40 and 85 > -40 C.
- The factors: -0.3 % per K: 1.21 (27 > 85 C), 0.83 (27 > -40 C), 0.69 (85 > -40 C), 1.45 (-40 > 85 C); Arrhenius: 3.5, 0.108, 0.031, 32.
- Dev runs in a scratch copy on the S5i smoke run (6 conditions, pools of 100 instances, some of which exceed their limit there):
  - First draft (terms of the drift factor a, no line-voltage test at the remap): cells at the input remap held from factor 0.7 or 0.8 up to 2, the end of the grid; one supply-node cell held from 1 to 1.5; -0.3 % per K: 3 of 6 within at the own pair; Arrhenius: 0 of 6, 2 not realisable; tolerated spread 0 to 1.2 meV.
  - This plan: R1k deviations 0, 1.1e-16, 2.2e-16, 2.2e-16; R2k 0.11607 and 0.18148 LSB per meV; R3k 0, 1.6e-10 LSB and 0.05 %. The ranges above did not change; -0.3 % per K within at every factor of the scenario: 2 of 6. The count of amendment 2 was reproduced on the main S5i folder (13, 1.01064; 2, 1.00050; 0, 0.99970).
- A review of the first draft (2026-12-11) led to: the supply-line and data-line terms evaluated at a f; the line-voltage tests with the S4j margin; the relative share rule; the factors of the whole scenario; the assumption on the replica read; the form of the coefficient at the range ends; the one-sided staleness; the smallest span; the wording of the two options; the added parts of R1k-R3k; the replica-array difference.
- The factor grid, its ends, the two options and their numbers were fixed before the first dev run and not changed. The first draft required 99 % usable instance-levels; the relative rule replaced it after the review, with no outcome differing in the dev run.

## Not modelled
- The binding pair only in the pools, and the stored five drift factors in the model. With a temperature factor another pair can bind; no pool exists for it.
- In part C the replica term is that of the drift factor a. The staleness between two updates covers drift, not a temperature change between them.
- A factor common to all devices only. A dependence of the activation energy or of the coefficient on the programmed state acts like an error per level; the input remap can hold it in its table, the supply node cannot. The device-to-device spread is part B and S5j.
- A temperature difference between replicas and array, or across the array, is given only as the arithmetic above.
- Drift is faster at high temperature (a at one year below 0.497 at 85 C), the activation energy changes as the device relaxes, and the read circuit of the replicas has its own temperature dependence. None of these is modelled.
- At the supply node the PCM read voltage D / (a f) leaves the range of the device statistics (0.2-0.3 V at programming): below it for f > 1, up to about 0.9 V for f < 1. Read disturb and threshold switching are not modelled.
- No selection is repeated. A design made for a wider range of factors, or for a larger update threshold, would choose other cells; their area is not known from this step.
- Point estimates, as S5i.

## Record (after the freeze)

### Run
- Frozen at commit db8ebec. The independent check (`S5k_independent/s5k_independent_check.py`) was written from the protocol, the plan, the smoke records and the earlier code it names, without reading or importing `S5k_sensitivity.py`; the conventions the protocol leaves open were given to it in writing and are listed in its output (`readings`).
- Smoke run `results/S5k_20261211_0650_smoke` (6 conditions of the S5i smoke run, pools of 100 instances): R1k-R3k pass (R1k deviations 0, 1.1e-16, 2.2e-16, 2.2e-16; R2k 0.11607 and 0.18148 LSB per meV; R3k 0, 1.6e-10 LSB and 0.05 %). The independent check, in its version before the correction below, passes on it: 3633 values, no mismatch.
- Main run `results/S5k_20261211_1504` on the confirmed S5i run `results/S5i_20261211_0436`: 171 conditions, 2026-12-11 15:04 to 15:27 JST (1400 s, two processes), one segment.
  - numpy printed RuntimeWarnings (mean of an empty slice; invalid value in a division), shown once per worker process. They come from the shares beyond 0.5 and 1 LSB of `S5i_poolsignoff.tails` at factors where a branch type has a level with no usable instance; this plan uses only the count of usable instance-levels from that function. Such points have e_sys = infinity by this plan (a level without a usable instance), and all of them belong to the 0.2 eV option: 773 infinite values in `conditions.json`, none elsewhere, no NaN.
- Correction to the independent check (after its first run on the main run, 2026-12-11):
  - The first run reported 2 mismatches, both at condition 82 (C U|supply|0.2|64|INV_Sn12|3.36|1.2, e15|v2_b-0.5, ff27_v162>ffm40_v162), 0.2 eV option, factor 0.108, drift point 30 d: stored e_sys infinity, the check's 7.89 LSB (budget values infinity and 39.4 L).
  - At that point level 15 of the inverter branch has no usable instance (17 clipped, 1983 with errors from 15.02 to beyond 15 LSB), the other branch has 4. The check took the larger branch value with Python's `max`, which skips a NaN that is not the first element; this plan sets e_sys to infinity when any branch value is not finite.
  - The check now does the same. Both values exceed L; no flag, count or label depends on this point.
  - The corrected check was run again on all 171 conditions: 98920 values, no mismatch (`independent_check.json`, 2483 s). The output of the first run is not kept.
  - The same `max` is used in `S5i_poolsignoff.py` for e_sys; all 6156 branch values stored by the S5i run are finite, so no S5i value is affected.

### Checks
- R1k passes: model lower bound and pool value of every condition with the S5i update threshold, at the tolerated threshold and at the tolerated spread, all within 2.2e-16; the counts of S5i amendment 2 on the 175 S5f records: r = 0.011: 13, largest 1.0106 L; 0.005: 2, 1.0005 L; 0.0025: 0, 0.9997 L.
- R2k passes: 0.11607 (27 > -40 C) and 0.18148 (85 > -40 C) LSB per meV.
- R3k passes: pool error at factor 1 equal to the stored one (deviation 0); other path (`cell_levels_2`) within 2.4e-10 LSB; data-line formula on the read pool within 0.066 % of the stored term.
- R4k passes (after the correction above): 171 conditions, part C evaluated on the pools for all of them (12852 pool evaluations); 98920 values, no mismatch.

### Decisions (counts, no pass mark)
- Q1k, conditions within the budget (model lower bound and pools, centred staleness), of 171:

| r | updates in the first year (drift alone) | within | exceed (model / pools) | largest B/L | exceed, one-sided |
|---|---|---|---|---|---|
| 0.0025 | 280 | 171 | 0 / 0 | 0.997 | 0 |
| 0.005 | 140 | 171 | 0 / 0 | 0.999 | 17 |
| 0.011 | 64 | 148 | 3 / 22 | 1.010 | 82 |
| 0.02 | 35 | 113 | 48 / 54 | 1.042 | 118 |

  - Tolerated r (centred): smallest 0.0057, median 0.023; median per scenario and family: C U 0.022, C M 0.041, G U 0.013, G M 0.023.
- Q2k: S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_0/171. The label says CELLS; it counts the 171 conditions (49 different cells).
  - Tolerated spread, median (range) in meV: C U 1.01 (0.16-2.32), C M 1.18 (0.34-2.09), G U 0.21 (0.12-0.60), G M 0.38 (0.09-1.21).
  - Smallest read-temperature span at 15 meV, median (range) in K: C U 3.3 (0.9-11.0), C M 6.3 (1.5-10.9), G U 1.2 (0.9-6.1), G M 3.5 (1.1-7.6).
  - M over its baseline U, per slot: median 1.32 (0.23-7.41), all 95 co-design slots (on the smoke run 3 of 4 slots had no ratio because their baseline was not in the sample or tolerated no spread; the output does not count dropped slots, and on the main run none is dropped).
- Q3k: PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_8/34 (linear read): C 4/17, G 4/17. At the own pair 22/34; worst B/L at the own pair median 0.884, largest 1.49.
  - Nonlinear read (V0 held constant): 72/137 at the own pair, 10/137 at every factor of the scenario (C 10/73, G 0/64).
  - 0.2 eV: at every factor of the scenario 0 of 171. At the own pair: linear read 1/34 (C U|dac_remap|0.3|24|INV_Sn4|2.0576|0.7348, e15, factor 3.50), 18 not realisable; nonlinear read 10/137, 67 not realisable.

### Reported
- Tolerated factor range around 1 on the grid 0.5-2 (all 171 hold at f = 1): lower end median 1.0 (quartiles 0.9-1.0, smallest 0.5), upper end median 2.0 (quartiles 1.75-2.0, smallest 1.0); the upper end is the end of the grid in 105 conditions, the lower end in 2.
  - Input remap: lower end median 0.9, upper end 2.0 (quartiles 2.0-2.0). Supply node: lower end median 1.0, upper end median 1.75 (1.25-2.0).
  - The cells were sized for drift factors from 0.497 to 1; a factor below 1 at one year takes them below that range, which is where most of them stop.
- Room at the binding pair as a temperature difference between replicas and array: -0.3 %/K: median 2.3 K (0.50-7.4 K); 0.2 eV: median 0.30 K (0.035-1.15 K).
- Corrections to the text above (found by the independent check on the smoke run and by this Record):
  - "Not modelled", read voltage: the range of the device statistics at programming is D = 0.15-0.3 V (the D of the supply-node cells), not 0.2-0.3 V. For f < 1 the PCM read voltage D / (a f) of a realisable grid entry reaches 1.207 V (condition 88, f = 0.5); "about 0.9 V" is the value at the smallest factor of the first option (0.688; D = 0.3 V gives 0.878 V at one year).
  - "Known before the freeze", first dev draft: "cells at the input remap held from factor 0.7 or 0.8 up to 2" holds for the co-design cells of that run; its baseline cell at the input remap held from 1.0 to 2.0.
