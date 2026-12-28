# S6c protocol: bounds that a row does not use, held by the PCM of the cell

Plan: `experiments/S6c_config.json`; code: `experiments/S6c_stored_wildcards.py`. It uses the code of S6a (with S5r, S5j and the E4 row model behind it), unchanged.

Inputs, read only: the plan, pools and read-point instruments of `results/S5r_20261217_0952`, and the job files of `results/S6a_20261224_0129`.

## Why
- A row stores one path of a tree. Most features are not on it (in the digits forests a row has 61 of 64 upper bounds without a constraint on average), and a feature on the path often has only one of its two bounds.
- So far every unconstrained bound was taken as bypassed: never violated, pull-down off, no current (E4, E6, S4m). The 6T2M cell has no bypass device. An unconstrained bound has to be stored in its PCM, as in the RRAM cell, whose two devices are set to their extreme states:
  - a lower bound as the lowest conductance: the divider node stays near ground for every input;
  - an upper bound as a high conductance G_open: the divider node has to stay above the trip point at the largest input.
- Full scale of the input map is 22.5 uS and the top of the PCM window 25 uS. An upper bound stored at the top of the window has the same margin, ln(25 / 22.5) = 0.105, as the top level in the clipping condition. Its transistor mismatch is not absorbed by a verify, and the spread of its PCM adds to it.
- This step measures how high G_open has to be so that the stored bounds do not change the forest accuracy, and whether this differs between the two designs.

## What is done
- **Cells.** Five of the 20 distinct pairs of the form `each`: the pairs chosen in 18, 9 and 7 of the 52 cases, one pair of a supply-node baseline with a remap co-design cell, and one pair with both cells at the supply node; each with the read law of its first group in the plan of S5r. The three conditions of S5r (tt 27 °C; ss 27 > -40 °C, 1.62 V; ff 27 > 85 °C, 1.98 V): 30 jobs.
- **Forests**: the datasets and splits of S5r with three of its six device seeds (150 units). The constrained bounds are those of S5r, on the same draws, with the PCM statistics at s = 1, at t0 and at one year.
- **Stored upper bounds.** Every upper bound of the array without a constraint gets its own transistor instance (uniform over the 2000 of the pool) and its own PCM draws, from a stream of its own. It is written once to the nominal conductance G_open at D (no verify) and read like every other bound: compensation, references and read law of the cell. It is violated if the input lies above its input-referred bound; otherwise its pull-down leaks with the weight at its margin.
- **G_open**: 25, 27.5, 30, 32.5, 35 and 40 uS. The PCM model ends at 25 uS; above it the relative statistics of the 25 uS state are used.
- **Two drift cases.** `window`: programming noise, drift exponent and read noise of the 25 uS state (exponent 0.049 with a spread of 0.008). `set`: the same programming and read noise and no drift. Drift comes from the amorphous phase, so a fully crystalline device lies near `set`; a device left at the top of the analog window is `window`.
- **Input range.** `full`: inputs up to 1. `clamped`: inputs above 14.5 / 15 are driven as 14.5 / 15. No threshold lies between 14 / 15 and 1, so the ideal 4-bit CAM decides the same, and the largest conductance of the map falls from 22.5 to 21.8 uS.
- **Sensing**: `ideal` (bound violations only) and `m16` (match-line leakage in segments of 16 cells, static weights, as S6a).
- **Stored lower bounds** are not sampled. For stored conductances of 0.1, 0.5 and 1 uS the largest leakage weight over the 2000 instances at the input 0 is reported, with the curvature of the PCM read of the lowest level.
- Statistics as S6a: means over the splits of a dataset; percentile intervals from 2000 resamples of the splits.

## Criteria (fixed before the run)
- **Added loss** of an arm: accuracy with the bypass minus accuracy with the stored bounds, on the same draws, for the same sensing and input range, per dataset.
- **Q1c.** For every sensing, input range and drift case: `ENOUGH_FROM_<G>`, the smallest G_open from which on (at it and at every larger value) the added loss is shown at or below 0.25 pp in every cell, condition, time and dataset; `NOT_ENOUGH` if there is none.
- **Q2c.** At the G_open of Q1c with ideal sensing: `PAIRS_EQUAL_<n>/30`, the pairs, conditions and times at which the difference of the added loss of the two designs is shown within ±0.25 pp (mean of the datasets).
- What the outcomes mean:
  - `ENOUGH_FROM_25`: the PCM window as it is holds the unused bounds.
  - A larger value: the ratio G_open / 22.5 uS is what the array needs from the PCM. It can be met by a device state above the window or by a window scaled down by the same factor.
  - The selections do not contain this condition. It bears on them only if a cell size could meet it, that is if the transistor mismatch and not the PCM sets the requirement; the losses at t0 against one year show which of the two does.

## Checks
- **R0c.** S5r and S6a passed their checks; the resampling is that of S6a; the totals are 5 pairs, 10 cells, 30 jobs.
- **R1c.** With the bypass and the full input range, every job gives the counts that S6a stored (correct and changed predictions, ideal sensing and segments of 16 cells), from the same pool and instrument files.
- **R2c.** With ideal sensing a larger G_open never loses a matched row that a smaller one keeps, up to the bypass (same draws).
- **R3c.** Independent check (`experiments/S6c_independent/s6c_independent_check.py`), written without reading `S6c_stored_wildcards.py`: own evaluation of seeded jobs and units from the pools and instruments; the input-referred bound of stored upper bounds of seeded instances simulated in SPICE; every number of the decision from the job files.
- **R5c.** The input files are unchanged at the end.

The labels are written only if R0c, R1c, R2c and R5c pass, and stand only if R3c passes.

## Known before the freeze
- Development runs (2026-12-24, 14:33 to 14:36 JST; folders not kept), tt 27 °C, the most frequent pair, iris and digits, two splits, one device seed. Added loss on digits after one year with ideal sensing, `window`, the larger of the two designs: 50, 11, 1.4, 0.3, 0.1 and 0 pp at 25, 27.5, 30, 32.5, 35 and 40 uS; `set`: 2.7, 0.2 and 0 pp at 25, 27.5 and 30 uS. Iris 0. A first scratch run with all datasets showed that only digits, whose inputs often lie at full scale, reacts.
- The first version of the check of the lower bounds extrapolated the curvature of the PCM read below the window; it now takes that of the lowest level.
- Time: about 1.5 to 3 s per unit.

## Not modelled
- PCM statistics above 25 uS (relative statistics of the 25 uS state); failed or stuck devices.
- The current of the stored upper bounds and the energy it costs.
- What S5r and S6a list under Not modelled.

## Record (after the freeze)

### Run
- Frozen at commit bd211da, pushed before the main run. Smoke with the frozen code `results/S6c_20261224_1435_smoke`: gate pass; its labels are not read.
- Main run `results/S6c_20261224_1436` (14:36 to 16:53 JST): 30 jobs in two segments with two workers, no failed job.

### Checks
- **R0c, R5c** pass. **R1c**: every job gives the counts of S6a with the bypass. **R2c**: no matched row is lost at a higher G_open.
- **R3c** (`independent_check.json`): 198567 values, none differs: the plan and the inputs, every job file, 18900 counts of ten seeded jobs with six units each evaluated anew from the pools and instruments, the lower bounds of all jobs, 342 values from own netlists (330 stored upper bounds; largest deviation 0.0004 LSB for bounds up to 3 LSB above full scale), and every number, interval and label of the decision. Its first run took the resampling of a single data set from the joint stream and differed in 2363 values, all of them intervals and readings of single data sets; the second run follows the convention below. Between the two conventions 12 of 14400 readings and no label change.

### Decisions
- **Q1c**, with 300 cell, condition, time and data set combinations per value:

| sensing | drift | inputs | label | largest added loss (pp) at 25 / 27.5 / 30 / 32.5 / 35 / 40 uS |
|---|---|---|---|---|
| ideal | window | full | `ENOUGH_FROM_40` | 56.0 / 13.2 / 2.30 / 0.62 / 0.19 / 0.02 |
| ideal | window | clamped | `ENOUGH_FROM_40` | 46.1 / 9.12 / 1.60 / 0.63 / 0.18 / 0.02 |
| ideal | set | full | `ENOUGH_FROM_30` | 6.99 / 0.11 / 0 / 0 / 0 / 0 |
| ideal | set | clamped | `ENOUGH_FROM_27.5` | 2.66 / 0.03 / 0 / 0 / 0 / 0 |
| m16 | window | full | `ENOUGH_FROM_40` | 56.8 / 13.4 / 2.50 / 0.75 / 0.26 / 0.04 |
| m16 | window | clamped | `ENOUGH_FROM_40` | 46.5 / 9.00 / 1.54 / 0.65 / 0.21 / 0.01 |
| m16 | set | full | `ENOUGH_FROM_30` | 7.36 / 0.20 / 0.01 / 0 / 0 / 0 |
| m16 | set | clamped | `ENOUGH_FROM_27.5` | 2.54 / 0.06 / 0 / 0 / 0 / 0 |

- **Q2c: `PAIRS_EQUAL_30/30`** in all four cases, at the G_open of Q1c.

### Reported
- **Digits decides.** It has 61 of 64 upper bounds of a row without a constraint, and inputs at full scale. The largest added losses of the other data sets are 0.74 pp (wine) and 0.66 pp (synthetic), at 25 uS (segments of 16, one year); from 30 uS on wine reaches 0.25 pp in one cell, the others at most 0.06 pp.
- **At the top of the window** (25 uS, `window`, one year) digits loses 52 pp with the co-design cells and 56 pp with the baselines (ff, 27 > 85 °C), and 92 % of its matching rows. Right after programming the largest loss is 7.0 pp. The loss is that of the PCM: the conductance needed for full scale is 22.5 uS, and the programming noise and, over the year, the spread of the drift exponent bring part of the 25 uS states below it.
- **The two designs differ** at 25 uS: by -1.8 to +1.3 pp in the mean of the data sets, with 19 of 30 pair points outside ±0.25 pp. From 30 uS on all 30 are inside. So the requirement on the PCM is the same for both, and no cell size meets it.
- **35 uS** is enough in the mean (at most 0.19 pp with ideal sensing, 0.26 pp in segments), but the interval of 2 and 5 of the 300 combinations reaches above 0.25 pp.
- **Clamped inputs** change little: one step of G_open less for a crystalline device, none for the window. The clamp itself changes the accuracy with the bypass by -0.14 to -0.03 pp (mean of the data sets).
- **Stored lower bounds** at 0.1, 0.5 and 1 uS: largest leakage weight over the instances 0.0004, 0.003 and 0.12 at the input 0, none violated. These weights are for the nominal conductance. With the programming noise of the PCM model (0.27 uS at 0.1 uS, 0.34 uS at 1 uS) the check program finds up to 0.05 at 0.1 uS and up to 2.2 at 1 uS. 0.1 uS is usable, 1 uS is not.

### Conventions not stated above
- A stored upper bound more than 3 LSB above the input weighs the off current of the nominal pull-down, and not that of its own instance as a constrained bound does (S5r). With the own instance the counts of the segmented arms change by at most 0.19 pp in single units (sample of the check).
- V0 of the nonlinear read is taken at the stored conductance, also above 25 uS.
- For a single data set the resampling starts its random stream anew; the mean uses the joint stream.

### Reading
- Unused bounds cannot be parked at the top of the 2.5 to 25 uS window. They need about 1.8 times the full-scale conductance (40 of 22.5 uS) if they drift like the 25 uS state, and 1.3 times (30 uS) if they are fully crystalline and do not drift; or a switch that disconnects them. The alternative is a map whose full scale is lower by the same factor.
- The forest results of S5j to S6a assume the bypass. They hold for stored bounds if this condition on the PCM is met.
- S6g repeats the forests on the final cells with stored bounds at 35 and 40 uS, and with the own off current of every stored bound.
