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
