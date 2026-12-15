# S5o protocol: forest accuracy of the cells chosen at the relaxed targets (S5j Part A on the final S5n conditions)

Frozen before the smoke run. Plan: `experiments/S5o_config.json`; code: `experiments/S5o_relaxed_accuracy.py`, which runs the S5j code (`experiments/S5j_system.py`, unchanged).

Inputs, read only:
- the confirmed S5n run `results/S5n_20261213_1926`: the conditions of its last round (cell, error column, limit, binding pair, slots), the pools of its plans (its own and those of its pool sources) with their records, `config_used.json` (2000 instances), `decision_s5n.json` (gate, selection statuses, the groups without advantage) and the outputs of its checks R5n, R7n and R8n;
- the S5j plan and code and everything they read: the datasets, forests and device draws of E4, the AIHWKit statistics, the replica estimate of E5 (1024 replicas), the evaluation functions of S4p, S4r and S5i;
- the S5j main run `results/S5j_20261211_1528` (jobs and `decision.json`), for the reproduction check and for the comparison at 0.2 and 0.3 LSB.

## Why
- The S5n protocol fixed this step: the statement of S5n holds for a scenario and target only if its cells pass S5o.
- S5n sized the cells against their limit L at 0.4 and 0.6 LSB. Over the 221 final conditions, the share of instance-levels beyond 0.5 LSB at the binding point reaches 0.211 (0.4 LSB) and 0.500 (0.6 LSB), against at most 0.125 in S5i (S5n and S5i Records). S5j put the tolerable forest error at 0.48 LSB [0.33, 0.60] for an added loss of 0.25 pp; the forest error of the S5i cells was 0.39-0.87 of their L. The same fractions give 0.16-0.38 LSB at 0.4 LSB and 0.23-0.57 LSB at 0.6 LSB. This is uncertain in both directions: the S5n cells use less of their budget than the S5i cells (budget value over L of the chosen records, median 0.63-0.88 against 0.87-0.97). Whether the relaxed cells keep the forest accuracy is not known.
- The area comparison of S5n takes for granted that U and M of a slot give the same accuracy.

## What is done
- **Every condition of the last round of S5n** (221 conditions; they hold the 224 chosen slots): S5j Part A with uniform drift (`unif`) and with the AIHWKit statistics at s = 0.25 and s = 1, at t0 and one year, kappa 0 (the ideal cell) and 1 (the cell itself); 300 units (5 datasets, split seeds 0-9, 6 device seeds); a_hat from 1024 replicas. Definitions (units, reference CAM, PCM settings, ideal cell, cell error, slot) and statistics (means over the datasets of the means over the splits; percentile intervals from 2000 resamples of the splits within each dataset) are those of the S5j protocol.
  - The labels use one year with s = 1, as fixed in S5n. The other five points of the grid are read the same way and reported without a label.
  - t0 is the drift factor a = 1. 26 of the 221 conditions bind there, not at one year: all of them M cells of C (18 at 0.4 LSB, 8 at 0.6 LSB). At one year their budget value is 0.53-0.98 of the binding one (median 0.54; the two conditions of M|supply|0.2|8|INV_Sn4 0.95-0.98), so at one year most of these M cells are compared with their U at about half of their worst error. The reading at t0 shows the comparison at a = 1.
  - s = 0.25 is kept because S5j found more added loss at the lower PCM noise (median +0.10 pp against +0.04 pp at s = 1).
- **The ideal cell** per encoding at t0 and one year, `unif`, s = 0.25 and s = 1 (the reference jobs of S5j on this grid).
- **Reproduction in this environment** (the machine was replaced on 2026-12-13): two S5j jobs (G U|dac_remap|0.3|48|INV_S|2.9098|1.0392 with the linear and with the nonlinear read, e14, the two conditions above 0.1 pp in S5j) run again with their own S5j grid and units.
- Left out, since S5j covered them and the pass rule does not use them: Part B (maps, parts, tolerable errors), the times 1 h, 1 d and 30 d, s = 0.5, the Gaussian error and the activation-energy settings. The R1j limit check still runs s = 1 and `1+ea15`, as in S5j.
- `decision.json` is the S5j-format record of the run (written by the S5j code). Its labels Q1j-Q3j are not the labels of this plan; they are in `decision_s5o.json`.
- **Smoke** (before the main run): the 19 conditions of W15|linear|0.4 and W14|nonlinear|0.6 in both scenarios (both read laws, nodes and encodings), 8 units (iris and wine, splits 0 and 1, device seeds 0 and 1), 200 resamples, the two reference jobs and both reproduction jobs with their full units; then decide, R3o and R5o. It tests the code path; its verdicts are not read.
- **Run time.** Segments with a budget of 100 min, as S5j (no job starts after the budget; running jobs finish; the next segment resumes from the stored jobs).

## Checks
- **R1o.** R1j of S5j in every job: linear read against `forest_2` of S4p (losses within 1e-9 pp, uniform-drift rms within 1e-9 LSB); nonlinear read against `levels_any` of S5i within 1e-9 LSB with the same clipping flags; the nonlinear path with V0 = 1e4 V against the linear path (counts equal, rms within 1e-6 LSB); the replica estimate with zero spread equals the E4 estimate and the ideal-cell formula gives the bound under uniform drift, both within 1e-12.
- **R2o.** R2j of S5j: the ideal cell gives the same counts in every job of an encoding.
- **R3o.** Independent check (`experiments/S5o_independent/s5o_independent_check.py`), written without reading `S5j_system.py`, `S5o_relaxed_accuracy.py` or `S5i_poolsignoff.py`. It runs the flow of the S5j independent check (written without reading `S5j_system.py`; imported, not changed): from the pools, the counts of the two reference jobs and of a seeded sample of 30 jobs that holds every class of read law, node and encoding, at every time and PCM setting of the grid; from the stored counts, every statistic, table and label of `decision.json`; the R1j records. R3o passes if every value it compares agrees, except those of the sections that exist only with Part B jobs (maps, pooled maps, the error-scale check), which are set apart; instead the run must hold no Part B job and `decision.json` no map, no pooled map and no error-scale check. On the first dev run the S5j check compared 3257 values, of which these sections held 11.
  - Extended R3o, after the main run: the same check with all 300 units on every condition that is above 0.25 pp and on the U and M conditions of every slot that is different at +-0.5 pp; where a scenario and target passes, on its condition with the highest lower interval end of the added loss and on the U and M conditions of its slot whose interval comes nearest to the margin (the smaller of 0.5 pp minus the upper end and the lower end plus 0.5 pp).
- **R4o.** At `init`: the jobs are exactly the conditions of the last round of the confirmed S5n run, with every chosen slot of its selections once; the S5n gate and its checks R5n, R7n and R8n passed; every pool passed R2n and its SHA-256 equals the hash in its pool record; the evaluation keys of the plan (units, replicas, PCM temperature, random streams, tie dataset, R1j units, bootstrap) equal those of S5j. `init` stops if R4o fails.
- **R5o.** In the independent check, from the S5n records and not from the job list: the conditions per scenario and target, the slots, the pairing of every M slot with the U at node u that it replaces, and the totals below; then, from its own per-condition and per-slot values, the counts and verdicts per scenario and target at all six points, the labels, and the same reading of the S5j decision. Compared with `decision_s5o.json`.
- **R6o.** The reference jobs equal the S5j reference jobs at every common time and PCM setting (counts and a_hat of every unit), and the two reproduction jobs equal the stored S5j jobs in every field but the run time.
- **Complete.** `decide` stops unless every job and both reproduction jobs have finished. Totals of the S5n records per scenario and target (conditions; M slots with their U): C 0.4 LSB 54 and 32; C 0.6 LSB 58 and 36; G 0.4 LSB 50 and 28; G 0.6 LSB 59 and 35; 221 and 131 in all. A scenario and target gets a verdict only if all of its conditions and slots have an outcome. A smoke run holds only the conditions of its groups; there only the totals are checked, and its verdicts are not read.
- **Readings.** `decide` checks that its reading per scenario and target uses the same means and intervals as `decision.json` (this run) and as the S5j decision (identical).

The labels are written only if R1o, R2o, R4o and R6o pass, the run is complete and the readings agree. They stand only if R3o (with its extension) and R5o pass.

## Criteria (fixed in the S5n protocol)
Outcomes from the 95 % interval, as in S5j. Label point: one year, s = 1.
- **Q1o.** Every slot with a chosen M and the U at node u that it replaces (its baseline in the S5n search; slot type u>n): loss of M minus loss of U; equal (interval within the margin), different (interval outside it), open. Margin +-0.5 pp; +-0.25 pp is reported. U and M are read at their own binding pairs.
- **Q2o.** Every condition: the added loss of the cell over the ideal cell; at most 0.25 pp (interval at or below), above (interval above), open. The same at 0.1 pp (the threshold of S5j) is reported.
- **Verdict per scenario and target:** PASS if no slot is different at +-0.5 pp and no condition is above 0.25 pp. Open outcomes are counted and reported; they do not fail it.
  - A PASS means that no slot is resolved different at +-0.5 pp and no condition is resolved above 0.25 pp. It does not show that each cell adds at most 0.25 pp: with the interval widths of S5j, a condition is shown above 0.25 pp only from a point estimate of about 0.35-0.47 pp (lower half-widths 0.10-0.22 pp, median 0.13), and a slot is shown different only beyond about +-0.6 pp (widths 0.17-0.38 pp, median 0.25). Wherever the verdict is used, it is given with the counts shown at most 0.25 pp and open, and equal at +-0.25 pp and open; the premise of equal accuracy rests on the latter.
  - A FAIL means that, for that scenario and target, the readings of Q1n, Q1nT and Q1nD (S5n, Reading of the classes) and the per-target Q3n counts of S5n do not stand. The failing slots and conditions are listed with the direction of the difference, the interval, and whether their group counts among the groups with advantage of Q1n. Q1o is two-sided as fixed: M better than U by more than 0.5 pp also fails it.
- **Reported**, per scenario and target and for the S5j cells at 0.2 and 0.3 LSB (one year; `unif`, s = 0.25 and 1): the counts at both margins and both thresholds; the point estimates within 0.25 pp; the added loss (all, U, M; without digits); the largest added loss of one dataset; the forest rms of the cell error under `unif` at one year (larger branch type) in LSB and over the condition's own L; the differences M - U. The same at the five reported points of this run (the forest rms there is also the one-year value under `unif`). Ties in the largest dataset value go to the first dataset in the order of E4 within a condition, and to the larger (value, dataset, condition name) across conditions. Per condition and slot, in `decision.json`: as in S5j (losses, changed predictions, per dataset and without digits, rms values, clipped shares, temperatures of the pair), at one year.

## Known before the freeze
- S5j Record: Q1j equal at +-0.5 pp in 95 of 95 slots, at +-0.25 pp in 54 (41 open); Q2j at 0.1 pp: 22 at most, 147 open, 2 above (two conditions of one cell, G U|dac_remap|0.3|48|INV_S, linear and nonlinear read, -40 -> 85 °C: +0.27 [0.12, 0.41] and +0.26 [0.12, 0.41] pp); the ideal cell loses 1.74 (W15) and 1.99 pp (W14) at one year with s = 1; the cells add median +0.04 pp (-0.09 to +0.27) at s = 1 and +0.10 pp at s = 0.25; with an activation-energy spread of 15 meV they add -0.46 to +0.33 pp per condition; the cost sits in U cells read at 85 °C; tolerable forest error 0.28 LSB [0.08, 0.46] for 0.1 pp and 0.48 LSB [0.33, 0.60] for 0.25 pp; the forest error of the final cells was 0.12-0.28 LSB (median 0.17), 0.39-0.87 of L (median 0.76).
- The S5j decision read with the criteria of this plan (one year, s = 1): PASS in all four scenarios and targets; Q2 at 0.25 pp: 126 at most, 45 open, 0 above; Q1 at +-0.5 pp: 95 equal. Two Part B cells of S5j were shown above 0.25 pp at kappa = 2 (Q3j): +0.43 [0.26, 0.59] and +0.61 [0.39, 0.84] pp.
- S5n Record: every number in it.
- Dev runs, with these files before they were final; both removed before the freeze:
  - `results/S5o_20261215_2116_smoke`: the first grid (one year; `unif` and s = 1). The 19 conditions of W15|linear|0.4 and W14|nonlinear|0.6 in both scenarios (10 linear and 9 nonlinear read, both nodes, both encodings), 8 units (iris and wine, splits 0 and 1, device seeds 0 and 1), 2 reference jobs. R1o: linear read 8.0e-15 pp and rms 0; nonlinear read 2.2e-10 LSB; limit check 1.1e-9 LSB. R2o: 38 comparisons. R4o passed. Jobs took 0.2-0.8 s. The S5j independent check, unchanged, compared 3257 values; 3246 agreed and 11 belonged to the Part B sections. The first version of the independent check was written and tested on this run.
  - `results/S5o_20261215_2132_smoke`: the final grid, the same conditions and units. R1o, R2o, R4o pass; R6o passes (288 values of the reference jobs; every field of the two reproduction jobs, which took 94 s each with 300 units); the readings agree (31 conditions and slots of this run, 266 of the S5j decision, at one year with `unif`, s = 0.25 and s = 1; largest deviation 0). The final independent check: R3o 5853 values (11 Part-B-only values set apart; the S5j check unchanged compares 5751 on this run), R5o 17645 values, none differs; ten copies of the run with planted faults (a count at t0, an R6o entry, a reproduction job changed or removed, flags and labels, an error-scale bin, a smoke marked as a main run, a removed cell job, a wrong total, a changed mean) each failed where the fault was planted.
  - The verdicts of both dev runs were printed. With two splits per dataset the intervals mean nothing, and they are not used. The error-scale section of the S5j check showed the cell errors of the dev conditions in 0.05 LSB bins between 0.10 and 0.60 LSB.
- A review of the draft (2026-12-15, a reader who had not seen the code) led to: the completeness rule and the totals; the pass rule of R3o; the meaning of PASS and FAIL; t0 and s = 0.25 as reported points; R6o; the extended R3o; R5o from the S5n records; the wording of Q1o; the corrected numbers above. None of them moved a threshold.
- Time: a reproduction job (S5j grid, four PCM settings, 300 units) took 94 s; a job of this grid has six points.

## Not modelled
- As S5j: the DAC grids and the update staleness are in the S5i loop, not in these forests; the input is not quantized; the binding pair of each condition only, U and M at their own binding pairs and at their own share of the error at t0 and one year (above); 50 forests of 16 trees; the AIHWKit statistics were fitted to PCM used as network weights.
- Row-level effects (match-line timing, the leakage of matched cells, crosstalk) are not in these forests: bound violations only, as S4n and S5j. For the cell pairs of S5a, the worst M/U ratio of the leakage weight was 1.01-2.00.
- The relaxed cells are not tested under the activation-energy spread (S5j: -0.46 to +0.33 pp per condition at 15 meV for the cells at 0.2 and 0.3 LSB) or at times between t0 and one year.
- The statistics are those of S5j: no correction for the number of conditions and slots per scenario and target (about 55 and 33), and percentile intervals over ten splits per dataset, which cover somewhat less than 95 %. A FAIL decided by one interval just beyond its threshold is reported with that interval.
- This step does not select cells. A FAIL removes the S5n statements for that scenario and target; it does not say which cells would pass.

## Record (after the freeze)

### Run
- Frozen at commit 58fa6e5 (protocol, plan, code and the independent check); no amendment.
- Smoke `results/S5o_20261215_2157_smoke` (2026-12-15 21:57 JST): 19 conditions and 2 reference jobs with 8 units, both reproduction jobs with 300 units. R1o, R2o, R4o and R6o pass; the readings agree. R3o 5853 values (11 Part-B-only values set apart), R5o 17645 values, none differs. Its jobs and both decision files equal those of the second dev run in every field but the run times. Its verdicts are not read.
- Main run `results/S5o_20261215_2159`: 225 jobs (221 conditions, 2 reference jobs, 2 reproduction jobs), 300 units each, two workers, three segments with a budget of 100 min: 21:59-23:39 (104 jobs), 23:39-01:21 (110), 01:21-01:32 (11). A condition took 99-140 s (median 113 s), 7.0 h of process time in all. No error in any segment, and no restart of the machine.
- Decide at 01:32 on 2026-12-16; R3o and R5o at 01:33 (132 s); the extended R3o at 01:35-02:03 (1682 s).

### Checks
- R1o passes: 221 conditions (36 linear read, 185 nonlinear read). Losses against `forest_2` of S4p within 6.6e-15 pp, uniform-drift rms 0; nonlinear read against `levels_any` of S5i within 2.3e-10 LSB, same clipping flags; limit check on 185 conditions, counts equal, rms within 1.3e-9 LSB; replica estimate with zero spread 0; ideal-cell formula 1.1e-16.
- R2o passes: 1326 comparisons.
- R4o passes (at init): 221 conditions; their 224 slots are the chosen slots of the S5n selections, each held once; the S5n gate, R5n, R7n and R8n passed; no pool failed R2n or differs from its recorded hash; the evaluation keys equal those of S5j.
- R6o passes: the two reference jobs equal those of S5j at t0 and one year with `unif`, s = 0.25 and s = 1 (5400 values each); the two reproduction jobs equal the stored S5j jobs in all 27 and 28 fields but the run time. The reinstalled environment reproduces S5j value for value.
- Complete: the totals are those of the plan (221 conditions, 131 slots with M and U), and each has an outcome. The readings agree with `decision.json` (352 conditions and slots) and with the S5j decision (266), largest deviation 0.
- R3o passes (`independent_check.json`): from the pools, the two reference jobs and a sample of 30 conditions that holds all 24 classes of read law, node and encoding, on 10 units, at all six points; from the stored counts, every table and label of `decision.json`; the R1j records. 49820 values, none differs; the 11 values of the Part B sections are set apart, and the run holds no Part B job, map, pooled map or error-scale check (674 comparisons).
- Extended R3o passes (`independent_check_extended.json`): 13 conditions with all 300 units at all six points (the four conditions above 0.25 pp; for each of the three passing scenarios and targets the condition with the highest lower interval end and the U and M conditions of the slot nearest to the margin): 50400 counts each of correct and changed predictions, 27000 values of a_hat and the error sums; 178256 values in all, none differs.
- R5o passes (in both runs of the check): the conditions, slots, pairings and totals from the S5n records; the counts, verdicts, rows and labels at all six points; the same reading of the S5j decision; the gate entries. 48846 values, none differs.

### Decisions
- Gate: R1o, R2o, R4o and R6o pass, the run is complete and the readings agree, so the labels are written. R3o with its extension and R5o pass, so they stand.
- Label point, one year with s = 1 (`decision_s5o.json`):

| scenario, target | verdict | Q1o at +-0.5 pp: different / open / equal | at +-0.25 pp: different / open / equal | Q2o at 0.25 pp: above / open / at most | point estimates within 0.25 pp |
|---|---|---|---|---|---|
| C, 0.4 LSB | PASS | 0 / 0 / 32 | 0 / 21 / 11 | 0 / 22 / 32 | 53 of 54 |
| C, 0.6 LSB | PASS | 0 / 5 / 31 | 0 / 14 / 22 | 0 / 41 / 17 | 50 of 58 |
| G, 0.4 LSB | PASS | 0 / 0 / 28 | 0 / 5 / 23 | 0 / 27 / 23 | 47 of 50 |
| G, 0.6 LSB | FAIL | 0 / 7 / 28 | 1 / 22 / 12 | 4 / 33 / 22 | 32 of 59 |

- **G at 0.6 LSB fails on Q2o.** Four conditions are shown above 0.25 pp, two cells in the two W14 groups, both at the input remap and read at 85 °C after programming at -40 °C:
  - U|dac_remap|0.3|10|INV_Sn2|1.3282|0.4743 (ff, 1.62 V), linear and nonlinear read: +0.64 pp [0.44, 0.85] each; forest error 0.57 LSB (0.86 of L);
  - M|dac_remap|0.2|4|INV_S|0.42|1 (sf, 1.62 V), linear and nonlinear read: +0.55 [0.35, 0.74] and +0.55 [0.35, 0.73] pp (0.550 and 0.545); forest error 0.55 LSB (0.92 of L).
  - W14 linear counts among the groups with advantage of Q1n in G at 0.6 LSB; W14 nonlinear does not (r_cell 0.810).
  - As fixed: for G at 0.6 LSB the readings of Q1n, Q1nT and Q1nD and the per-target Q3n counts of S5n do not stand.
- **C at 0.4 and 0.6 LSB and G at 0.4 LSB pass**: no slot is resolved different at +-0.5 pp and no condition is resolved above 0.25 pp. The S5n statements for them stand, with the meaning of a PASS fixed above:
  - shown at most 0.25 pp: 32 of 54 conditions (C 0.4), 17 of 58 (C 0.6), 23 of 50 (G 0.4); the others are open;
  - shown equal at +-0.25 pp: 11 of 32 slots (C 0.4), 22 of 36 (C 0.6), 23 of 28 (G 0.4); none is shown different.
  - C at 0.6 LSB passes with 41 of 58 conditions open and 8 point estimates above 0.25 pp (largest +0.46 [0.12, 0.80] pp); see also the readings at s = 0.25 and under `unif` below.

### Reported
- **Added loss, forest error and M - U at the label point** (min / median / max):

| scenario, target | added loss (pp) | U, median and max | M, median and max | forest error (LSB) | over L | M - U (pp) |
|---|---|---|---|---|---|---|
| C, 0.4 LSB | -0.06 / +0.05 / +0.25 | +0.12, +0.25 | -0.02, +0.18 | 0.12 / 0.24 / 0.38 | 0.29 / 0.54 / 0.86 | -0.26 / -0.11 / +0.21 |
| C, 0.6 LSB | -0.06 / +0.13 / +0.46 | +0.12, +0.46 | +0.20, +0.43 | 0.15 / 0.30 / 0.53 | 0.25 / 0.47 / 0.81 | -0.49 / +0.02 / +0.25 |
| G, 0.4 LSB | -0.10 / +0.09 / +0.35 | +0.23, +0.35 | +0.02, +0.23 | 0.25 / 0.33 / 0.39 | 0.59 / 0.77 / 0.88 | -0.20 / -0.02 / +0.15 |
| G, 0.6 LSB | -0.10 / +0.22 / +0.64 | +0.31, +0.64 | +0.05, +0.55 | 0.16 / 0.39 / 0.57 | 0.27 / 0.59 / 0.92 | -0.36 / -0.06 / +0.45 |

  - For comparison, the S5j cells read the same way: PASS in all four; added loss at most +0.13 (C 0.2), +0.21 (C 0.3), +0.16 (G 0.2) and +0.27 pp (G 0.3); forest error at most 0.18-0.28 LSB.
  - The ideal cell loses 1.74 pp (W15) and 1.99 pp (W14) at one year with s = 1, as in S5j.
- **The added loss follows the forest error** (221 conditions, one year, s = 1, by the forest rms of the cell error under `unif`): 0.1-0.2 LSB: median -0.03 pp, largest +0.18 (36 conditions); 0.2-0.3: +0.04, +0.20 (75); 0.3-0.4: +0.22, +0.43 (81); 0.4-0.5: +0.35, +0.44 (22); 0.5-0.6: +0.55, +0.64 (7). The median passes 0.25 pp between 0.3 and 0.5 LSB, where the S5j map put it (0.48 LSB [0.33, 0.60], from the error of the S5i cells scaled by kappa). Here the cells are real cells of that error.
- **By family and read temperature** (median and largest added loss): M read at -40 °C -0.01 and +0.43 pp (56 conditions), M read at 85 °C +0.22 and +0.55 (72); U read at -40 °C +0.08 and +0.46 (45), U read at 85 °C +0.23 and +0.64 (48).
- **The other points of the grid** (no label; counts as different / open / equal at +-0.5 pp and above / open / at most at 0.25 pp):

| point | C, 0.4 LSB | C, 0.6 LSB | G, 0.4 LSB | G, 0.6 LSB |
|---|---|---|---|---|
| one year, s = 0.25 | 0 / 3 / 29; 2 / 10 / 42 | 1 / 9 / 26; 7 / 26 / 25 | 0 / 2 / 26; 0 / 22 / 28 | 0 / 5 / 30; 6 / 34 / 19 |
| one year, `unif` | 0 / 4 / 28; 0 / 8 / 46 | 2 / 9 / 25; 3 / 9 / 46 | 0 / 1 / 27; 0 / 4 / 46 | 2 / 5 / 28; 1 / 12 / 46 |
| t0, s = 1 | 0 / 0 / 32; 0 / 0 / 54 | 0 / 0 / 36; 0 / 0 / 58 | 0 / 0 / 28; 0 / 0 / 50 | 0 / 0 / 35; 0 / 2 / 57 |
| t0, s = 0.25 | 0 / 0 / 32; 0 / 0 / 54 | 0 / 0 / 36; 0 / 0 / 58 | 0 / 0 / 28; 0 / 0 / 50 | 0 / 0 / 35; 0 / 2 / 57 |
| t0, `unif` | 0 / 3 / 29; 0 / 16 / 38 | 0 / 3 / 33; 0 / 27 / 31 | 0 / 1 / 27; 0 / 3 / 47 | 0 / 0 / 35; 0 / 6 / 53 |

  - At t0 nothing is shown above 0.25 pp or different at +-0.5 pp, at any setting. The 26 conditions that bind at a = 1 are among them.
  - At one year with the lower PCM noise (s = 0.25) the cell error costs more: 15 conditions are shown above 0.25 pp (C 0.4 LSB 2, C 0.6 LSB 7, G 0.6 LSB 6; up to +1.06 pp [0.68, 1.49]). 12 of them are U cells; 13 are at the supply node and read at -40 °C, and the other two are the U conditions of G at the input remap that fail at s = 1. With the criteria of the label applied at s = 0.25, C at 0.4 and 0.6 LSB and G at 0.6 LSB would fail and G at 0.4 LSB would pass. The S5j cells pass at s = 0.25 as well (none above 0.25 pp).
  - Under `unif` at one year 4 U conditions at 0.6 LSB are shown above (up to +0.83 pp [0.37, 1.30]).
  - Every slot shown different at any point has the lower loss on the M side (5 slots at +-0.5 pp: C 0.6 LSB one at s = 0.25 and two under `unif`, G 0.6 LSB two under `unif`; M - U from -0.87 to -1.02 pp). At +-0.25 pp and the label point one slot of G at 0.6 LSB is shown different with M higher (W15 v2_b+0.5, supply>dac_remap, +0.45 pp [0.29, 0.62]).
- **Datasets.** The largest added loss of one dataset at the label point: +1.20 pp (C 0.4 LSB, wine), +1.60 (C 0.6 LSB, wine), +1.08 (G 0.4 LSB, wine), +1.72 (G 0.6 LSB, synthetic). Without digits the added loss is at most +0.39, +0.65, +0.37 and +0.71 pp.
- **Clipping.** The clipped share of the analog bounds in the forests is at most 0.0007.
- **Reading.** At the model's PCM noise the cells chosen at 0.4 LSB keep the forest accuracy within the resolution of this test in both scenarios; at 0.6 LSB they do so in C only, with most conditions open, and not in G. The readings at s = 0.25 and under `unif` say that a quieter PCM tolerates less cell error: there the relaxed baselines lose accuracy first. A target of 0.6 LSB lies at the edge of what these forests tolerate; a target of 0.4 LSB lies inside it at s = 1.
