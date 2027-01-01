# S6g protocol: forests on the final cells of S6d

Plan: `experiments/S6g_config.json`; code: `experiments/S6g_forests.py`, `experiments/S6_replica_rule.py`. The programming, the PCM state, the input-referred bounds, the leakage weights, the segments and the stored unconstrained bounds are the functions of S5j, S5r, S6a and S6c, unchanged except for the supply rule.

Inputs, read only: the pairs and sign-off records of the selections of S6d, the pools and instruments of S5i to S5r and S6d.

## Why
- The final cells changed in S6d. Their accuracy has to be measured again: with ideal sensing (S5j, S5q), with the leakage in the sensing of an undivided and of a segmented match line (S5r, S6a), and with the unconstrained bounds held by the PCM (S6c).
- S6c took these effects for ten cells, without the spread of the off currents of the stored bounds and with nominal lower bounds. Here every final cell gets all of them together.

## What is done
- **Conditions.** The three of S5r (tt 27 °C, 1.8 V; ss, programmed at 27 °C and read at -40 °C, 1.62 V; ff, 27 to 85 °C, 1.98 V) with all arms, and the temperature pair of the largest budget of the cell in its sign-off (`signoff`), with ideal sensing.
- **Units.** Five data sets, 10 splits, 6 device seeds; right after programming and after one year; PCM noise as in S5r, 1024 replica devices for the drift factor.
- **Supply rule.** At the supply node with a nonlinear read the PCM voltage is V* with a_hat s(V*) = s(D), where a_hat is the drift factor estimated from the replica devices (S6d).
- **Arms.** Sensing: ideal; undivided row; segments of 16 and of 8 cells with an amplifier each. Unconstrained bounds: bypassed (as in S5j to S6a), or stored, the upper ones at 35 and 40 uS, the lower ones at 0.1 uS.
- **Stored bounds.** Every one has its own transistor instance and programming noise. Upper ones drift with the statistics of the 25 uS state (S6c); lower ones drift with the uniform factor a = (t / t0)^-0.049, have no read noise, take V0 of the nonlinear read at the lowest level (2.5 uS, as S6c), and count with their weight at the smallest input. A stored bound that is more than 3 LSB inside weighs the off current of its own pull-down. S6c used the nominal off current there; its check showed counts that differ by up to 0.19 percentage points in single units between the two readings.

## Criteria (fixed before the run)
- **Q1g.** Per selection, arm and set of conditions: distinct pairs whose accuracy difference (co-design minus baseline, mean of the five data sets, 95 % interval from 2000 resamples of the splits) lies within ± 0.5 percentage points at every condition and time (`EQUAL`), and the pairs with an interval below - 0.5 (`M_WORSE`) or above + 0.5 (`M_BETTER`) somewhere.
- **Q2g.** Per cell, arm and family: cells whose added loss against ideal sensing with bypassed bounds is shown to be at most 0.25 percentage points (upper end of the 95 % interval) at every condition and time.
- The arm to be stated for the complete cell is `m8|40`.
- Reported for every cell and arm: loss against the ideal 4-bit CAM and added loss, per data set and in the mean.

## Checks
- **R1g.** For a cell that S6a holds, at the input remap or with the linear read, the bypassed arms give the counts stored there.
- **R2g.** Ideal sensing with bypassed bounds equals the evaluation of S5j on five device seeds of one split, for every job.
- **R3g.** Full rows in SPICE for cells that S5r did not hold (three per family), as R4r of S5r. Reported: the decisions of circuit and rule.
- **R4g.** Independent check (`experiments/S6g_independent/`), written without reading the code of this step.
- **R5g.** The selections and sign-off records are unchanged at the end.
- Two workers, segments of at most 70 min. Smoke first.
- Corrected on 2026-12-24 at 20:05 JST, before the main run: the first code let the stored lower bounds drift with the factor estimated from the replicas instead of the uniform one. The independent check found it in the smoke run (8 of 1728 counts, matched rows only).

## Amendment 1 (2026-12-28, 10:25 JST; before any run on the selections of S6d)
- To limit the run time, the run takes one pair per scenario, target and node of the baseline instead of every chosen pair (`--pairs typical`): the two cells that most groups of that slot choose together, in the group where the larger of their two sign-off budgets is largest. Ties go to the smaller area ratio. The rule uses the stored selection only.
- Selection: `results/S6d_uniform_each_20261226_1500`. The rule gives eight pairs with 13 different cells. They stand for 33 of the 58 chosen pairs of groups and cells. In a slot at the input remap all groups choose the same two cells; at the supply node four to six of 10 to 12 do.
- The independent check derives the pairs with its own version of the rule (`S6d_independent/typical_pairs.py`).
- The counts of Q1g and Q2g are thus over these pairs and cells.

## Amendment 2 (2026-12-29, 13:55 JST; after the runs on the typical pairs)
- **Every chosen pair of both final selections** (`--pairs all`): `results/S6d_uniform_each_20261228_1929` and `results/S6d_decoupled_each_20261227_0815`, with their later rounds (S6d, amendment 4) where cells exceed their limit. The labels are then over all final cells; those over the typical pairs stay in the Record as a first sample.
- Results of the earlier runs are used again where cell, read law, conditions, pools and settings are the same.

## Amendment 3 (2027-01-01, 13:42 JST; after the uniform selection of the form `life`, before any forest on it)
- **The selections of the form `life` go through the same step** (S6d, amendment 5), one run per selection, every chosen pair (`--pairs all`). Arms, conditions, criteria and checks stay. Jobs, pools and instruments of the earlier runs are used again where they are the same.
- Why: in the form `life` only the larger leakage weight over the life is held within 5 % of the baseline. At one drift end the co-design cell may leak more: in the uniform selection 29 of 68 pairs exceed 1.05 there, by a factor of up to 1.74. The forests show whether that costs accuracy at that end.
- Read for it: Q1g with the complete cell (`m8|40`), right after programming and after one year, for the pairs above and below 1.05 in the form `each`.

## Not modelled
- The search transistors of the row are those of S5r. Line drops and tracking errors are in S6e.

## Record (after the freeze)

### 2026-12-28: `results/S6g_20261228_1023` (typical pairs of `S6d_uniform_each_20261226_1500`; run 2026-12-28, 10:26 to 15:41 JST)
- Eight pairs with 13 cells (14 with the error column), seven of them different; the pair C, 0.2 LSB and the pair G, 0.3 LSB at the input remap are the same two cells. 56 jobs of 300 units; 38 pools and 18 read-point instruments built here.
- Checks: R1g 9 jobs, 43,200 values, all equal; R2g 5600 values, all equal; R3g five cells, 120 rows, the circuit and the rule decide alike in 118; R5g nothing changed. R4g: 186,142 values, 0 differ. In four counts of matched rows (undivided row) the check has one row more: the sum of that row lies within 1e-5 of the threshold, where the two evaluations of the weights no longer agree; no prediction changes. The check had first counted the row checks per cell instead of per job; "three per family" are three jobs, and the baselines have two here, one new cell at two conditions.
- **Q1g** (accuracy of the co-design cell minus that of its baseline, seven distinct pairs):

| Sensing, unconstrained bounds | Three conditions | Range of the difference (percentage points) |
|---|---|---|
| ideal, bypassed | EQUAL 7 of 7 (sign-off pair: 7 of 7) | -0.14 to 0.21 |
| undivided row, bypassed | EQUAL 6, M_WORSE 1 | -0.74 to 0.03 (stored bounds: down to -0.78) |
| segments of 16, stored at 40 uS | EQUAL 6, one open | -0.39 to 0.04 |
| **segments of 8, stored at 40 uS** (the complete cell) | **EQUAL 7 of 7** | **-0.17 to 0.06** |

- With the effects of this step together and segments of eight cells, the two designs thus have the same accuracy in every pair, condition and time in the mean of the five data sets, within 0.3 percentage points at the ends of the intervals. Line drops (S6e), the error of the extracted cell (S6h), the write path (S6f) and an error of the sense amplifier are not in it. On single data sets the difference can be larger: the co-design cell of G, 0.2 LSB, at the input remap is 0.50 percentage points behind on the synthetic set (ff, right after programming). The one pair that falls behind with a long row is G, 0.2 LSB, at the input remap (D = 0.2 V), at ff, 1.98 V, right after programming.
- Loss of the complete cell against the ideal 4-bit CAM: baselines 0.03 to 0.55 right after programming and 1.61 to 2.17 after one year; co-design cells 0.00 to 0.72 and 1.67 to 2.23. With ideal sensing the losses after one year are 1.62 to 1.92: the PCM drift statistics decide them, not the transistors.
- **Q2g.** The leakage is not below the limit of 0.25 percentage points in any cell of either design: with segments of eight cells it adds 0.20 to 0.71 (baselines) and 0.21 to 0.87 (co-design) right after programming, and -0.09 to 0.41 and -0.05 to 0.54 after one year. With segments of 16 the largest value is 1.48 and 1.86, undivided 2.58 and 3.31. It is largest where the loss is still small: before the drift the currents are highest. The cells at the input remap carry it; at the supply node the complete cell loses at most 0.38 right after programming and 0.04 after one year.
- The unconstrained bounds held by the PCM at 40 uS change the loss by -0.01 to 0.04 percentage points. The bypass of the earlier steps was not an advantage for either design.
- The largest loss of one data set with the complete cell is 6.9 percentage points (synthetic, co-design cell of G, 0.2 LSB, at the input remap, ff, one year; 6.7 for its baseline).

### 2027-01-01: `results/S6g_20261230_0429` (every pair of `S6d_uniform_each_20261230_0305` and `S6d_decoupled_each_20261230_0208`; run 2026-12-30, 20:24 to 2027-01-01, 01:41 JST)
- 58 and 50 pairs, 55 and 50 of them different; 98 baselines and 76 co-design cells, counted with their error columns. 696 jobs of 300 units, 48 of them taken over from the first run (same cells, pools and settings). 488 pools and 195 read-point instruments, of which 276 and 153 lie in the folder of this run (31 and 15 from the first run).
- Checks: R1g 30 jobs, 144,000 values, all equal; R2g 69,600 values, all equal; R3g six cells that S5r did not hold, 144 rows, the circuit and the rule decide alike in 143 (the other row lies at 1.0003 of the threshold); R5g nothing changed. R4g: 1,278,823 values, 0 differ; 60 jobs were evaluated again from the pools and instruments, and 30 pools and 30 instruments were simulated again. In ten counts of matched rows the check has one row more, at the threshold, as in the first run; no prediction changes. The check had first counted the sign-off pair in the labels of Q2g, which cover the three conditions; with that pair the bounds stored at 35 uS add at most 0.035 percentage points instead of 0.032, and no count changes.
- **Q1g** (accuracy of the co-design cell minus that of its baseline; different pairs; range of the means over pairs, conditions and times in percentage points):

| Sensing, unconstrained bounds | Uniform baselines, 55 pairs | Range | Decoupled baselines, 50 pairs | Range |
|---|---|---|---|---|
| ideal, bypassed | EQUAL 55 (sign-off pair: 55) | -0.18 to 0.16 | EQUAL 50 (50) | -0.18 to 0.24 |
| undivided row, stored at 40 uS | EQUAL 47, M_WORSE 1, M_BETTER 4, 3 open | -0.63 to 2.65 | EQUAL 47, M_BETTER 3 | -0.31 to 2.91 |
| segments of 16, stored at 40 uS | EQUAL 51, M_BETTER 4 | -0.34 to 1.49 | EQUAL 47, M_BETTER 3 | -0.16 to 1.62 |
| **segments of 8, stored at 40 uS** (the complete cell) | **EQUAL 51, M_BETTER 4** | **-0.26 to 0.71** | **EQUAL 47, M_BETTER 3** | **-0.21 to 0.76** |

- The one pair that falls behind with the undivided row is again one of G, 0.2 LSB, at the input remap with D = 0.2 V, at ff, right after programming (-0.63).
- **With the complete cell the co-design is worse in no pair.** The 98 pairs with both cells at the same node are all equal: the means differ by -0.16 to 0.13, and the intervals end at -0.27 and 0.23. The other seven pairs have a baseline at the supply node with D = 0.15 V and a co-design cell at the input remap with D = 0.3 V. There the co-design is ahead by 0.41 to 0.76 right after programming: with the smaller D of the baseline the divider node moves less per LSB, so that a cell just inside its bounds leaks more and one just outside draws less. After one year the means differ by -0.26 to 0.24. This gain belongs to the choice of node and D, not to the shape of the divider.
- **Q2g.** The leakage is below the limit of 0.25 percentage points in no cell of either design. Right after programming, what it adds with segments of eight cells follows D more than the node or the design:

| D (V) | Baselines, after programming | Co-design, after programming | Baselines, one year | Co-design, one year |
|---|---|---|---|---|
| 0.3 | 0.18 to 0.43 | 0.19 to 0.49 | -0.08 to 0.28 | -0.07 to 0.33 |
| 0.2 | 0.40 to 0.73 | 0.42 to 0.86 | -0.01 to 0.41 | -0.02 to 0.58 |
| 0.15 | 0.63 to 1.24 | 0.76 to 1.28 | 0.07 to 0.31 | 0.09 to 0.34 |

  After one year it is larger at the input remap (at D = 0.2 V 0.23 to 0.58, at the supply node -0.02 to 0.20). The largest values are 2.58 and 2.71 with segments of 16, and 4.60 and 4.83 with the undivided row, all at D = 0.15 V. The first run had no cell with D = 0.15 V; its statement that the cells at the input remap carry the leakage does not hold for those.
- Loss of the complete cell against the ideal 4-bit CAM: baselines 0.02 to 1.07 right after programming and 1.48 to 2.24 after one year; co-design cells -0.02 to 1.14 and 1.52 to 2.30. With ideal sensing the losses after one year are 1.48 to 2.22: the drift statistics of the PCM decide them, as in the first run.
- The unconstrained bounds held by the PCM at 40 uS change the loss by -0.01 to 0.06 percentage points over all arms, and by -0.01 to 0.03 with segments of eight cells.
- On single data sets the differences are larger: the co-design is ahead by up to 2.51 percentage points (synthetic, ff, right after programming) and behind by up to 0.96 (digits, ff, after one year), both in the seven pairs across the nodes. The largest loss of one data set with the complete cell is 6.99 percentage points (synthetic, co-design cell with D = 0.2 V at the input remap, ff, one year; 6.73 for its baseline).

### 2027-01-02: `results/S6g_20270101_1342` (every pair of `S6d_uniform_life_20270101_1235`, amendment 3; run 2027-01-01, 13:44 to 2027-01-02, 07:32 JST)
- 68 pairs, 65 of them different; 49 baselines and 62 co-design cells, counted with their error columns. 444 jobs of 300 units: 312 are those of `S6g_20261230_0429` (same cells, pools and settings), 132 are new, with 78 new pools and 21 new instruments. The 142 pools and 84 instruments taken over are listed with their hashes in `taken_over.json`.
- Checks: R1g 30 jobs, 144,000 values, all equal; R2g 44,400 values, all equal; R3g six cells, 144 rows, the circuit and the rule decide alike in 143 (the other row has a value just outside an upper bound: 1.10 of the threshold with the full weight of that branch, 0.17 without it, and the circuit lies between); R5g nothing changed. R4g: 919,209 values, 0 differ; 60 jobs were evaluated again from the pools and instruments, and 30 pools and 30 instruments were simulated again. In 30 counts of matched rows the check has one row more or less at the threshold, as before; no prediction changes.
- **Q1g** (accuracy of the co-design cell minus that of its baseline; range of the means over pairs, conditions and times in percentage points). The last two columns split the pairs at the leakage condition of the form `each` (counts in the order EQUAL, M_WORSE, M_BETTER, open):

| Sensing, unconstrained bounds | All 65 pairs | Range | 36 pairs within the form `each` | 29 pairs beyond it |
|---|---|---|---|---|
| ideal, bypassed | EQUAL 65 (sign-off pair: 65) | -0.23 to 0.23 | EQUAL 36 | EQUAL 29 |
| undivided row, stored at 40 uS | EQUAL 48, M_WORSE 3, M_BETTER 6, 8 open | -0.88 to 2.65 | 31, 1, 1, 3 | 17, 2, 5, 5 |
| segments of 16, stored at 40 uS | EQUAL 58, M_BETTER 5, 2 open | -0.60 to 1.49 | 35, 0, 1, 0 | 23, 0, 4, 2 |
| **segments of 8, stored at 40 uS** (the complete cell) | **EQUAL 60, M_BETTER 2, 3 open** | **-0.46 to 0.71** | 35, 0, 1, 0 | 25, 0, 1, 3 |

- **With the complete cell the co-design is worse in no pair, but one pair leans that way.** U supply 0.3 k48 INV_Sn2 2.9098/1.0392 against M dac_remap 0.3 k4 INV_S 0.84/1.4 stays open: -0.46 at ff after one year, interval -0.65 to -0.28 (-1.30 on digits). The other two open pairs lean to the co-design (0.66 at most; their baselines have D = 0.15 V).
- **Where the form `life` matters.** Seven pairs set a co-design cell at the input remap against a baseline at the supply node with the same D = 0.3 V. After one year these cells leak 1.68 to 1.74 times as much as their baselines at the worst condition of each pair; right after programming the ratio stays within 1.05. In the undivided row all seven lose accuracy after one year (-0.46 to -0.88 at ff; two M_WORSE, five open). Segments of eight cells bring six of them back to EQUAL (-0.25 to 0.18); the seventh is the pair above. The form `each` excludes all seven. The third M_WORSE of the undivided row is the pair of `S6g_20261230_0429` at the input remap with D = 0.2 V. The other 22 pairs beyond that form exceed it by less (1.05 to 1.22): the 17 at one node are EQUAL with every sensing, and the five across the nodes with different D are ahead right after programming (0.21 to 0.66 with segments of eight), as in `S6g_20261230_0429`.
- **The 52 pairs at one node are all equal** with segments of 16 and of 8 cells (complete cell: -0.16 to 0.10, intervals from -0.28 to 0.20).
- **Q2g.** As before, the leakage is below the limit of 0.25 percentage points in no cell of either design. With segments of eight cells it adds 0.18 to 1.17 (baselines) and 0.20 to 1.24 (co-design) right after programming, -0.08 to 0.41 and -0.06 to 0.58 after one year.
- Loss of the complete cell against the ideal 4-bit CAM: baselines 0.02 to 1.04 right after programming and 1.48 to 2.24 after one year; co-design cells -0.02 to 1.13 and 1.52 to 2.30. The stored unconstrained bounds change the loss by -0.013 to 0.015 with segments of eight cells.
- **What follows for the two forms.** The form `life` finds a co-design cell in every array case and costs no accuracy at one node. Across the nodes, at equal D, it admits cells whose leakage after one year shows in an undivided row. With segments of eight cells one of these seven pairs stays undecided. The form `each` stays the main result; the form `life` needs short segments.
