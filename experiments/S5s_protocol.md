# S5s protocol: what the final cells of S5p tolerate (the S5k step on the cells chosen with the leakage condition)

Frozen before the smoke run. Plan: `experiments/S5s_config.json` and, unchanged, `experiments/S5k_config.json`; code: `experiments/S5s_tolerance.py`, which runs `experiments/S5k_sensitivity.py` unchanged with a confirmed S5p run in the place of the S5i run.

Inputs, read only:
- the confirmed S5p runs of both forms, `results/S5p_each_20261216_1142` and `results/S5p_life_20261216_1441`: their final conditions with the stored model values, pool values and terms, and their device pools;
- everything the S5k step reads besides the run (the S5i functions, the S5f selections for one check);
- the S5k run `results/S5k_20261211_1504` (its condition records), for the comparison.

No selection is repeated here. Every number is a property of the cells that S5p chose.

## Why
- S5k gave the tolerances of the final cells of S5i: the update threshold of the compensation, the activation-energy spread in the cell budget (the S4t book-keeping) and a common temperature factor of the PCM. S5p replaced co-design cells of S5i by cells that also meet the leakage condition. Of the 144 final conditions of the form `each`, 50 are not conditions of S5i; of the 164 of the form `life`, 56 are not (S5q). The statements that rest on S5k describe cells that are no longer the final ones.
- The new cells were sized by the same rule and signed off on their pools at the same limits, so I expect them to tolerate what the cells of S5i tolerate, within the scatter that the grid of sizes leaves. This step checks it; it is a restatement, not a new question.

## What is done
- **The S5k step on each S5p run.** Parts A, B and C of the S5k protocol, with its plan and code unchanged: update thresholds r = 0.0025, 0.005, 0.011 and 0.02 (centred and one-sided staleness, model and pools), the tolerated r, the tolerated activation-energy spread and the smallest read-temperature span at 15 meV, the tolerated range of a common PCM temperature factor on the pools of the binding pair, and the two device options. Of the S5k plan only the run is replaced (`s5i_run`), by the S5p run of the form. As in the S5p runs, the S5i functions read the range records of the S5i selection folder besides those of the run. The S5k code writes its files (`conditions.json`, `decision.json`, `run_info.json`) into `results/S5s_<form>_<stamp>`, in its own format; they name the experiment S5k.
- **Comparison with the S5k run.** A condition is identified by scenario, cell, error column, limit and binding pair; its name is these five, in this order, separated by single spaces, the limit written as the shortest decimal that gives the stored number (0.2, 0.22000000000000003). For every condition that the S5k run also holds, every stored value of its record is compared with the S5k record (R5s). The slot lists are left out: a cell can serve other slots in the S5p selections.
- **Reading.** The counts and quartiles of the S5k decision, with its definitions, over: all conditions of the run (`all`); the conditions shared with the S5k run (`shared_with_s5k`); the new conditions (`new`); the new conditions of each family (`new_M`, `new_U`). A subset without conditions is stored as null. The same over the 171 conditions of the S5k run, for reference (`s5k_run_all`, from the condition records of the S5k run). The definitions, as in S5k:
  - per update threshold, a condition is within if its model lower bound and its pool value are both at or below L (centred staleness; the one-sided count likewise);
  - the activation-energy part counts the conditions that have an activation-energy record (stored when at least one point of the condition, a model point of a pair of its scenario or a pool point of its binding pair, has a term per meV other than zero); the tolerated spread is the smallest over these points, the span the smallest read-temperature span at 15 meV over them;
  - the temperature-factor counts are per device option and read law; the count at the own pair is over the conditions whose pair has two temperatures; the tolerated factor range and the temperature difference between replicas and array are over the conditions of both read laws;
  - quartiles over the finite values, by linear interpolation between the sorted values.
- **The new conditions.** Listed in the order of the run, by name (`new_conditions`), and in the same order each with its tolerated r, tolerated spread, smallest span, tolerated factor range (low, high) and, per device option, whether it is within the budget at every factor of its scenario (`new_conditions_detail`).
- **The summary over all conditions must equal the decision that the S5k code wrote:** per update threshold the conditions within (centred and one-sided), the quartiles of the tolerated r, the temperature-factor counts, the tolerated factor range with its counts, the quartiles of the temperature difference between replicas and array, the conditions per scenario and family (against the numbers behind the quartiles of the tolerated r per group), the conditions with an activation-energy record (against the numbers behind the quartiles of the spread, summed over the groups) and the Q2k label.
- **Smoke.** The smoke of S5k: the first 6 conditions of the run (the first 6 final conditions of the S5p run, in its order), and the counts of S5i amendment 2 not computed. Neither the labels nor the three conditions of the restatement are read on a smoke.
- **Reading again.** `decide --run <folder>` repeats R5s, R6s, the reading, the labels and the three conditions from the files of a finished run and writes `decision_s5s.json` again; it computes nothing of the S5k step.

## Checks
- **R1s, R2s, R3s.** R1k, R2k and R3k of the S5k protocol, on the S5p run: the budget values at the update threshold of the run equal the stored ones (model lower bound and pool value, within 1e-9), the limiting points at the tolerated r and spread equal L within 1e-9 L, and the counts of S5i amendment 2 on the 175 S5f records; the activation-energy term per meV against the S4t values within 1e-3 LSB; the pool error at factor 1 against the stored one within 1e-12 LSB, the second path within 1e-9 LSB and the data-line formula within 2 %.
- **R4s.** The S5k independent check (`experiments/S5k_independent/s5k_independent_check.py`, written without reading `S5k_sensitivity.py`; unchanged), run on the folder with `--all --amendment-2`: parts A, B and C of every condition from the records and the pools, and the S5k decision.
- **R5s.** Every condition of the run that the S5k run also holds has the values of the S5k record: every number within 1e-9 relative (of the larger of 1 and the two magnitudes), every flag, string and list length equal, no value present on one side only. Counted as values: every entry of the record that is not a list or a table, and the length of every list; `numbers` counts those of them that are numbers (the list lengths included). A value present on one side only counts as one value and as a difference.
- **R6s.** At the start: the S5p run is of the form, is confirmed (the status of its state file), and passed its gate (`decision_s5p.json`) and R7p, R8p, R10p and R11p (the files named in the plan); the conditions are the final conditions of the run (the rows of the confirmation of its last round), distinct, and hold exactly the chosen slots of its selections, each once; the S5k run passed its gate and R4k. The counts stored with R6s are those of the S5p run, in a smoke too.
- **R7s.** Independent check of what this step adds (`experiments/S5s_independent/s5s_independent_check.py`, written without reading `S5s_tolerance.py` or `S5k_sensitivity.py`): the conditions of the run against the final conditions of the S5p run; the pairing with the S5k run; R5s; the numbers of the shared and the new conditions, the list of the new ones and the values listed with them; every count and quartile of `decision_s5s.json` from `conditions.json` (those of `s5k_run_all` from the condition records of the S5k run); the summary against the S5k decision of the run; the three conditions of the restatement; the gate and the labels. It does not compute the values inside the condition records again: that is R4s.
- The summary over all conditions equals the S5k decision of the run (the same definitions, written twice).

The labels are written only if R1s, R2s, R3s, R5s and R6s pass and the summary equals the decision. They stand only if R4s and R7s pass.

## Criteria
Counts with no pass mark, as in S5k, per form:
- **Q1s.** Q1k: conditions whose model lower bound and pool value stay at or below L, per update threshold (centred case).
- **Q2s.** Q2k: the S4t book-keeping, cells tolerating 15 meV.
- **Q3s.** Q3k: linear-read conditions within the budget at every factor of their scenario for the coefficient of -0.3 % per K.
- **What the restatement says** (fixed here; the dev values under Known were seen before). The statements that rest on S5k carry over to the final cells of a form if, over all conditions of its run: (i) every condition is within the budget at r = 0.0025 and at r = 0.005 with centred staleness (the statement "about 140 updates or more in the first year"); (ii) no condition with an activation-energy record tolerates 15 meV in the S4t book-keeping; (iii) no condition is within the budget at every Arrhenius factor of its scenario, and fewer than half of the conditions (both read laws together; twice the count below the number of conditions) are within at every factor of their scenario for the coefficient of -0.3 % per K (the scope condition on the temperature dependence of the PCM). The code writes the three conditions with their counts into `decision_s5s.json` (`criteria`; the thresholds and the two device options are named in the plan). Where one of these does not hold, the statement is rewritten for the final cells with the counts of this step. The numbers that the paper quotes (counts per update threshold, tolerated r, tolerated spread, factor range) are in any case those of this step for the form `each`.
- **Reported:** everything S5k reports, for all conditions of the run; the counts and quartiles for the shared and the new conditions and for the S5k run; the new conditions by name with their tolerated r, spread and factor range; the three conditions of the restatement with their counts; R5s with the number of values compared.

## Known before the freeze
- S5k (Record of its protocol): Q1k 171, 171, 148 and 113 of 171 at r = 0.0025, 0.005, 0.011 and 0.02 (one-sided at 0.005: 154); tolerated r at least 0.0057, median 0.023; Q2k 0 of 171; Q3k 8 of 34 linear-read conditions; no condition within at every Arrhenius factor.
- S5q: the conditions of both forms and how many S5j did not evaluate (50 and 56); under ideal sensing they add at most 0.25 pp (one of `life` open).
- Dev runs (2026-12-18; their folders are removed before the freeze): the unchanged S5k code on both S5p runs, first through a scratch driver, then through this code.
  - `each`: 144 conditions; 94 are conditions of the S5k run, with all 54360 compared values equal (largest relative deviation 0); 50 are new, all of family M (C 24, G 26), so `new_U` is empty. The gate passed (R1k with the amendment-2 counts 13, 2 and 0 of 175; R2k 0.11607 and 0.18148; R3k).
    - Q1k 144, 144, 128 and 94 of 144 (one-sided 144, 133, 81 and 50); tolerated r at least 0.0057, median 0.0286. Q2k 0 of 144. Q3k 8 of 23 linear-read conditions; both read laws together 41 of 144; no condition within at every Arrhenius factor.
    - The new conditions: within at all four r (one-sided at 0.02: 34 of 50); tolerated r at least 0.0224, median 0.0438; tolerated spread 0.37 to 1.88 meV; within at every factor for -0.3 % per K: 34 of 50.
  - `life`: 164 conditions; 108 shared, with all 62462 compared values equal; 56 new, all of family M (C 28, G 28). The gate passed.
    - Q1k 164, 164, 142 and 108 of 164 (one-sided 164, 147, 95 and 62); tolerated r at least 0.0057, median 0.0307. Q2k 0 of 164. Q3k 13 of 31; both read laws together 51 of 164; no condition within at every Arrhenius factor.
    - The new conditions: within at all four r (one-sided at 0.02: 40 of 56); tolerated r at least 0.0224, median 0.0496; within at every factor for -0.3 % per K: 39 of 56.
  - The three conditions of the restatement hold in both dev runs. They were worded knowing this; the share for -0.3 % per K (41 of 144 and 51 of 164) is larger than in S5k (18 of 171), because most of the new conditions are within at every factor.
  - The S5k independent check with `--all --amendment-2` on the dev runs: `each` 83397 values, none differs; `life` 94957 values, none differs; on the two smokes 3561 and 3559 values, none differs.
  - Planted changes on scratch copies of a dev run, read again with `decide`: a number, a string and a list length of a shared record (R5s fails), a number of a new record, a count and the Q2k label of the S5k decision (the summary differs from the decision), a failed S5k gate, a spread of 15 meV (condition (ii) does not hold), a record without an activation-energy part and one without a tolerated factor range (no error; the summary differs from the decision): each seen at the planted place, the labels not written. R6s with the two S5p runs exchanged fails, as it should.
  - numpy printed the RuntimeWarnings of the S5k run (mean of an empty slice; invalid value in a division; S5k Record), once per worker process.
  - The wording of the three conditions, here and in the plan, was fixed after these values were seen (noted under Criteria). Nothing else in the plan was changed after seeing them.
- The independent check (R7s) was written from this protocol, the plans and the stored dev runs before the freeze, in three passes; the questions of its writer led to the definitions under "What is done" and "Checks" (which conditions each count runs over, what R5s counts, the order and the name format of the lists) and to `new_conditions_detail` and `criteria` being stored. On the dev runs it compares 56769 (`each`), 65109 (`life`), 2070 and 3166 (smokes) values; none differs. Planted changes on scratch copies: those of its writer (among them reordered and shortened lists of two or more items, a swapped pair of condition records, a second slot in a slot list, flipped gate entries) and 15 of mine (a quartile of a subset, a count of the S5k reference, a binding pair, the number of new conditions, a value and the order of the listed new conditions, a label, a count and a flag of the three conditions, the order of the condition records, a quartile of the S5k decision, the form, a filled empty subset, the gate) each failed at the planted place; three unchanged copies passed. It takes the form from the name of the run folder.
- The S5p run folders also hold the plain output of the S5i check (`independent_check.json`), which names the two items of the exclusion list as differences (S5p Record); R8p under S5p amendment 1 is `independent_check_r8p.json`, the file that the plan names.
- Time: a run takes about 14 min for `each` (850 s) and took 30 min for `life` next to another job, on two workers; the S5k independent check with `--all --amendment-2` 26 min (`each`) and 24 min (`life`); a smoke about 1 min and its S5k check under 1 min; `decide` and the R7s check take seconds.

## Not modelled
- Everything listed in the S5k protocol under Not modelled: the binding pair only in the pools; the replica term of the drift factor a in part C; a factor common to all devices only; the temperature difference between replicas and array only as arithmetic; the temperature dependence of drift; read disturb at the supply-node read voltages; point estimates.
- The leakage of the cells (S5p, S5r). A temperature factor of the PCM also moves the divider nodes of matched cells and with them the leakage weights; S5r reads the leakage at the three conditions of the leakage condition with a PCM that has no temperature factor.
- No selection is repeated: a design made for a wider range of factors or a larger update threshold would choose other cells.

## Record (after the freeze)

### Run
- Frozen at commit cda4e31 (2026-12-18). The smokes and the main runs used the frozen plan and code (hashes in `run_info.json` and `decision_s5s.json`).
- Smoke of the frozen code: `results/S5s_each_20261218_0950_smoke` and `results/S5s_life_20261218_0952_smoke`, 6 conditions each. The gate, R4s and R7s pass on both (table below). As fixed, neither the labels nor the three conditions are read on a smoke.
- Main runs, one after the other on two workers: `results/S5s_each_20261218_0953` (144 conditions, 649 s) and `results/S5s_life_20261218_1011` (164 conditions, 948 s).
- A first main run of `life` (started 10:04) was stopped by a restart of the machine at 10:11, before the S5k code had written a result (it writes its records at the end of a run). Its folder held only the copy of the plan and the first line of the log and is not kept. The run was started again unchanged at 10:11; the numbers of `life` are those of this second run.
- numpy printed the RuntimeWarnings named under Known, once per worker process (`stdout.log`). The infinite values in the condition records (660 and 688) all belong to the 0.2 eV option, as in S5k: points at which a level has no usable instance.
- The main runs hold the values of the dev runs: `conditions.json`, `decision.json` and `decision_s5s.json` are equal apart from dates and file hashes.
- No amendment.

### Checks

|  | `each`, smoke | `life`, smoke | `each` | `life` |
| --- | --- | --- | --- | --- |
| run folder | `S5s_each_20261218_0950_smoke` | `S5s_life_20261218_0952_smoke` | `S5s_each_20261218_0953` | `S5s_life_20261218_1011` |
| conditions | 6 | 6 | 144 | 164 |
| time of the run (s) | 26.1 | 27.0 | 648.8 | 947.6 |
| R1s: largest deviation (model, pools, tolerated r, tolerated spread) | pass: 2.22e-16 | pass: 1.11e-16 | pass: 2.22e-16 | pass: 2.22e-16 |
| R1s: counts of S5i amendment 2 (r = 0.011, 0.005, 0.0025) | not computed | not computed | 13, 2, 0 of 175 | 13, 2, 0 of 175 |
| R2s: term per meV (LSB) | pass: 0.11607, 0.18148 | pass: 0.11607, 0.18148 | pass: 0.11607, 0.18148 | pass: 0.11607, 0.18148 |
| R3s: pool error at factor 1 / other path (LSB) / data-line formula | pass: 0 / 0 / 0.041 % | pass: 0 / 1.52e-10 / 0.041 % | pass: 0 / 2.44e-10 / 0.071 % | pass: 0 / 2.44e-10 / 0.071 % |
| R5s: shared conditions; values (numbers) compared; differing; largest relative deviation | pass: 2; 1124 (1015); 0; 0 | pass: 4; 2250 (2033); 0; 0 | pass: 94; 54360 (48558); 0; 0 | pass: 108; 62462 (55790); 0; 0 |
| R5s: shared conditions whose slot lists differ (not compared) | 0 | 0 | 0 | 0 |
| R6s: source run confirmed and checked; conditions / slots / chosen slots of the source run | pass: 144 / 144 / 144 | pass: 164 / 164 / 164 | pass: 144 / 144 / 144 | pass: 164 / 164 / 164 |
| summary equals the S5k decision | pass | pass | pass | pass |
| gate | pass | pass | pass | pass |
| R4s: values compared; differing; pool evaluations; time (s) | pass: 3561; 0; 360; 42 | pass: 3559; 0; 360; 43 | pass: 83397; 0; 10944; 1457 | pass: 94957; 0; 12432; 1660 |
| R4s: counts of amendment 2 by the check | 13, 2, 0 | 13, 2, 0 | 13, 2, 0 | 13, 2, 0 |
| R7s: values compared; differing | pass: 2070; 0 | pass: 3166; 0 | pass: 56769; 0 | pass: 65109; 0 |
| infinite values in `conditions.json`, by device option | {} | {} | {arrhenius_0.2eV: 660} | {arrhenius_0.2eV: 688} |

All checks pass in the four runs. The labels of the main runs stand.

### Results

#### Conditions

|  | `each` | `life` | S5k run |
| --- | --- | --- | --- |
| conditions | 144 | 164 | 171 |
| C U | 41 | 41 | 41 |
| C M | 31 | 42 | 49 |
| G U | 38 | 38 | 38 |
| G M | 34 | 43 | 43 |
| shared with the S5k run | 94 | 108 |  |
| new | 50 | 56 |  |
| new, C M | 24 | 28 |  |
| new, G M | 26 | 28 |  |
| new, C U | 0 | 0 |  |
| new, G U | 0 | 0 |  |

#### Q1s: update threshold (centred staleness; one-sided in brackets)

| r | updates in the first year (drift alone) | `each` within | exceed: model / pools | largest B/L | `life` within | exceed: model / pools | largest B/L | S5k run within |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.0025 | 280 | 144 of 144 (144) | 0 / 0 | 0.9970 | 164 of 164 (164) | 0 / 0 | 0.9970 | 171 of 171 (171) |
| 0.005 | 140 | 144 of 144 (133) | 0 / 0 | 0.9991 | 164 of 164 (147) | 0 / 0 | 0.9991 | 171 of 171 (154) |
| 0.011 | 64 | 128 of 144 (81) | 2 / 16 | 1.0102 | 142 of 164 (95) | 2 / 22 | 1.0102 | 148 of 171 (89) |
| 0.02 | 35 | 94 of 144 (50) | 43 / 47 | 1.0418 | 108 of 164 (62) | 46 / 53 | 1.0418 | 113 of 171 (53) |

The new conditions, per update threshold (one-sided in brackets):

| r | `each` new within | largest B/L | `life` new within | largest B/L |
| --- | --- | --- | --- | --- |
| 0.0025 | 50 of 50 (50) | 0.9741 | 56 of 56 (56) | 0.9741 |
| 0.005 | 50 of 50 (50) | 0.9750 | 56 of 56 (56) | 0.9750 |
| 0.011 | 50 of 50 (50) | 0.9801 | 56 of 56 (56) | 0.9801 |
| 0.02 | 50 of 50 (34) | 0.9947 | 56 of 56 (40) | 0.9947 |

Use of the limit at the update threshold of the run (the larger of model lower bound and pool value over L; read from the condition records):

| conditions | `each`: n; median; largest | `life`: n; median; largest |
| --- | --- | --- |
| shared, baseline cells (U) | 79; 0.981; 0.997 | 79; 0.981; 0.997 |
| shared, co-design cells (M) | 15; 0.977; 0.997 | 29; 0.959; 0.997 |
| new (all M) | 50; 0.786; 0.974 | 56; 0.784; 0.974 |

Tolerated r (min / q1 / median / q3 / max):

| conditions | `each` | `life` | S5k run |
| --- | --- | --- | --- |
| all | n 144: 0.005745 / 0.01301 / 0.02855 / 0.04965 / 0.07548 | n 164: 0.005745 / 0.01301 / 0.03071 / 0.0525 / 0.07548 | n 171: 0.005745 / 0.01301 / 0.02262 / 0.04521 / 0.07548 |
| shared with S5k | n 94: 0.005745 / 0.01187 / 0.01884 / 0.03044 / 0.07548 | n 108: 0.005745 / 0.01128 / 0.01885 / 0.03481 / 0.07548 |  |
| new | n 50: 0.0224 / 0.0389 / 0.04376 / 0.06088 / 0.07093 | n 56: 0.0224 / 0.0389 / 0.04961 / 0.06111 / 0.07169 |  |
| C U | n 41: 0.006556 / 0.01878 / 0.02187 / 0.05429 / 0.07548 | n 41: 0.006556 / 0.01878 / 0.02187 / 0.05429 / 0.07548 |  |
| C M | n 31: 0.01418 / 0.04367 / 0.04432 / 0.06086 / 0.07093 | n 42: 0.01418 / 0.04371 / 0.04516 / 0.06088 / 0.0711 |  |
| G U | n 38: 0.007298 / 0.01113 / 0.01301 / 0.02036 / 0.0358 | n 38: 0.007298 / 0.01113 / 0.01301 / 0.02036 / 0.0358 |  |
| G M | n 34: 0.005745 / 0.02721 / 0.0389 / 0.06649 / 0.06679 | n 43: 0.005745 / 0.01433 / 0.03876 / 0.05835 / 0.07169 |  |

#### Q2s: activation-energy spread in the cell budget (the S4t book-keeping)

|  | `each` | `life` | S5k run |
| --- | --- | --- | --- |
| conditions with a record | 144 | 164 | 171 |
| tolerating 15 meV | 0 | 0 | 0 |
| tolerated spread, all (meV) | 0.0869 / 0.23 / 0.652 / 1.15 / 2.32 | 0.0869 / 0.225 / 0.652 / 1.15 / 2.32 | 0.0869 / 0.247 / 0.81 / 1.17 / 2.32 |
| tolerated spread, shared (meV) | 0.0869 / 0.211 / 0.404 / 1.01 / 2.32 | 0.0869 / 0.197 / 0.437 / 1.01 / 2.32 |  |
| tolerated spread, new (meV) | 0.374 / 0.652 / 1.12 / 1.19 / 1.88 | 0.374 / 0.652 / 1.14 / 1.6 / 1.88 |  |
| tolerated spread, C U (meV) | 0.159 / 0.51 / 1.01 / 1.98 / 2.32 | 0.159 / 0.51 / 1.01 / 1.98 / 2.32 |  |
| tolerated spread, C M (meV) | 0.367 / 1.15 / 1.16 / 1.6 / 1.88 | 0.367 / 1.15 / 1.19 / 1.6 / 1.88 |  |
| tolerated spread, G U (meV) | 0.115 / 0.182 / 0.215 / 0.34 / 0.6 | 0.115 / 0.182 / 0.215 / 0.34 / 0.6 |  |
| tolerated spread, G M (meV) | 0.0869 / 0.455 / 0.652 / 1.12 / 1.12 | 0.0869 / 0.237 / 0.65 / 0.98 / 1.2 |  |
| smallest span at 15 meV, all (K) | 0.913 / 2.18 / 3.59 / 7.39 / 11 | 0.913 / 2.07 / 3.61 / 7.63 / 11 | 0.913 / 2.04 / 3.51 / 5.9 / 11 |
| smallest span at 15 meV, new (K) | 3.53 / 3.94 / 6.46 / 7.64 / 10.4 | 3.53 / 4.2 / 7.11 / 8.9 / 10.4 |  |
| tolerated spread of M over that of its baseline U, per slot | n 65: 0.264 / 0.727 / 1.13 / 3.72 / 5.65 | n 85: 0.264 / 0.726 / 1.13 / 3.59 / 7.56 |  |

#### Q3s: a common temperature factor of the PCM (pools of the binding pair)

| device option | read law | form | conditions | within at the own pair | not realisable at the own pair | within at every factor of the scenario | of them C / G | new: within at every factor | S5k run: within at every factor |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| projected_coefficient | linear read | `each` | 23 | 18 of 23 | 0 | 8 | 4 of 11 / 4 of 12 | 3 of 6 | 8 of 34 |
| projected_coefficient | linear read | `life` | 31 | 23 of 31 | 0 | 13 | 8 of 15 / 5 of 16 | 8 of 12 | 8 of 34 |
| projected_coefficient | nonlinear read | `each` | 121 | 83 of 121 | 0 | 33 | 24 of 61 / 9 of 60 | 31 of 44 | 10 of 137 |
| projected_coefficient | nonlinear read | `life` | 133 | 91 of 133 | 0 | 38 | 29 of 68 / 9 of 65 | 31 of 44 | 10 of 137 |
| arrhenius_0.2eV | linear read | `each` | 23 | 1 of 23 | 12 | 0 | 0 of 11 / 0 of 12 | 0 of 6 | 0 of 34 |
| arrhenius_0.2eV | linear read | `life` | 31 | 1 of 31 | 12 | 0 | 0 of 15 / 0 of 16 | 0 of 12 | 0 of 34 |
| arrhenius_0.2eV | nonlinear read | `each` | 121 | 9 of 121 | 51 | 0 | 0 of 61 / 0 of 60 | 0 of 44 | 0 of 137 |
| arrhenius_0.2eV | nonlinear read | `life` | 133 | 10 of 133 | 52 | 0 | 0 of 68 / 0 of 65 | 0 of 44 | 0 of 137 |

Tolerated range of the factor (grid 0.5 to 2; min / q1 / median / q3 / max):

|  | `each` | `life` | S5k run |
| --- | --- | --- | --- |
| not within at factor 1 | 0 | 0 | 0 |
| low end | 0.5 / 0.8 / 1 / 1 / 1 | 0.5 / 0.8 / 0.95 / 1 / 1 | 0.5 / 0.9 / 1 / 1 / 1 |
| high end | 1.25 / 1.75 / 2 / 2 / 2 | 1.25 / 1.75 / 2 / 2 / 2 | 1 / 1.75 / 2 / 2 / 2 |
| low end at the end of the grid / high end at the end of the grid | 1 / 103 | 2 / 122 | 2 / 105 |
| dac_remap: low end; high end | n 105: 0.6 / 0.8 / 0.9 / 1 / 1; 1.25 / 2 / 2 / 2 / 2 | n 125: 0.5 / 0.8 / 0.9 / 1 / 1; 1.25 / 2 / 2 / 2 / 2 |  |
| supply: low end; high end | n 39: 0.5 / 1 / 1 / 1 / 1; 1.5 / 1.5 / 1.75 / 1.88 / 2 | n 39: 0.5 / 1 / 1 / 1 / 1; 1.5 / 1.5 / 1.75 / 1.88 / 2 |  |
| new: low end; high end | 0.6 / 0.8 / 0.8 / 0.8 / 1; 1.25 / 1.81 / 2 / 2 / 2 | 0.5 / 0.8 / 0.8 / 0.8 / 1; 1.25 / 1.94 / 2 / 2 / 2 |  |
| temperature difference between replicas and array, projected_coefficient (K) | 0.503 / 1.78 / 2.9 / 4.84 / 7.37 | 0.503 / 1.78 / 2.99 / 5.2 / 7.37 | 0.503 / 1.78 / 2.26 / 4.56 / 7.37 |
| temperature difference between replicas and array, arrhenius_0.2eV (K) | 0.0354 / 0.174 / 0.3 / 0.443 / 1.17 | 0.0354 / 0.174 / 0.301 / 0.433 / 1.16 | 0.0354 / 0.154 / 0.303 / 0.504 / 1.15 |

#### The three conditions of the restatement (over all conditions of the run)

|  | `each` | `life` | S5k run (for reference) |
| --- | --- | --- | --- |
| (i) within at r = 0.0025 and 0.005, centred | 144 and 144 of 144: holds | 164 and 164 of 164: holds | 171 and 171 of 171 |
| (ii) tolerating 15 meV | 0 of 144: holds | 0 of 164: holds | 0 of 171 |
| (iii) within at every factor: Arrhenius 0.2 eV; -0.3 % per K | 0 and 41 of 144: holds | 0 and 51 of 164: holds | 0 and 18 of 171 |
| all three | hold | hold |  |

Labels:

- `S5s|each|Q1k|r=0.0025`: MEET_BUDGET_144/144 (280 updates in the first year for drift alone)
- `S5s|each|Q1k|r=0.005`: MEET_BUDGET_144/144 (140 updates in the first year for drift alone)
- `S5s|each|Q1k|r=0.011`: MEET_BUDGET_128/144 (64 updates in the first year for drift alone)
- `S5s|each|Q1k|r=0.02`: MEET_BUDGET_94/144 (35 updates in the first year for drift alone)
- `S5s|each|Q2k`: S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_0/144
- `S5s|each|Q3k`: PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_8/23 (linear read)
- `S5s|life|Q1k|r=0.0025`: MEET_BUDGET_164/164 (280 updates in the first year for drift alone)
- `S5s|life|Q1k|r=0.005`: MEET_BUDGET_164/164 (140 updates in the first year for drift alone)
- `S5s|life|Q1k|r=0.011`: MEET_BUDGET_142/164 (64 updates in the first year for drift alone)
- `S5s|life|Q1k|r=0.02`: MEET_BUDGET_108/164 (35 updates in the first year for drift alone)
- `S5s|life|Q2k`: S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_0/164
- `S5s|life|Q3k`: PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_13/31 (linear read)

#### The new conditions of the form `each` (50)

| scenario and cell | column | L | binding pair | tolerated r | tolerated spread (meV) | smallest span (K) | factor range | -0.3 % per K: every factor |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C M\|dac_remap\|0.3\|16\|INV_Sn2\|0.84\|1 | e14_nl | 0.3 | sf27_v198>sf85_v198 | 0.07093 | 1.88 | 10.4 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|2\|INV_Sn2\|0.84\|2 | e15\|v1_b+0 | 0.2 | sf27_v198>sf85_v198 | 0.0456 | 1.2 | 6.77 | 0.8 to 1.25 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e14_nl | 0.2 | sf27_v162>sf85_v162 | 0.0489 | 1.3 | 7.3 | 0.8 to 1.75 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e15\|v1_b+0.5 | 0.2 | fs27_v198>fsm40_v198 | 0.04432 | 1.16 | 6.54 | 0.7 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15 | 0.2 | ff27_v162>ffm40_v162 | 0.04376 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04361 | 1.14 | 6.44 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04365 | 1.14 | 6.44 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04355 | 1.14 | 6.43 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04371 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04372 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04369 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04375 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04375 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04374 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15 | 0.3 | ff27_v162>ffm40_v162 | 0.06089 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06078 | 1.6 | 8.9 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06081 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06073 | 1.59 | 8.9 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06085 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06086 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06083 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06088 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06089 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06088 | 1.6 | 8.92 | 0.8 to 2 | yes |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.03876 | 0.65 | 3.58 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.3\|4\|INV_Sn2\|0.84\|1 | e14_nl | 0.3 | ff85_v162>ffm40_v162 | 0.0323 | 0.541 | 4.37 | 1 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e14 | 0.3 | ff85_v162>ffm40_v162 | 0.03087 | 0.517 | 4.32 | 1 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e14_nl | 0.3 | ff85_v162>ffm40_v162 | 0.03058 | 0.512 | 4.32 | 1 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e14 | 0.2 | fs85_v198>fsm40_v198 | 0.02698 | 0.452 | 3.53 | 0.9 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e14_nl | 0.2 | fs85_v198>fsm40_v198 | 0.02604 | 0.436 | 3.53 | 0.9 to 2 | no |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15 | 0.3 | ff85_v198>ffm40_v198 | 0.06679 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06652 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06657 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06641 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06669 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06671 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06666 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06676 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06677 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06676 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|supply\|0.2\|8\|INV_Sx4\|0.84\|2 | e15\|v2_b-0.5 | 0.3 | ff85_v162>ffm40_v162 | 0.0224 | 0.374 | 3.81 | 1 to 1.5 | no |

None of them is within at every Arrhenius factor of its scenario: 0 of 50.

#### The new conditions of the form `life` (56)

| scenario and cell | column | L | binding pair | tolerated r | tolerated spread (meV) | smallest span (K) | factor range | -0.3 % per K: every factor |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C M\|dac_remap\|0.3\|2\|INV_Sn2\|0.84\|2 | e14 | 0.2 | sf27_v198>sf85_v198 | 0.04893 | 1.33 | 7.46 | 0.8 to 1.25 | yes |
| C M\|dac_remap\|0.3\|2\|INV_Sn2\|0.84\|2 | e15 | 0.2 | sf27_v198>sf85_v198 | 0.0456 | 1.2 | 6.77 | 0.8 to 1.25 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e14 | 0.3 | sf27_v198>sf85_v198 | 0.0711 | 1.88 | 10.4 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e15 | 0.3 | ff27_v162>ffm40_v162 | 0.06111 | 1.6 | 8.95 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e15\|v1_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06108 | 1.6 | 8.95 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e15\|v2_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06111 | 1.6 | 8.95 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e15\|v2_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06111 | 1.6 | 8.95 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e15\|v2_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.0611 | 1.6 | 8.95 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15 | 0.2 | ff27_v162>ffm40_v162 | 0.04376 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04361 | 1.14 | 6.44 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04365 | 1.14 | 6.44 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04355 | 1.14 | 6.43 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04371 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04372 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04369 | 1.15 | 6.45 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0 | 0.2 | ff27_v162>ffm40_v162 | 0.04375 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04375 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b-0.5 | 0.2 | ff27_v162>ffm40_v162 | 0.04374 | 1.15 | 6.46 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15 | 0.3 | ff27_v162>ffm40_v162 | 0.06089 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06078 | 1.6 | 8.9 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06081 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v0.6_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06073 | 1.59 | 8.9 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06085 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06086 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v1_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06083 | 1.6 | 8.91 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b+0 | 0.3 | ff27_v162>ffm40_v162 | 0.06088 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b+0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06089 | 1.6 | 8.92 | 0.8 to 2 | yes |
| C M\|dac_remap\|0.3\|8\|INV_Sx2\|0.84\|1 | e15\|v2_b-0.5 | 0.3 | ff27_v162>ffm40_v162 | 0.06088 | 1.6 | 8.92 | 0.8 to 2 | yes |
| G M\|dac_remap\|0.2\|2\|INV_Sn2\|0.42\|2 | e14_nl | 0.3 | sfm40_v162>sf85_v162 | 0.05029 | 0.844 | 4.67 | 0.9 to 1.5 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v0.6_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.03876 | 0.65 | 3.58 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v1_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b+0 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b+0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.2\|8\|INV_Sx2\|1.68\|4 | e15\|v2_b-0.5 | 0.2 | sfm40_v162>sf85_v162 | 0.0389 | 0.652 | 3.59 | 0.8 to 1.75 | no |
| G M\|dac_remap\|0.3\|2\|INV_Sn2\|0.84\|2 | e14 | 0.2 | sf85_v198>sfm40_v198 | 0.02294 | 0.383 | 3.62 | 0.9 to 2 | no |
| G M\|dac_remap\|0.3\|2\|INV_Sn2\|0.84\|2 | e15 | 0.3 | sf85_v198>sfm40_v198 | 0.07169 | 1.2 | 7.68 | 0.5 to 2 | yes |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e14 | 0.3 | ff85_v162>ffm40_v162 | 0.03087 | 0.517 | 4.32 | 1 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|1 | e14_nl | 0.3 | ff85_v162>ffm40_v162 | 0.03058 | 0.512 | 4.32 | 1 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e14 | 0.2 | fs85_v198>fsm40_v198 | 0.02698 | 0.452 | 3.53 | 0.9 to 2 | no |
| G M\|dac_remap\|0.3\|4\|INV_S\|0.84\|2 | e14_nl | 0.2 | fs85_v198>fsm40_v198 | 0.02604 | 0.436 | 3.53 | 0.9 to 2 | no |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15 | 0.3 | ff85_v198>ffm40_v198 | 0.06679 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06652 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06657 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v0.6_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06641 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06669 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06671 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v1_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06666 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0 | 0.3 | ff85_v198>ffm40_v198 | 0.06676 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b+0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06677 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|dac_remap\|0.3\|8\|INV_Sn2\|0.84\|2 | e15\|v2_b-0.5 | 0.3 | ff85_v198>ffm40_v198 | 0.06676 | 1.12 | 7.64 | 0.6 to 2 | yes |
| G M\|supply\|0.2\|8\|INV_Sx4\|0.84\|2 | e15\|v2_b-0.5 | 0.3 | ff85_v162>ffm40_v162 | 0.0224 | 0.374 | 3.81 | 1 to 1.5 | no |

None of them is within at every Arrhenius factor of its scenario: 0 of 56.

### Reading
- **The restatement.** The three conditions hold for both forms. The statements that rest on S5k therefore carry over to the final cells of S5p:
  - Every final condition stays within its limit when the compensation is updated at r = 0.005 or tighter with centred staleness, that is with about 140 updates or more in the first year for drift alone (`each` 144 of 144, `life` 164 of 164). At r = 0.011 (64 updates) 128 of 144 and 142 of 164 do, at r = 0.02 (35 updates) 94 of 144 and 108 of 164.
  - No final cell holds a spread of 15 meV of the activation energy inside its cell budget (the S4t book-keeping); the largest tolerated spread is 2.32 meV. The spread stays at system level, as in S5j.
  - The sign-off assumes a PCM without a common temperature factor between programming and read. No condition is within at every Arrhenius factor (0.2 eV) of its scenario; for a projected-device coefficient of -0.3 % per K, 41 of 144 (`each`) and 51 of 164 (`life`) are.
- **Numbers of the form `each`.** Tolerated r at least 0.0057, median 0.0286. One-sided staleness at r = 0.005: 133 of 144 within. Tolerated spread 0.087 to 2.32 meV, median 0.65 meV. Tolerated factor: lower end 0.5 to 1 (median 1), upper end 1.25 to 2 (median 2; 103 of 144 at the end of the grid).
- **Against S5k.** The conditions that the S5k run also holds are unchanged to the last digit (R5s). The new conditions are all co-design cells that S5p brought in with the leakage condition. At the update threshold of the run they use a median of 0.79 (`each`) and 0.78 (`life`) of their limit (largest 0.974); the shared conditions use 0.96 to 0.98 in the median (largest 0.997). They are within at all four update thresholds with centred staleness, tolerate r of 0.022 and more, and most of them are within at every factor for -0.3 % per K (34 of 50, 39 of 56). This moves the share for -0.3 % per K from 18 of 171 (S5k) to 41 of 144 and 51 of 164, and the median tolerated r from 0.023 to 0.029 and 0.031. The minima do not move: the smallest tolerated r (0.0057) and the smallest tolerated spread (0.087 meV) belong to conditions that the S5k run already held.
- **What this step does not say.** The room of the new cells is what the leakage condition of S5p left over; its area cost is in the S5p Record. Nothing is selected here, and a design made for a larger update threshold or for a PCM with a temperature factor would choose other cells.
