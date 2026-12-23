# S5w protocol: the chosen co-design cells of S5p under tighter leakage limits, read from the stored records

Plan: `experiments/S5w_config.json`; code: `experiments/S5w_limit_reading.py`. No selection, no simulation and no forest is run in this step.

Inputs, read only:
- the confirmed S5p main runs of both forms of the leakage condition, `results/S5p_each_20261216_1142` (form `each`) and `results/S5p_life_20261216_1441` (form `life`): `decision_s5p.json` (the slot rows with status, cells, nodes, footprint ratio `r_slot`, the flag `smallest_U` and the leakage ratio in both forms; `slot_summary`; the gate);
- the stored post-layout records behind those ratios: the S5a metric records (`results/S5a_20261209_0021`, read with `s5a_metrics` of `S5e_reselect.py`, unchanged) and the delay records named in the plan under `record_files`;
- the confirmed S5r main run `results/S5r_20261217_0952`: `decision.json` (per source and pair: cells, nodes, the `each` ratio of the records, `fails_by_leakage`, Q1r, Q2r, the largest cost difference, the failing points; the gate);
- `experiments/S5l_config.json` (`r_max` 0.80).

## Why
- S5p accepts a co-design cell whose post-layout leakage weight is at most 1.05 times that of the baseline it replaces, and whose footprint is smaller. S5r then put the match-line leakage into the sensing: of the 52 pairs of form `each` it evaluated, 18 pay over 0.25 pp more for the leakage than their baseline at some point (all 18 at ff 85 °C, t0, one of them also at tt 27 °C, t0; none at one year).
- A reader will ask whether the limit 1.05 is the reason, that is, whether a tighter limit would have removed these pairs, and what would be left of the area result at a tighter limit.
- The stored records answer the first question exactly for the cells S5p chose and bound the second from below, without a new search.
- The search itself was probed in development at the limit 1.00 (see Known): two groups took about nine hours on this machine. The full selection at a tighter limit is not part of this step.

## Definitions
- **Slot row**: a row of `slots.rows` in `decision_s5p.json` (scenario, group = encoding|read|target, U node, M node). A **chosen slot** has the status `chosen`; it names the baseline cell U and the co-design cell M.
- **Ratio** of a chosen slot: the entry `leak` of its row in the form of its run. Form `each`: the largest M/U of the leak weights over the three conditions of the leakage condition (tt 27 °C; ss 27 > -40 °C 1.62 V; ff 27 > 85 °C 1.98 V) and the two drift ends (t0, one year). Form `life`: the largest over the conditions of (the larger of the two leak weights of M at that condition, t0 or one year) / (the larger of the two of U).
- **Kept at L**: ratio <= L. **Removed at L**: ratio > L.
- **Scenario and target**: the scenario and the third field of the group (C or G; 0.2 or 0.3 LSB). A **group** is a distinct (scenario, group) among all slot rows of the run, also those without a chosen slot: 48 per run, 12 per scenario and target.
- **The two counts of Q2p at L**, per scenario and target: the groups that have a kept chosen slot with `smallest_U` whose smallest `r_slot` is at most `r_max`; and the groups that have a kept chosen slot with U node = M node whose smallest `r_slot` is at most `r_max`. At L = 1.05 these are the counts `le_r_max` that S5p stored (`against_smallest_baseline` and `same_node` of `slot_summary`; both store the same number of groups, which is given once here).
- **S5r pair of a slot**: the pair of the S5r source of the same form with the same scenario, group, U node and M node. S5r evaluated the pairs that are array choices, so not every chosen slot has one. **Failing by the leakage**: `fails_by_leakage` of that pair (Q2r `above`: the co-design cell pays over 0.25 pp more than its baseline for the leakage in the sensing at one point at least).
- **Bias difference**: D of M minus D of U (third field of the cell key), in V, written with sign and two decimals (`+0.00`).
- **Distinct co-design cells** among kept slots: the distinct M cell keys. **Cell pairs** among kept S5r pairs: the distinct (U, M).

## What is done
- **Limits** L = 1.00, 1.01, 1.02, 1.03, 1.04, 1.05, for both forms.
- Per form and L: the kept chosen slots (in all, per scenario and target, per slot type, written `U node>M node`, and the distinct co-design cells among them); the two counts of Q2p; of the S5r pairs the kept and the removed, the cell pairs among the kept, the pairs failing by the leakage among the kept and among the removed (the kept ones also per scenario and target), the Q1r and Q2r readings of the kept, and the largest cost difference among the kept.
- Per form, with the ratio in the form of the run (for `life` the `life` ratio of the slot, not the `each` ratio S5r stores): the ratio range of the pairs failing by the leakage and of the other evaluated pairs, the smallest ratio of a failing pair, and the other evaluated pairs with a ratio at or above it and below it (both 0 if no pair fails); per bias difference the slots, their ratio range, the S5r pairs and the failing ones with their ratio range.
- Per form the table of the chosen slots (cells, nodes, `r_slot`, `smallest_U`, the ratio in the form of the run and both ratios, bias difference, and the S5r entries `fails_by_leakage`, Q1r, Q2r, largest cost difference and failing points, or none where S5r has no pair).
- **Result file** `decision_s5w.json`: the keys of the limits are written with two decimals; a tally leaves out the classes with a count of zero; a range or a largest value over an empty set is null.
- **No new selection.** A slot above L counts as having no co-design cell. A selection at limit L could choose another cell for it, so every kept count and every count of Q2p below 1.05 is a lower bound of what such a selection would give. The counts of failing pairs removed or kept are exact statements about the cells S5p chose.
- **No labels.** This step was defined after S5r was read, and its numbers follow from frozen records (Known). It reports counts and ranges. It changes no label of S5p, S5r or S5u.
- One run (`run`). No smoke run: the step has one path and takes seconds; the runs before the freeze (Known) are full runs.

## Checks
- **R0w.** The S5p runs are the confirmed runs of their form (form entry, gate pass, status `confirmed`); the S5r run passed its gate; the S5a run of the plan is the one `S5e_reselect.py` reads; chosen slots, S5r pairs and groups per form are those of the plan (65, 52, 48 and 85, 70, 48).
- **R1w.** (a) At L = 1.05 the two counts of this step equal the stored `slot_summary` of each run, per scenario and target, with the number of groups. (b) Every chosen slot is within 1.05 in the form of its run. (c) For every chosen slot (65 and 85) both ratios, recomputed in this step's own lines from the leak weights of the stored post-layout records (the S5a metrics through `s5a_metrics`, and the delay records of `record_files`), equal those of the slot row (relative 1e-12). (d) A cell with usable records in more than one record source has the same leak weights in all of them (relative 1e-12).
- **R2w.** Every pair of S5r, per form, is exactly one chosen slot of the run of that form, with the same U and M, and the `each` ratio of that slot equals the record ratio S5r stored (relative 1e-12); no slot has two pairs.
- **R3w.** Independent check (`experiments/S5w_independent/s5w_limit_check.py`), written without reading `S5w_limit_reading.py`, `S5p_leakage.py`, `S5p_leak_model.py` or `S5r_row_leakage.py`: from the same input files and this protocol it rebuilds the chosen slots, the ratios, the kept sets, both counts, the S5r cross-tabulation, the separation, the bias classes and every row of the slot tables, and compares every value under `forms` of `decision_s5w.json` with them, as well as the experiment name, `r_max`, the limits, the stored input hashes against the files, and the entries of R0w (but the S5a run), R1w (a) and (b) and R2w. On its own side it repeats R1w (c) from the delay records of `record_files` alone, for the slots whose two cells both have a record there (it does not read the S5a metrics, which need repository code), and R1w (d) over those files. R3w passes if no value differs, no key under `forms` is left without a rebuilt value, every input file is found with its stored hash, and each of its own checks holds.
- **R4w.** The hashes of the input files (13) are the same at the end of the run as at the start.
- **Planted faults** before the freeze (Known): changed ratios, a swapped cell, a changed status, changed stored counts, a failed gate, a wrong form, a moved footprint ratio, a dropped, changed or doubled S5r pair, a changed record weight, a changed `r_max`, a changed plan and an input that changes during the run.

## Known before the freeze
- **The numbers of this step are known before the freeze.** Every input is a frozen record of a confirmed run, so the development runs of the final code (2026-12-19 08:51 and, with the final file names, 12:26 JST) already give the result; the run after the freeze must reproduce it in every value under `forms`. The freeze fixes the definitions and the checks, not an unknown outcome.

Form `each` (results/S5p_each_20261216_1142): 65 chosen slots, ratio 1.011-1.049; 52 pairs evaluated by S5r, 18 of them failing by the leakage.

| L | slots kept | per scenario and target (C 0.2, C 0.3, G 0.2, G 0.3) | cells | groups of 12 with r <= 0.80: smallest baseline | same node | S5r pairs kept | of them failing | failing pairs removed | largest cost difference kept (pp) |
|---|---|---|---|---|---|---|---|---|---|
| 1.00 | 0 | 0, 0, 0, 0 | 0 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0 | 18 | - |
| 1.01 | 0 | 0, 0, 0, 0 | 0 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0 | 18 | - |
| 1.02 | 16 | 2, 12, 0, 2 | 5 | 1, 10, 0, 1 | 2, 11, 0, 2 | 10 | 0 | 18 | +0.29 |
| 1.03 | 35 | 2, 14, 10, 9 | 12 | 1, 10, 9, 1 | 2, 11, 10, 5 | 25 | 11 | 7 | +0.51 |
| 1.04 | 60 | 14, 14, 11, 21 | 16 | 10, 10, 9, 10 | 12, 11, 10, 12 | 48 | 17 | 1 | +0.51 |
| 1.05 | 65 | 16, 15, 13, 21 | 18 | 10, 10, 10, 10 | 12, 11, 12, 12 | 52 | 18 | 0 | +0.60 |

Ratio of the failing pairs 1.0213-1.0413, of the other pairs 1.0109-1.0492; 24 of the other pairs lie at or above the smallest failing ratio, 10 below it.

| D(M) - D(U) (V) | slots | ratio | S5r pairs | failing by the leakage | ratio of the failing |
|---|---|---|---|---|---|
| +0.00 | 54 | 1.011-1.047 | 45 | 18 | 1.021-1.041 |
| +0.15 | 11 | 1.014-1.049 | 7 | 0 | - |

At L = 1.02: kept by slot type dac_remap>dac_remap 14, supply>dac_remap 1, supply>supply 1; the 10 kept pairs read Q1r equal 10 and Q2r open 10; none fails.

At L = 1.03: kept by slot type dac_remap>dac_remap 24, supply>dac_remap 6, supply>supply 5; the 25 kept pairs read Q1r different 2, equal 13, open 10 and Q2r above 11, at most 2, open 12; the 11 failing ones are in G 0.2 (9) and G 0.3 (2).

Form `life` (results/S5p_life_20261216_1441): 85 chosen slots, ratio 0.838-1.050; 70 pairs evaluated by S5r, 36 of them failing by the leakage.

| L | slots kept | per scenario and target (C 0.2, C 0.3, G 0.2, G 0.3) | cells | groups of 12 with r <= 0.80: smallest baseline | same node | S5r pairs kept | of them failing | failing pairs removed | largest cost difference kept (pp) |
|---|---|---|---|---|---|---|---|---|---|
| 1.00 | 18 | 5, 3, 3, 7 | 6 | 0, 0, 0, 0 | 0, 0, 0, 0 | 13 | 6 | 30 | +0.47 |
| 1.01 | 21 | 5, 4, 3, 9 | 9 | 0, 0, 0, 0 | 0, 1, 0, 2 | 16 | 8 | 28 | +0.47 |
| 1.02 | 40 | 8, 15, 3, 14 | 15 | 1, 10, 0, 1 | 3, 11, 0, 6 | 30 | 9 | 27 | +0.60 |
| 1.03 | 55 | 10, 17, 13, 15 | 18 | 3, 10, 9, 2 | 3, 11, 10, 6 | 43 | 22 | 14 | +0.78 |
| 1.04 | 81 | 21, 20, 15, 25 | 20 | 12, 10, 11, 11 | 12, 11, 10, 12 | 67 | 34 | 2 | +1.25 |
| 1.05 | 85 | 21, 21, 17, 26 | 22 | 12, 10, 12, 12 | 12, 11, 12, 12 | 70 | 36 | 0 | +1.25 |

Ratio of the failing pairs 0.8913-1.0495, of the other pairs 0.8379-1.0452; 28 of the other pairs lie at or above the smallest failing ratio, 6 below it.

| D(M) - D(U) (V) | slots | ratio | S5r pairs | failing by the leakage | ratio of the failing |
|---|---|---|---|---|---|
| +0.00 | 65 | 1.006-1.050 | 56 | 29 | 1.009-1.050 |
| +0.05 | 3 | 0.969-1.034 | 1 | 1 | 1.034-1.034 |
| +0.10 | 9 | 0.891-0.943 | 7 | 6 | 0.891-0.943 |
| +0.15 | 8 | 0.838-0.886 | 6 | 0 | - |

At L = 1.02: kept by slot type dac_remap>dac_remap 14, supply>dac_remap 18, supply>supply 8; the 30 kept pairs read Q1r different 14, equal 15, open 1 and Q2r above 9, at most 5, open 16; the 9 failing ones are in C 0.2 (2), C 0.3 (1), G 0.2 (2) and G 0.3 (4).

At L = 1.03: kept by slot type dac_remap>dac_remap 24, supply>dac_remap 23, supply>supply 8; the 43 kept pairs read Q1r different 14, equal 15, open 14 and Q2r above 22, at most 5, open 16; the 22 failing ones are in C 0.2 (4), C 0.3 (2), G 0.2 (11) and G 0.3 (5).

- Read from these tables (form `each`): no chosen slot has a ratio of 1.01 or less. The 18 pairs failing by the leakage have ratios of 1.021 to 1.041, so a limit of 1.02 removes all of them and keeps 16 of the 65 slots (10 of the 52 evaluated pairs, none of them failing, all with Q2r open, largest cost difference +0.29 pp); the count of Q2p against the smallest baseline falls from 10, 10, 10, 10 to 1, 10, 0, 1 of 12 groups (same node: from 12, 11, 12, 12 to 2, 11, 0, 2). A limit of 1.03 keeps 11 of the 18 failing pairs. A limit that removes every failing pair also removes 24 of the 34 other evaluated pairs, whose ratios lie at or above the smallest failing ratio.
- Form `life`: 6 of the 13 evaluated pairs with a `life` ratio of 1.00 or less fail by the leakage (the `each` ratios of these 6 are 1.198 to 1.219).
- **Development runs** of the step: four (08:48, 08:49, 08:51 and 12:26 JST), the last two with the final code, the last one with the final file names (the plan was called `S5w_limit_config.json` before); the section `forms` of the result is the same in all four; gate pass. In the last one R1w (c) covers 65 and 85 slots with a largest relative deviation of 0, R1w (d) 210 cells of which 38 are in more than one source, R2w 52 and 70 pairs.
- **Planted faults** on the step, each in a copy of the input files (24 faults and one control; run again with the final file names at 12:27 JST): in the first round a changed leak weight in one record file was not caught, because the record of the same cell in a later file replaced it; R1w (d) was added for that. With it every fault fails the checks expected (R0w, R1w, R2w or R4w) and the control passes.
- **Independent check** (written from this protocol and the input files; its writer did not read the files named under R3w) on the last development run (and on the one of 08:51): 2969 values compared, none differs, no key under `forms` without a rebuilt value, 13 input hashes equal; its own R1w (c) covers 28 of 65 and 29 of 85 slots from the delay records alone (the other slots need the S5a metrics), R1w (d) 178 cells of which 38 in more than one file. Planted faults on the check: by its writer 29 on the run of 08:51 (25 in copies of the result file, 3 in copies of the inputs, one missing input), by me 15 in copies of the result file of the last run: all found, controls pass. Behind my 24 input faults the check fails in 22; the two it cannot see are a changed `life` ratio of a slot whose records are S5a metrics, and a plan that names another S5a run: both are caught by the step itself (R1w (c), R0w).
- After the first version of the check its writer reported places where this protocol did not fix a value (which groups are counted, the cell counts, the ratio used in the separation, conventions of the result file); the wording above was completed, the numbers did not change. Three changes to the check after my review, none in its comparisons: no absolute path in its output, a missing input file fails it, and the two separation counts are 0 when no pair fails.
- **Probe of a selection at the limit 1.00** (development, not frozen, not part of the repository): the rule of S5p with `leak.limit` 1.00 on the two groups of the S5p smoke run (W15|linear|0.2 in C and in G), records from the S5p smoke run. Selection time about 9.2 h on two cores (2026-12-18 21:36 to 2026-12-19 08:42 JST, with a pause from 22:44 to 00:24 and one restart of the machine by the platform at 08:38, after which the run resumed from its records); 49 new layouts with delay records and 528 new Monte Carlo rows; one candidate alone took the Monte Carlo sign-off at all 45 PVT points (432 rows, 11.7 CPU hours). Outcome: no co-design cell in either group. C: the search ended at the rejection limit of 8 cells (4 failing the leakage condition alone, 4 the leakage and the delay), with 62 rows behind inside the screen, 36 of them with a model ratio of at most 1.0052. G: 5 cells rejected (2 leakage alone, 3 leakage and delay), search exhausted. Every rejected cell fails the leakage condition. At the limit 1.05 the same two groups hold a chosen cell each (S5p main run: ratios 1.037 and 1.023, `r_slot` 0.672 and 0.778). The probe is two groups of 48 and is reported here only as the reason why the selection is not repeated.

## Not done
- A selection at a tighter limit (the rule of S5p run again). Development probe only (Known).
- The accuracy steps (S5q, S5r) for cells such a selection would choose.
- The relaxed targets (0.4 and 0.6 LSB, S5u): S5r was not repeated there, so there is nothing to cross-tabulate.

## Record (after the freeze)

### Run
- Frozen at commit 3082aa9 (2026-12-19 12:28 JST), pushed before the run.
- Run `results/S5w_20261219_1229` (12:29:40 JST, about a second). Gate pass.
- The run reproduces the development run of 12:26 in every value under `forms`, in the gate and in the 13 input hashes.

### Checks
- **R0w**: both S5p runs are the confirmed runs of their form (form entry, gate pass, status `confirmed`); the S5r run passed its gate; the S5a run of the plan is the one `S5e_reselect.py` reads; 65 chosen slots, 52 S5r pairs and 48 groups (`each`), 85, 70 and 48 (`life`).
- **R1w**: (a) the two counts at 1.05 equal the stored ones in the four cells of scenario and target of both runs; (b) every chosen slot is within 1.05 in the form of its run (largest ratios 1.0492 and 1.0495); (c) 65 and 85 slots, both ratios from the stored records, largest relative deviation 0; (d) 210 cells with usable records, 38 of them in more than one source, none with different leak weights.
- **R2w**: 52 and 70 pairs, each exactly one chosen slot with the same cells; largest relative deviation of the `each` ratio 0.
- **R4w**: 13 input files, none changed during the run.
- **R3w** (`independent_check.json`): 2969 values compared, none differs; no key under `forms` without a rebuilt value; the 13 input files found with their stored hashes; its own checks hold (R0w and R1w (a), (b) for both forms; R1w (c) on the 28 of 65 and 29 of 85 slots whose two cells have delay records in `record_files`; R1w (d) on 178 cells, 38 in more than one file; R2w for both forms).

### Result
The tables under Known are the result, reproduced value for value. In words, where "failing by the leakage" is the reading of S5r (leakage in the sensing; the co-design cell pays over 0.25 pp more than its baseline at one point at least) and every ratio is named with its form:

Form `each` (the form of the condition the results use):
1. No chosen co-design cell has an `each` ratio of 1.01 or less. At L = 1.00 and 1.01 no slot is kept, so the lower bound of both counts is 0 of 48 groups.
2. The 18 pairs failing by the leakage have `each` ratios of 1.021 to 1.041. L = 1.02 is the largest limit of the grid that removes all of them. It keeps 16 of the 65 slots (5 of the 18 co-design cells) and 10 of the 52 evaluated pairs (none failing; all with Q1r equal and Q2r open, largest cost difference +0.29 pp). The count against the smallest baseline is then at least 1, 10, 0, 1 of 12 groups (C 0.2, C 0.3, G 0.2, G 0.3), against 10, 10, 10, 10 at 1.05; at the same node at least 2, 11, 0, 2 against 12, 11, 12, 12.
3. L = 1.03 keeps 11 of the 18 failing pairs and L = 1.04 keeps 17. Tightening the limit within 1.03 to 1.05 removes few of them.
4. The `each` ratio does not separate the failing pairs from the others: 24 of the 34 other evaluated pairs have a ratio at or above the smallest failing one, up to 1.049.
5. All 18 failing pairs have the co-design cell at the bias of its baseline (45 evaluated pairs of that class, slot ratios 1.011 to 1.047). None of the 7 evaluated pairs with the co-design cell 0.15 V above its baseline fails (11 slots of that class, ratios 1.014 to 1.049).

Form `life`:
6. A `life` ratio of 1.00 or less does not exclude a failing pair: 6 of the 13 evaluated pairs kept at L = 1.00 fail by the leakage (their `each` ratios are 1.198 to 1.219). At 1.05, 36 of the 70 evaluated pairs fail, as S5r reports.

### What this step does not show
- Every kept count below 1.05 is a lower bound: no selection was run. The probe at 1.00 (Known) found no co-design cell in the two groups it covered; in one of them the search stopped at its rejection limit with candidates left.
- "Failing by the leakage" is known only for the pairs S5r evaluated (the array choices: 52 of 65 and 70 of 85 chosen slots).
- The targets are 0.2 and 0.3 LSB. S5r was not repeated at 0.4 and 0.6 LSB.

### Use
- The condition of S5p (limit 1.05, form `each`) stays the condition of record, and S5r stays the statement of what it leaves: 18 of 52 pairs above 0.25 pp at ff 85 °C, t0, none at one year.
- This step adds the price of removing those pairs by the limit alone: among the cells S5p chose, a limit of 1.02 leaves the area reading against the smallest baseline in at least 12 of 48 groups, against 40 of 48 at 1.05, and it also removes 24 of the 34 evaluated pairs that do not fail.
- No label of S5p, S5r or S5u changes.
