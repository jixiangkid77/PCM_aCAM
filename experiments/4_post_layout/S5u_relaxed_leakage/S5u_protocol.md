# S5u protocol: the relaxed-target selections with the leakage condition (0.4 and 0.6 LSB; the rule of S5p on the records of S5n)

Frozen before the smoke run. Plan: `experiments/S5u_config.json` and, unchanged, the plans of S5p, S5n, S5i and S5f; code: `experiments/S5u_relaxed_leakage.py`, which runs `experiments/S5p_leakage.py` unchanged at the targets of S5n and from the records of the final S5n run.

Inputs, read only:
- the final S5n run `results/S5n_20261213_1926`: its records (copied into the run folder, as S5p copies those of S5i), its exclusion list, its selections and its decision;
- everything the S5p code reads besides (the S4q run with the S5m spaces, the stored delay records for R2p, the pools of S5i and S5n);
- the pools of the two S5p runs, `results/S5p_each_20261216_1142` and `results/S5p_life_20261216_1441`, as further pool sources.

## Why
- S5n ran the final rule of S5i at 0.4 and 0.6 LSB and read HOLDS for the area advantage in all four scenario-target cells (advantage groups 11, 12, 10 and 11 of 12). S5o checked the accuracy of its cells under ideal sensing: C at 0.4 and 0.6 LSB and G at 0.4 LSB pass, G at 0.6 LSB fails.
- S5p then gave the co-design searches two more conditions, the leakage weight within 5 % of the baseline and a footprint below the baseline's, at 0.2 and 0.3 LSB. Its cells are the final cells. The relaxed-target results of S5n are those of the rule without the two conditions; they are not results of the final rule.
- The forecast made before S5p from stored records and the nominal model (scratch, optimistic) gave, for the form `each` against the smallest baseline of a group: C 0.4 LSB 10 of 12 groups, C 0.6 LSB 10, G 0.4 LSB 6, G 0.6 LSB 10. The same forecast gave 10 of 12 in each of the four cells of 0.2 and 0.3 LSB, which is what S5p found (Q2p). The advantage at 0.4 LSB in G may therefore be much smaller than S5n reads. A forecast is not a sign-off; this step runs the rule.

## What is done
- **The rule of S5p at 0.4 and 0.6 LSB.** Everything as in the S5p protocol (its sections "What is done" and "The leakage weight, exactly"): the final rule of S5i with the leakage condition at 1.05 on the post-layout records, the footprint condition, the nominal screen at 1.09, the pool sign-off with follow-up rounds. The S5p code and its plan are unchanged. Three things differ, all set by `S5u_relaxed_leakage.py`:
  - the targets are those of S5n, 0.4 and 0.6 LSB;
  - the run starts from copies of the records of the final S5n run and from its exclusion list (6 conditions), as S5p starts from the final S5i run;
  - every comparison that S5p makes with the final S5i run is made with the final S5n run. In the S5p-format output (`decision_s5p.json`, `r1i.json`, `independent_check_r8p.json`) the entries named after S5i, R1n or S5p therefore refer to the final S5n run and to this step.
- **Form.** Only the main form `each` (the leakage condition at every condition and drift end). The form `life` is not run at the relaxed targets.
- **Pools.** The pools of S5i and S5n (as in S5p) and those of the two S5p runs are read; a pool is a property of a cell and a point, not of a target.
- **Caps.** As in S5p, on the totals of the records in the run folder (plan, `budgets`); a cap that is reached ends the selection undecided and the gate fails. The run folder holds the plan of this step in `s5u.json` and the plan that the selection code works with, caps and targets included, in `s5f_config_used.json`.
- **Reading against S5n** (`decision_s5u.json`): the labels under the names of this step; per scenario and target the class, the advantage groups, the number of distinct pairs and the median r_cell of S5n and of this run; the final conditions of this run that are not final conditions of S5n (these need an accuracy check, the next step).
- **Segments.** `advance --budget-min 50`, repeated until the status is `confirmed`. The evaluation of all conditions of a round does not look at the budget (48 min for the 222 conditions of S5n); 50 min leave room for it inside a two-hour job.
- **Smoke.** The smoke of S5p with the group W15|linear|0.4 (both scenarios): 100-instance pools, one forced exceedance and one follow-up round. The labels are not read on a smoke.

## Checks
| | Check | |
|---|---|---|
| R1u | With both conditions off, the copied records give the final S5n selections at 0.4 and 0.6 LSB without new work: one dry pass of the selection with the 6 exclusions of S5n requests no work, decides every group, gives the stored selections and leaves the counters of the records unchanged (the dry round of S5n and S5p, here against the final S5n run; record `r1n.json`) | stops the run |
| R2u | R2p of S5p: the nominal model against the post-layout records, s <= 1.0381. (a) Before the rounds, on the stored records of S5a, S5e, S5f, S5i and S5n. (b) At decide, with the records made in this run | (a) stops the run; (b) gate |
| R3u, R4u | R2i and R3i of S5i on this run | gate |
| R5u | R1f to R5f of S5f on the records of this run; selection decided | gate |
| R6u | In the place of R6p: the pair statistic of this process on the final S5n records gives what the S5n decision stored (`decision_s5n.json`, part B of S5n: per scenario, per scenario and target, per group, and the pairs), every count and string equal and every number within 1e-12 relative | gate |
| R7u | The independent check of S5p on this run (`experiments/S5p_independent/s5p_independent_check.py`, unchanged; it takes the targets from the selections of the run): every chosen co-design cell meets the two conditions on the stored records, and every row ahead of a choice fails for a proved reason | stand |
| R8u | The S5i independent check on this run, read with the starting exclusions (`experiments/S5u_independent/s5u_pool_check.py`: the reading of S5p, with the starting run taken from the plan of this step) | stand |
| R9u | R9p: every baseline selection equals that of the final S5n run, unless a condition that exceeded in the pools of this run excluded that cell | gate |
| R10u | R10p: the screen check of S5p (`screen-check`; 6 cells, 2 in a smoke) | stand |
| R11u | R11p: the S5a independent check on a chosen pair whose co-design cell was evaluated in this run | stand |
| R12u | Independent check of what this step adds (`experiments/S5u_independent/s5u_independent_check.py`, written without reading `S5u_relaxed_leakage.py`, `S5p_leakage.py` or `S5n_relaxed.py`): the source of the copied records; the selections and the counters of the dry round against the final S5n run; the starting exclusions; R6u and R9u from the stored files; the labels and the reading against S5n in `decision_s5u.json`; the final conditions and which of them are new | stand |

The labels are written only if R1u to R6u and R9u pass, every group is decided and the rounds end with no exceeding record. They stand only if R7u, R8u, R10u, R11u and R12u pass. If R2u (b) or R10u fails, the procedure of S5p applies (the screen limit is raised and the run repeated from its records, as an amendment).

## Criteria
Fixed before the run. Per scenario and target.
- **Q1u.** Q1p of S5p, which is the class of S5n's Q1n on the chosen pairs of the array choices: k = the groups in which every array case has a co-design cell and every chosen pair has r_cell <= 0.80. HOLDS: k >= 9 of 12 and both medians (pairs, distinct cell pairs) <= 0.80; LOST: no chosen pair or both medians >= 1.00; REDUCED otherwise. The label carries k, the undetermined groups, the array cases with a co-design cell, the pairs and the medians.
- **Q2u.** Q2p: the groups with a chosen co-design cell at A(M)/A(U) <= 0.80 against the baseline with the smallest layout area of the group, and against a baseline at the same node.
- **Reported:** everything S5p reports (slots, rejected cells by what they failed, what removed the cell that the reference run chose, pair changes against the reference run, pool clipping); the reading against S5n; the new final conditions.

What the outcomes mean (fixed here; the forecast under Why was known):
- Where Q1u reads HOLDS, the statement of S5n for that scenario and target (an area advantage against the cheapest baseline of the array cases) is also a statement of the final rule, with the numbers of this step.
- Where Q1u reads REDUCED or LOST, the co-design is not smaller at equal leakage against the cheapest baseline there. The statement of S5n is then replaced by the label of this step; what remains is the advantage against a baseline at the same node (Q2u).
- At 0.6 LSB in G the cells of S5n failed the accuracy check of S5o. Whatever Q1u reads there, 0.6 LSB in G is not a usable design point; the label is reported for completeness.
- The labels of this step say nothing about accuracy. A final condition of this run that S5n did not hold has not been through S5o; the accuracy of these conditions under ideal sensing is the next step, with the method of S5q and the criteria of S5o. The row-level reading with the leakage in the sensing (S5r) is not repeated at the relaxed targets: what the leakage condition does and does not guarantee was measured at 0.2 and 0.3 LSB.

## Known before the freeze
- S5n (Record): Q1n HOLDS in all four cells: C 0.4 LSB 11 of 12 groups, median r_cell 0.798 (distinct cell pairs 0.704); C 0.6 LSB 12, 0.705; G 0.4 LSB 10 (1 undetermined), 0.672; G 0.6 LSB 11, 0.643. 221 final conditions, 6 exclusions.
- S5o (Record): C 0.4, C 0.6 and G 0.4 LSB pass, G 0.6 LSB fails.
- S5p (Record), form `each`: Q1p REDUCED in C at 0.2 and 0.3 LSB and in G at 0.2 LSB, HOLDS in G at 0.3 LSB; Q2p against the smallest baseline 10 of 12 in each cell.
- The forecast under Why.
- Dev runs (2026-12-18; their folders are removed before the freeze):
  - The dry round on all 48 scenario-groups, twice: the selections equal those of the final S5n run, no work is requested, the counters are equal (15 s).
  - A smoke-kind run (W15|linear|0.4 in both scenarios; 100-instance pools, one forced exceedance): R1u (2 selections) and R2u (a) (1224 values of 204 cells, s = 1.0349) passed. The selection decided both groups with 2 new cells (f089 and f090, 21.5 and 21.4 um2; 3.3 min per delay record); 13 pools were built; one follow-up round after the forced exceedance; status `confirmed` 36 min after the start. decide: R3u to R5u, R6u (947 values, largest deviation 0) and R9u (4 baseline slots) passed.
    - Its labels (not read on a smoke): Q1u LOST in both scenarios, with no array case that has a co-design cell; Q2u 1 of 1 against the smallest baseline and at the same node. The cheapest baseline of this group sits at the supply node, as in S5p; the two chosen co-design cells are those against the baseline at the input remap. 2 of its 6 final conditions are not final conditions of S5n.
    - Checks on it: R7u passed (2 chosen cells, worst leakage ratio 1.020; 910 rows ahead of the choices, all proved; nominal weights of 243 cells within 0.23 %; 259 s). R8u passed (6 starting exclusions and 1 of the run; the S5i check compares 1325 values in its group R4i and reports the two expected items only). R10u passed (2 cells evaluated, both fail the leakage condition on their records). R11u passed (the chosen pair of G, the new cell f089 against its baseline: 846 values compared, none fails).
  - A segment of 15 min on all groups, with the pools of the two S5p runs as sources: after R1u and R2u (a), the first pass decided 15 of the 48 scenario-groups without new work and asked for 11 exact budget rows (7 min), 20 energy rows and 4 Monte Carlo jobs before the segment ended.
  - The caps of the plan were set after these runs (plan, `budgets_basis`). Nothing else in the plan was changed after seeing them.
- The independent check R12u was written from this protocol, the plans and the stored dev runs before the freeze. It passes on the smoke-kind run (1305 values) and on the dry round of all groups (792 values). As an exercise at full size it was also run on the two S5p runs with the final S5i run as the reference: 96 of 96 baseline slots equal in both, and 50 and 56 final conditions that the reference does not hold, the numbers of S5s. Planted changes on scratch copies: 13 by its writer and 9 of mine each failed at the planted place (among them a cell of the dry round, a counter, a requested job, swapped, removed and duplicated exclusions, a baseline, a number of the reference statistic, a label, a gate entry, the labels of a failed gate, the class, a count and a median of the reading against S5n, the reference named, the number, the order and the per-target counts of the new conditions, a removed final condition, the form); four unchanged copies and one with the selections of the dry round in another order passed.
- Time: R1u 15 s; R2u (a) 9 min; the smoke-kind run 36 min; R7u 4 min, R8u under 1 min, R10u 8 min on the smoke-kind run. The S5p run of the 48 scenario-groups at 0.2 and 0.3 LSB took 2.4 h with 7 new cells (one evaluation of its conditions was repeated); the evaluation of the 222 conditions of S5n took 48 min.

## Not modelled, not done
- Everything listed in the S5p protocol under Not modelled.
- The form `life` at the relaxed targets; the row-level accuracy with the leakage in the sensing at the relaxed targets.
- The accuracy of the chosen cells (the next step).

## Record (after the freeze)
- Frozen at commit 9f446c6 (2026-12-18). Both runs below used the frozen plan and code (hashes in `s5u.json`, `run_info_init.json` and `decision_s5u.json`).
- **Smoke** (`results/S5u_each_20261218_1225_smoke`; W15|linear|0.4 in both scenarios, 100-instance pools; one segment, 12:25 to 13:01):
  - R1u passes (2 selections equal to the final S5n ones, no work requested, counters equal). R2u (a) passes (1224 values of 204 cells, s = 1.0349).
  - The selection decided both groups with 2 new cells (f089 and f090, 21.5 and 21.4 um2). 11 pools were built for round 0; the forced exceedance excluded one condition; 2 more pools and a follow-up round; status `confirmed` after round 1 with 7 exclusions (the 6 of S5n and 1 of the run).
  - decide: R3u (13 pools), R4u, R5u, R6u (947 values, largest deviation 0) and R9u (4 baseline slots equal) pass; R2u (b) passes (the 2 new cells read -0.48 % and -0.27 %). The entry `pass` of the gate is false, as on every smoke; the labels are not read.
  - R7u passes (2 chosen cells, largest ratio 1.020; 910 rows ahead, all proved; own nominal weights of 243 cells within 0.23 %; 236 s). R8u passes (6 exclusions at the start, 1 of the run). R10u passes (22 screened pairs of 15 cells between 1.09 and 1.12; 2 cells evaluated, record ratios 1.0964 and 1.0964, both above 1.05). R11u passes (the chosen pair of G, f089 against U|dac_remap|0.3|32|INV_Sn4|2.3759|0.8485: 846 values, none outside the tolerance). R12u passes (1335 values).
  - The run equals the dev smoke apart from dates, hashes, the paths of its pools and three delay ratios of one new cell, which differ in the 13th digit.
- **Main run** (`results/S5u_each_20261218_1321`; seven segments with a budget of 50 min, 13:21 to 19:23):
  - R1u passes (48 selections equal to the final S5n ones, no work requested, counters equal; 12 s). R2u (a) passes (s = 1.0349).
  - Segments 1 to 5 (13:21 to 17:58), the selection: 19, 38, 44, 45 and 47 of the 48 scenario-groups were decided at their ends, the last one at 17:58:51. New work: 22 energy rows, 16 exact budget rows, 126 Monte Carlo records, 15 layouts, of which 3 are not clean and count as unbuildable (f089, f095, f100), and 12 delay records (f090 to f094, f096 to f099, f101 to f103; 17.2 to 35.3 um2). The totals stay far below the caps (delay cells 100 of 300).
  - Segment 6 (17:58 to 18:56): 164 conditions, 86 pools, 15 to build (2000 instances; 5 to 19 min each, two at a time); the segment ended at its budget with the 15 pools built. Segment 7 (18:56 to 19:23): the 164 conditions evaluated (1577 s), none exceeds; status `confirmed` after round 0, with the 6 exclusions of S5n and none of this run.
  - decide: R3u (86 pools), R4u (2.3e-10 LSB), R5u, R6u (947 values, largest deviation 0) and R9u (96 baseline slots equal to those of the final S5n run) pass. R2u (b) passes: the 12 new cells read -0.79 % to -0.19 %; s with the stored records 1.0349. The gate passes; the labels are written.
  - Labels:

    | scenario, target | Q1u | groups with an advantage | array cases with a co-design cell | pairs (distinct cell pairs) | median r_cell (distinct cell pairs) | Q2u smallest baseline; same node | S5n: Q1n, groups, pairs, median r_cell |
    |---|---|---|---|---|---|---|---|
    | C, 0.4 | REDUCED | 5 of 12 | 71 of 120 | 12 (6) | 0.794 (0.704) | 10 of 12; 10 of 12 | HOLDS, 11 of 12, 22, 0.798 (0.704) |
    | C, 0.6 | REDUCED | 4 of 12 | 51 of 120 | 10 (6) | 0.705 (0.695) | 10 of 12; 10 of 12 | HOLDS, 12 of 12, 23, 0.705 (0.697) |
    | G, 0.4 | REDUCED | 4 of 12 (1 undetermined) | 70 of 120 | 11 (6) | 0.725 (0.761) | 10 of 12; 11 of 12 | HOLDS, 10 of 12, 20, 0.672 (0.672) |
    | G, 0.6 | REDUCED | 5 of 12 | 58 of 120 | 11 (5) | 0.643 (0.585) | 9 of 12; 10 of 12 | HOLDS, 11 of 12, 22, 0.643 (0.658) |

  - Reading, as fixed: Q1u reads REDUCED in all four cells. At the relaxed targets the co-design is not smaller at equal leakage against the cheapest baseline of the array cases; the statement of S5n (HOLDS in all four) is replaced by these labels. What remains is the advantage per group against the smallest baseline and against a baseline at the same node (Q2u: 9 to 10 and 10 to 11 of 12). 0.6 LSB in G is not a usable design point in any case (S5o). The labels say nothing about accuracy.
  - Groups without an advantage: 26 lack a co-design cell in some or all of their array cases (C 0.4 LSB 6, C 0.6 LSB 7, G 0.4 LSB 5 and one undetermined, G 0.6 LSB 7). Every array case without one has a supply-node baseline, apart from 7 cases of W14 nonlinear (C 0.4 LSB 2, G 0.6 LSB 2, and 3 of G 0.4 LSB whose search ended at the rejection limit). In the other 4 groups without an advantage the only shortfall is a chosen pair with r_cell above 0.80 (C 0.4 LSB 1, C 0.6 LSB 1, G 0.4 LSB 2): pairs with both cells at the supply node and r_cell 0.92 to 1.02, where the co-design cell has the smaller footprint but a layout that is not smaller by a fifth. In all, 7 of the 44 chosen pairs have r_cell above 0.80 (0.88 to 1.02), 6 of them with both cells at the supply node.
  - Against the forecast (Q2u against the smallest baseline: forecast 10, 10, 6 and 10; found 10, 10, 10 and 9): it was too low for G at 0.4 LSB and one too high for G at 0.6 LSB. The forecast did not predict Q1u; the loss there comes from the array cases whose cheapest baseline is at the supply node (47 to 69 of 120 per cell).
  - Chosen pairs: 44 (C 22, G 22), 37 of them with r_cell <= 0.80. Leakage ratios on the records 0.999 to 1.038 (`each`); model ratio over record ratio 0.9995 to 1.0007.
  - Against the final S5n selections: of the 87 S5n pairs, 43 have a pair in the same slot here (21 with the same cells); the baselines of 43 S5n pairs have none; one pair here is not an S5n pair. The median r_cell of the groups rises in 14 of 28 compared groups (median change +0.001, largest +0.251); 20 groups lose every pair.
  - Co-design slots (all four cells): 71 chosen, 113 none, 2 none within budget (G 0.4 LSB, W14 linear and nonlinear, remap against remap; each with one rejection for delay and leakage among its 8). Rejected cells on the records: delay only 68, leakage only 1, both 2; 10 unbuildable. Of the co-design cells of the final S5n run in these slots: kept 38, removed by the screen 92, by the leakage on the records 1; 55 slots had none.
  - Final conditions: 164, of which 131 are final conditions of S5n and 33 are new (C 0.4 LSB 15, C 0.6 LSB 4, G 0.4 LSB 13, G 0.6 LSB 1; named in `decision_s5u.json`). The new ones have not been through an accuracy check.
  - R7u passes (`independent_check_s5p.json`, 534 s): 282 searches (96 baseline, 186 co-design); the 71 chosen co-design cells meet the leakage condition (largest ratio 1.038) and the footprint condition, stored and recomputed ratios equal; 13655 rows ahead in the co-design searches, all proved (first reason: screen 6638, energy cap 6364, clipping 527, delay 68, budget 45, unbuildable 10, delay and leakage 2, leakage 1); own nominal weights against the stored model weights for 690 cells, largest deviation 0.35 %. Rows removed by the footprint condition alone 3947 (a lower bound, as in S5p), by the screen alone 1285.
  - R8u passes (`independent_check_r8p.json`): the S5i check compares 9171 values in R4i and 5106 reported values (164 conditions, 86 pools of 2000 instances); its only differences are the two items on the exclusion list (6 at the start, none of this run).
  - R10u passes (`r10p.json`): 71 screened pairs (51 cells) lie between 1.09 and 1.12; the 6 cells with the smallest model ratio (1.0901 to 1.0910) were laid out and evaluated: record ratios 1.0892 to 1.1005, all above 1.05.
  - R11u passes (`sel/s5a/independent_check.json`): the chosen pair of C, W14 linear 0.4, U|supply|0.3|10|INV_Sn2|1.3282|0.4743 and f102 (M|supply|0.3|16|INV_S|0.84|0.5), 3 conditions, both drift ends: 846 values, none outside the tolerance.
  - R12u passes (`independent_check_s5u.json`): 2108 values in its seven parts (the dry round 733, the reference statistic 952, the decision 252), none differs.
- All checks pass; the labels stand.
- `sel/edl.json` of the main run (149 MB) and `sel_smoke/edl.json` of the smoke (147 MB) are above the file-size limit of the repository host and are stored as `edl.json.gz`; the restored files have the SHA-256 76a90049c39f2edd9d9e7365ace146039470eb4dd2eba7e7b53db3184d7d386a and f3cd04bd7d69393af6847c99a33e775ebf63aa9d511f6beecf4b2b06ada974df. The README gives the command.
- No amendment.
