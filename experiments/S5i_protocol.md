# S5i protocol: the S5f selections with the update staleness in the budget, signed off in device pools

Frozen before the smoke run. Plan: `experiments/S5i_config.json`; code: `experiments/S5i_poolsignoff.py`.

Inputs, read only:
- the S5f run `results/S5f_20261210_1835` (rule, records, layouts, delay records) and everything it reuses;
- E5 (`results/E5_20261024_0210/e52_limits.csv`): the update rule of the compensation;
- the device pools of S4q and S4r (`pools/`), and the pool builder of S4q (`S4q_noniso.pool_job`, 2000 instances of the E4 draws);
- the evaluation functions of S4p (`cell_levels_2`), S4r (`S4r_posthoc_sinh.levels`) and E5 (`quantized_switch`, `x_of_v`).

## Why
- **No pool evidence for the selected cells.** S4q and S4r evaluated every selected cell in device pools at its binding pair, and replaced a cell that exceeded its limit there. S4v, S5e and S5f changed the selections without repeating this.
  - 15 of the 51 cells chosen in S5f appear in the S4q or S4r confirmation records, and those were evaluated at one year and at the S4q pairs only.
  - 16 S5f records bind at a = 1, which no pool evaluation covers.
  - The S5f budget values of the chosen cells lie at 0.953 L in the median and at up to 0.9994 L. The model agreed with the pools within 0.968-1.033 (S4q, S4r). A sign-off by the model alone can therefore pass cells that the pools would not.
- **A missing term.** The S5f budget leaves out the staleness of the compensation between two updates (S1 and S5f list it as not modelled).
  - E5 and E6 update the compensation when the drift factor has moved by r = 1.1 % (61-64 updates in the first year).
  - With that rule the staleness is of the size of the replica term (0.03 against 0.02-0.05 LSB). The budget and the update count of E6 do not fit together without it.
- **Formulas only.** The compensation terms and their root-sum-square with the cell error are formulas (S1). They were checked against E5, which is isothermal and uses other cells.

## Rule
- As S5f, with two additions.
- **Update staleness.** The compensation holds the drift factor of its last update, and a new update follows when the estimate has moved by the fraction r = 0.011 (E5: 0.0110-0.0115).
  - The held value is centred in the step, so its relative error against the estimate is uniform in [-r/2, r/2] (rms r / sqrt(12)).
  - Like the replica error it is a relative error of a_hat, common to an array. It enters the replica term: q' = sqrt(q^2 + r^2 / 12), at every drift factor.
  - The other terms and the budget condition are those of S5f.
- **Pool sign-off with follow-up** (below). A row that exceeds its limit in the pools is excluded, and the selection is repeated.

## What is done
- **Selection state.** The S5f records are copied into the run (`sel/`). The S5f selection code runs on this copy, unchanged.
  - First with the S5f terms and no exclusion (R1i).
  - Then the staleness is written into the copied terms. The budget values computed with the S5f terms are set aside; the stored range values and data-line terms do not depend on q and are kept.
- **Conditions.** For every chosen record (U_n and M_{u,n} of every group), grouped by (scenario, cell, error column, L):
  - the binding pair: the pair (P, R) of the scenario with the largest budget value at the five stored drift factors (the lower bound of the S5f protocol, with the terms of this plan);
  - the drift factors a = 1, a(1 d), a(30 d), a(1 y).
- **Pools.** 2000 instances per (cell hardware, PVT point), built with the S4q builder for both points of the pair. Stored S4q and S4r pools of the same hardware and point are reused.
- **Pool evaluation** at each drift factor, for the read of the group (linear, or s(V) = V0 sinh(V / V0) with the group's V0 and exponent):
  - threshold verify on the pool of P, read on the pool of R with the references of R (tracked), as S4q;
  - at the supply node the supply rule is V_SL = V_sp,nom(R) + D / a, also for the nonlinear reads, as in the S4q model;
  - e_sys: per branch type, the rms over the encoded levels of the per-level rms over the instances (clipped instances and errors above 15 LSB excluded, as S4n); the larger of the two types.
- **Pool budget value.** B_sys(a) = sqrt((e_sys(a) / g)^2 + e_rep'(a)^2 + e_DL(a)^2 + e_SL(a)^2), with the terms of this plan and the node guard g, against L. As in S4q and S4r, the pool error is held against the guarded limit.
- **Decision per condition.** The condition exceeds if B_sys > L at any of the four drift factors (point estimate). A percentile bootstrap interval (2000 resamples of the instances) is reported where B_sys is within 5 % of L.
- **Follow-up.** The rows of exceeding conditions are excluded for their (scenario, error column, L), and the selection is repeated. New cells get layouts, delay records, budget values and pools as above. Rounds repeat until no chosen record exceeds, at most 6 follow-up rounds. A condition evaluated in an earlier round is not evaluated again.
- **Compensation in the loop** (reported, not part of the decision). At the binding drift factor of each condition, on the same pools, for 64 arrays:
  - a_hat = a (1 + r u) / (1 + q z): z standard normal per array in 32 antithetic pairs (z, -z), q the S1 replica value for 1024 replicas at the time of a; u stratified over [-1/2, 1/2];
  - the supply-line voltage rounded to the grid of the 10-bit DAC (1.8 V / 1023), supply node only;
  - the data line rounded to the 8-bit grid on the span of the read map, with the E5 convention (verify exact, read quantized);
  - at the input remap the map uses a_hat; at the supply node the supply uses a_hat.
  - The total error (same statistic as e_sys, over instances and arrays) is compared with sqrt(e_sys^2 + e_add^2), once with the replica term of this plan and once with that of a uniform drift (15 q' rms_l(g_l / dg)), which is what the pools contain.

## Checks
- **R1i.** Before the staleness is added, and with no exclusion, the selection code reproduces the S5f selections from the copied records without new work (same keys, statuses and rejections; same record counts).
- **R2i.** Every pool used: its nominal switching points equal the model's within 1e-6 V.
- **R3i.** The evaluation function of this plan equals `cell_levels_2` of S4p for every linear-read condition (both nodes), and `S4r_posthoc_sinh.levels` for every nonlinear-read condition at the input remap, within 1e-9 LSB, with the same clipping flags.
- **R4i.** Independent check, written without reading `S5i_poolsignoff.py`: the staleness in the terms, the binding pairs, e_sys, the pool budget values and the decisions of every condition from the stored pools.

The labels are written only if R1i-R3i pass and the rounds ended with no exceeding record. They stand only if R4i passes.

## Criteria
- **Q1i.** MODEL_HOLDS_AT_SELECTED_CELLS_k/K: drift points of all evaluated conditions where the model error and e_sys agree within max(15 %, 0.02 LSB), the tolerance of the earlier validations.
- **Q2i.** SELECTED_CELLS_MEET_BUDGET_IN_POOLS_k/K after the follow-up rounds, with the number of rounds and exclusions.
- **Q3i.** BUDGET_FORMULA_NOT_BELOW_LOOP_k/K: conditions where the simulated total does not exceed the formula with the terms of this plan.
- **Reported:**
  - per condition: e_sys, the model error, the terms, B_sys and its interval, the loop totals, the shares of instance-levels beyond 0.5 and 1 LSB;
  - the range of model / e_sys;
  - the slots that changed against S5f (by the staleness, and by the pool sign-off), and the cell areas;
  - the S5f labels (Q1f-Q3f) recomputed for the final selections.

## Known before the freeze
- The S5f results and the two reviews of 2026-12-11 that asked for this step.
- The supply-node evaluation of the nonlinear reads in pools is new in this plan. S4r had it for the input remap only. R3i cannot check it against earlier code; Q1i compares it with the S4q model.
- Choice of r: the E5 rule is kept so that the update counts of E5 and E6 stay valid. A finer rule (more updates) would shrink the term in proportion to r.
- Dev runs in a scratch copy (smoke groups C and G W15|linear|0.2, pools of 100 instances, 8 arrays), before these files were final:
  - First run, with the S5f terms: R1i passed; 10 conditions and 20 pools; 4 conditions exceeded (one of them forced); the follow-up selection started and stopped at the S5f smoke budget of 6 delay cells.
  - Second run, with the follow-up limited to the forced condition: R1i and R2i passed; R3i largest difference 1.3e-10 LSB; round 1 built 2 pools and evaluated 1 new condition; the model was within tolerance at 80 of 80 drift points. With 100 instances the bootstrap intervals are about +-10 %, and 3 of 10 conditions exceeded.
  - One stored S4q pool pair with 2000 instances (U|supply|0.3|28|INV_Sn4|2.2224|0.7937, sf 27 -> -40 C at 1.98 V): the evaluation function gives the S4q value (e_sys 0.19753 LSB); one evaluation takes 0.13 s.
  - Third run, with the staleness: R1i passed; the staleness part of the replica term is 0.033 LSB (16 levels), so e_rep' is 0.038 LSB at a = 1 and 0.057 LSB at a(1 y), against 0.019 and 0.046 LSB in S5f. The selection of the two groups went deeper than in S5f (one new baseline layout) and stopped where a candidate needed a Monte Carlo clipping record, which the S5f smoke budget does not allow.
  - Changes after these runs:
    - the staleness term was added after the first two runs, when the review of the budget showed that the E5 update rule makes it as large as the replica term;
    - the arrays of the loop are drawn in antithetic pairs, because the cell error has a mean and a non-zero sample mean of z shifted the total;
    - conditions of earlier rounds are reused;
    - the smoke follows up the forced condition only, and its S5f budgets are raised (6 Monte Carlo cell-points, 14 delay cells, 150 exact rows).

## Not modelled
- As S5f, except the staleness. In particular: PCM programming and read noise in the pools (the pools hold the transistors; the PCM follows the uniform drift), the activation-energy spread, DAC nonlinearity and offset.
- Only the binding pair of each condition is evaluated in pools, at four drift factors. Another pair could be worse in the pools than in the model.
- The decision uses point estimates, as S4q and S4r did.
- The first-year update count belongs to r = 0.011. The updates are not simulated in time.

## Record (after the freeze)

### Run
- Frozen at commit 254518f. Amendments: 1 (run time, 4ab1e9c), 2 (rule: r = 0.0025, 1980995), 3 (run time, 1980995), 4 (reporting, 6aa0b0c); each is in `S5i_amendment_<n>.json` with its reason and what was known when it was made. Under amendment 2 the statements above about r = 0.011, the E5 counts and the first-year update count no longer describe the run: the staleness term uses r = 0.0025, and the first year has 280 updates.
- The independent check (`S5i_independent/s5i_independent_check.py`) was written from the protocol, the plan, amendments 1-3 and the earlier code it names, without reading or importing `S5i_poolsignoff.py`.
- Smoke runs (all three are kept):
  - `results/S5i_20261211_0212_smoke` (r = 0.011): cut by a container restart at 02:43 during the selection after the staleness step; the cause of amendment 1. Not resumed.
  - `results/S5i_20261211_0246_smoke` (r = 0.011): R1i passed; the selection stopped at the smoke Monte Carlo budget (status budget_exceeded_mc) before any pool was built; quoted in amendment 2. Not resumed.
  - `results/S5i_20261211_0430_smoke` (r = 0.0025, 100-instance pools, 8 arrays): R1i-R3i pass (R3i 1.3e-10 LSB); round 0 evaluated 10 conditions (1 exceeds), round 1 the forced follow-up (status max_rounds, as the smoke limits the follow-up). Its `decision.json` was written before amendment 4 and counts the rows of both rounds (80/80, 10/20, 40 pools). With the amended code the same records give 44/44, 5/11 and 22 pools (tested on a copy; the folder is left as it was). The independent check passes on it: 1740 values, none differs; 695 reported quantities, none differs.
- Main run `results/S5i_20261211_0436`: 7 planned segments of 100 min, 2026-12-11 04:36 to 14:58 JST (`run.log`, `stdout.log`, `run_info_advance_*.json`).
  - Segment 1 (04:36-06:32): R1i, the staleness step, the round-0 plan (171 conditions, 109 pools, of which 30 stored in S4q and S4r and 79 to build), 32 pools.
  - Segment 2 (06:32-08:28): 33 pools.
  - Segment 3 (08:28-09:09): 12 pools; ended by a container restart at about 09:09. The last pool record (09:08:33) is complete; every pool file of the run loads, and no record was lost.
  - Segment 4 (09:11-10:55): the last 2 pools; round 0 evaluated (2198 s); the round-1 selection began.
  - Segment 5 (10:55-12:37): round-1 selection decided; 11 pools; round 1 evaluated (353 s); the round-2 selection began.
  - Segment 6 (12:38-14:19): round-2 selection, mostly the Monte Carlo clipping sign-off of one candidate (M|dac_remap|0.3|2|INV_Sn4|0.84|2) at 21 points.
  - Segment 7 (14:20-14:58): round-2 selection decided; 6 pools; round 2 evaluated (235 s); status confirmed.
  - When a segment reaches its budget during the pools, the jobs already handed to the two processes finish and are stored without a log line; the next segment finds them. Segment 1 logged 27 of its 32 pools and segment 2 logged 28 of its 33.
  - Decisions at 14:58; the independent check at 15:00 (152 s).
- New records of the selection (`sel/`):
  - 10 layouts (f018-f027), all clean; 10 delay cells, all evaluable;
  - no energy row; 176 Monte Carlo clipping records at 23 cell-points (3 cells);
  - 66 rows with exact budget values under the terms of this plan; 51 new rows with data-line terms (505 in all).
  - Every budget was respected (300 delay cells, 6000 energy rows, 200 Monte Carlo cell-points, 1500 exact rows).
- Pools: 96 built in this run (`pools/`, 2000 instances each) and 30 stored in S4q and S4r; 126 in all.

### Checks
- R1i passes: with the S5f terms and no exclusion, the selection code gives the S5f selections from the copied records without new work (same counters).
- R2i passes: 126 pools, none failed.
- R3i passes: largest deviation 2.4e-10 LSB over the linear-read conditions (both nodes) and the nonlinear-read conditions at the input remap.
- R4i passes (`independent_check.json`):
  - 3 rounds, 216 distinct conditions (513 rows over the rounds), 2052 drift points, 126 pool files, 852 pool evaluations;
  - 27574 values that decide the result, none differs (largest relative deviation of e_sys 2.8e-13; tolerances 1e-6 for e_sys and budget values, 1e-9 for terms);
  - 16003 reported quantities (model values, tails, the formula side of the loop, records of the decision), none differs;
  - the nonlinear read at the supply node, which R3i cannot check: 47 conditions; under the check's own reading (verify and clipping as at the input remap, read current a A s(D/a - dR) at V_SL = V_sp,nom(R) + D/a) every stored e_sys is reproduced;
  - 24 anchors (stored S4q and S4r confirmation values, one year, 2000 instances) with the check's evaluation: largest relative deviation 2.2e-14;
  - the selections themselves are not recomputed; the check verifies that the conditions of the last round are the chosen records of `sel/selections.json` and that each has its lower bound within L. The loop totals and bootstrap intervals are taken as stored.
  - Readings noted by the check: the 15 % of the Q1i tolerance can be read as 15 % of e_model or of e_sys; the flags are the same under both at all 2052 points. Q1i and Q3i count distinct conditions (amendment 4); counted over the last round only they read 684/684 and 77/171.

### Decisions
- Q1i: MODEL_HOLDS_AT_SELECTED_CELLS_864/864 (216 conditions, 4 drift points each).
- Q2i: SELECTED_CELLS_MEET_BUDGET_IN_POOLS_171/171 after 2 follow-up rounds (42 exclusions).
  - Round 0: 171 conditions, 26 exceed. Round 1: 28 new conditions, 16 exceed. Round 2: 17 new conditions, none exceeds.
  - The 42 excluded rows belong to 17 cells: G M at the input remap 28, G U at the supply node 9, C U at the supply node 5. All bind at one year, and all at a pair read at ff, -40 C (programmed at 85 C in G, at 27 C in C). Their model values were 0.977-1.000 L, their pool values 1.0003-1.0275 L.
- Q3i: BUDGET_FORMULA_NOT_BELOW_LOOP_93/216. In the other 123 conditions the simulated total exceeds the formula by up to 2.0 % (more than 1 % in 16, more than 1.5 % in 2); the range of loop / formula is 0.979-1.020 with the terms of this plan and 0.979-1.021 with the replica term of a uniform drift.

### Reported
- **Model against pools.** model / e_sys is 0.964-1.042 over the 864 points (median 1.002). By kind: linear read 0.968-1.042 (input remap) and 0.978-1.023 (supply node); nonlinear read 0.967-1.042 (input remap) and 0.964-1.023 (supply node, median 0.989).
- **Margins of the final cells (point estimates against bootstrap intervals).** B_sys / L of the 171 conditions of the last round: median 0.947, upper quartile 0.985, largest 0.997. 78 lie within 5 % of L and have intervals; 55 of these intervals reach above L (largest upper end 1.025). For these conditions the pools do not separate the cell from the limit: the decision is a point estimate, as frozen.
- **Terms.** The staleness part of e_rep' is 0.0072-0.0076 LSB at the binding points; e_rep' is 0.0205-0.0465 LSB. The binding point is one year in 200 of 216 conditions and a = 1 in 16.
- **Tails at the binding point.** Share of instance-levels beyond 0.5 LSB: median 0.049, largest 0.125; beyond 1 LSB: largest 0.010. No error beyond 15 LSB.
- **Slots changed against S5f** (`sel/selections.json` against the S5f run):
  - by the staleness alone: none (the selection after the staleness step equals S5f in all 254 slots);
  - by the pool sign-off: 30 of the 254 slots, in 21 groups (C 5, G 25): U supply 12, M_{remap,remap} 10, M_{supply,remap} 6, M_{supply,supply} 2.
    - 29 slots hold another cell; area changes from -2.35 to +14.02 um^2.
    - 1 slot (G W15|linear|0.3, M_{supply,supply}) is now none within budget: after its baseline changed, the 9 candidates in reach fail the delay comparison.
    - 4 of the 30 changes follow from a changed baseline (the reference of the delay comparison), not from an exclusion of the slot's own cell.
  - Status counts: 174 chosen, 62 none, 18 none within budget (S5f: 175, 62, 17). Distinct chosen cells: 49 (S5f 51; 5 new, 7 no longer chosen).
- **S5f labels on the final selections** (`sel/decision.json`): Q1f and Q2f are unchanged. Q3f (provisional) changes in G only:

| table copies | dataset | S5f | final |
|---|---|---|---|
| one shared | iris | 7/24 | 6/24 |
| one shared | wine | 20/24 | 15/24 |
| one shared | breast cancer | 24/24 | 23/24 |
| one per feature column | iris, wine, breast cancer | 6/24 | 5/24 |
| one per feature column | digits, synthetic | 13/24 | 12/24 |

  - The S5h robust array decisions were made on the S5f selections; they are not repeated here.
- **Update threshold.** r = 0.011 is reported from the arithmetic of amendment 2 only (13 S5f records exceed at their binding point, the largest by 1.06 %); the pools were built and evaluated with r = 0.0025.
