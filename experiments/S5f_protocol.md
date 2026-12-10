# S5f protocol: the S5e selections with the error budget of the compensation itself

Frozen before the smoke run. Plan: `experiments/S5f_config.json`; code: `experiments/S5f_reselect.py`.

Inputs, read only:
- the S5e run `results/S5e_20261209_1410`: rule, stored records, layouts, delay records;
- the runs it reuses (S4q, S4t, S4u, S4v, S4w, S4s, S4x, S5a, E6);
- S1 (`experiments/S1_config.json`, `experiments/S1_budget.py`, `results/S1_20261129_2215`): the compensation terms and their reference setting.

## Why
- S1 defined the errors of the drift compensation itself: the replica estimate of the drift factor, the data-line DAC and, at the supply node only, the supply-line DAC. It gave the design rule e_cell <= g sqrt(L^2 - e_add^2).
  - At the S4j/S4l selections the budget did not bind (margins 42-98 % at tt).
  - The S4q, S4v and S5e sign-offs use e_cell only. S4v's drift-range condition leaves margins down to 0.03 %.
- S5e post hoc (`posthoc_compensation_budget.json`): with the S1 reference setting, without the data-line DAC term and at two drift factors only, at least 39 of the 144 cell records used by the S5e array choice exceed the S1 rule. 24 of the 48 groups are affected.
- The S5e selections therefore do not meet their targets under the project's own budget. This plan repeats them with the budget in the sign-off.

## Rule
- **As S5e.** Everything except the range condition:
  - U_n per node; M_{u,n} per available baseline and node, with energy cap E'(u) and the delay condition against u;
  - the pool, area levels, energy cap, clipping rule with Monte Carlo and the search order;
  - 8 delay rejections per search;
  - new layouts with the S4s generator, evaluated as in S5a;
  - the S5e amendments 1-3.
- **Budget condition** (replaces the range condition). A row passes if, for every error pair (P, R) of the scenario and every drift factor a of the S4v grid:

  (e(a) / g)^2 + e_add(a)^2 <= L^2

  with:
  - e(a): the group's error column of the pair at a (S4v pair values);
  - g: the node guard (input remap 1, supply 0.91);
  - L: 1.10 r* for U and r* for M;
  - e_add(a)^2 = e_rep(a)^2 + e_DL(a)^2 + e_SL(a)^2.

  This is the S1 rule e <= g sqrt(L^2 - e_add^2) at every point of the drift range.
- **Terms.** S1 formulas and S1 reference setting: 1024 replica cells; data-line DAC span-trimmed, 8 bits; supply-line DAC full scale 1.8 V, 10 bits.
  - **e_rep(a).** S1 replica law 15 q(N, t) rms_l(sqrt(E[(G_l(t)/a_inf)^2])) / dg, from the S1 replica Monte Carlo (same settings and seeds) at the time of every drift factor of the grid.
    - The time is t(a) = t0 (a^(-1/0.049) - 1), inverting the S4v drift factor a(t) = ((t + t0)/t0)^-0.049.
    - The named grid points (1 d, 30 d, 1 y) use their named times, and a = 1 uses t = 0.
    - So the replica term is computed, not bounded, at every point where the condition is evaluated.
  - **e_DL(a, R).** S1 law 15 Delta / sqrt(12) rms_l(1 / M'(theta_l)), Delta = (M(1) - M(0)) / 255. M is the input map at the read point R: V(x) = I^-1(f (g_lo + x dg) D) on the nominal lower-divider curve of the read model, with f = a at the input remap and f = 1 at the supply node; central difference 1e-3 as S1.
  - **e_SL(a).** S1 law 15 gamma rms_l(g_l / dg), gamma = (1.8 / 1023) a / (2 D), at the supply node only. It is applied at every a, including a = 1. S1 evaluated it at a(1y) only, where it is half its value at a = 1.
  - **Levels.** The rms is over the levels of the group's column: 16 levels for the e15 columns, the first 15 for the e14 columns. S1 used 16.
- **Evaluation.** For a row and a pair, the budget value is B = max over a of sqrt((e(a)/g)^2 + e_add(a)^2). The row passes if B <= L at every pair.
  - Bounds from stored S4v-format values ([max, a at max, e(1), e(a1y), e(a1d), e(a30d)] per column):
    - lower bound: the largest sqrt((e_p/g)^2 + e_add(a_p)^2) over the stored points p;
    - upper bound: sqrt((max/g)^2 + max_a e_add(a)^2).
  - A pair whose lower bound exceeds L fails, and one whose upper bound is within L passes. The others are evaluated exactly over the grid.
  - Pairs without stored values are evaluated exactly, combo by combo in the S5e order with S5e's early exit.
  - Every decision equals that of the exact evaluation (lower bound <= B <= upper bound).
  - Run time only (no effect on the result): energies of up to 10 pool rows ahead; first-combo exact evaluation of up to 4 rows ahead without stored values; data-line terms of up to 10 rows ahead with stored values; exact and data-line evaluations split over two processes.
- **Array choice** (as S5e; provisional).
  - Cost = N A_layout + copies P_table at the input remap, + 0 at the supply node.
  - P_table = 2^8 entries x 8 bits of sky130_fd_sc_hd__dfxtp_1 = 40 999.3 um^2: the data-line DAC of the budget has 8 bits.
  - The S5e table (51 249.2 um^2, 10 bits) is reported alongside.
  - The node-specific periphery is sized in a later plan (S5g). This choice is not a final array result.

## Checks
- **R1f.** With e_add = 0, the selection code of this plan reproduces all 48 S5e selections (status; U_n and M_{u,n} keys; rejections with their reasons) from the stored records, without requesting new work.
- **R2f.** The replica Monte Carlo at 1 y reproduces `results/S1_20261129_2215/replica.json` exactly.
- **R3f.** e_rep, e_DL and e_SL of this code at tt27, a(1y), 16 levels, reproduce the terms that S1 stored for its tt selections at the reference setting (`tt_selection.json`) within 1e-9 relative.
- **R4f.** Bounds and exact values agree. For every exactly evaluated pair that had stored S4v-format values:
  - lower bound - 1e-12 <= B <= upper bound + 1e-12;
  - the recomputed S4v-format values equal the stored ones (1e-12 relative).
- **R5f.** New cells as S5e R3e: controls R3 and R4; extraction within 1 nm of the drawing; the lower node at theta within the S5a tolerance; every case of every evaluable cell settled.
- **R6f.** Independent check, written by someone who does not read `S5f_reselect.py` or `S5f_terms.py`, from this protocol, the config and the stored records:
  - (a) the terms, the bounds and every decision (rows ahead failing, chosen rows passing, rejections), the array choices and the labels;
  - (b) the S5a independent check on the first new baseline and co-design cells.

## Criteria (each scenario, table bound and dataset)
The labels are written only if R1f-R5f pass and every group is decided. They stand only if R6f passes.
- **Q1f.** CO_DESIGN_EXISTS_k/24 (groups with an M*) and DELAY_SAFE_k/24 (every chosen M* meets the delay condition against U*).
- **Q2f.** CELL_ADVANTAGE_k/24: A(M*)/A(U*) <= 0.80, layout areas.
- **Q3f (provisional).** ARRAY_ADVANTAGE_k/24: r_eff <= 0.80 with the 8-bit table, supply node 0.
- **Reported:**
  - U_n, M_{u,n}, rejections, budget values and their terms;
  - the changes against S5e;
  - the binding term per chosen cell (e at the binding point against e_add);
  - the counts with the 10-bit table.

## Budgets
- New: 300 delay cells, 6000 energy rows, 200 Monte Carlo cell-points, 1500 rows with exact budget values. The budget condition is stricter than the range condition, so the searches go deeper than in S5e, which used 86 delay cells and 278 range rows.
- Segments of at most 80 minutes; if a budget would be exceeded, the pending groups stay undecided and are reported.

## Known before the freeze
- S5e post hoc 1 (`posthoc_supply_periphery.json`) and post hoc 2 (`posthoc_compensation_budget.json`), as recorded in the S5e protocol.
- Consistency of the earlier plans with this one:
  - the E6 table width (10 / 9 bits, full-scale data-line DAC) does not match the S1 reference data-line DAC (span-trimmed, 8 bits), which S5c and S5e combine. This plan uses 8 bits for both the budget and the provisional table.
  - the S1 span-trimmed DAC is re-trimmed at every PVT point (S1 audit), which is an idealization kept here.
  - the line drivers and the supply node's adjustable supply are not sized here (S5g).
- Dev runs in a scratch copy (`S5f_20261210_1613_smoke`, smoke groups C and G W15|linear|0.2, before these files were final):
  - replica Monte Carlo at the 53 grid points: 623 s; e_rep(1024) 0.0190 LSB at a = 1, 0.0459 at a(1y), non-decreasing in t;
  - R1f, R2f, R3f (18 terms, deviation 0) and R5f passed, and R4f had no pair to compare; both groups were decided in 8 rounds (38 rows with exact values, 136 with data-line terms, 4 new layouts, 4 delay cells);
  - changes against S5e that were seen:
    - C: U_supply k28 INV_Sn4 -> k24 INV_Sn8 (the former fails the budget);
    - C: M_{supply,supply} none within budget -> M|supply|0.2|16|INV_Sn4|1.68|4;
    - G: U_dac_remap 0.3 V INV_Sn2 -> 0.2 V INV_Sn4;
    - G: M_{dac_remap,dac_remap} -> M|dac_remap|0.15|8|INV_Sn4|0.84|4;
    - G: M_{supply,dac_remap} -> M|dac_remap|0.3|4|INV_S|0.84|2;
  - the dev smoke had no exact evaluation of a pair with stored values. A separate dev test ran the exact job on two stored rows (U|supply|0.3|28|INV_Sn4|2.2224|0.7937, U|dac_remap|0.3|96|INV_Sn2|4.1151|1.4697) at the three C pairs of combo ff_v162: 96 values, recomputed S4v-format values equal to the stored ones, lower bound <= B <= upper bound in all.
  - A dev check of R1f over all 48 groups, with the code of these files, passed: no mismatch, no pending group, no requested work.
  - Changes after the dev runs: budgets raised as above; the config's text on ngspice corrected (the device curves come from short ngspice DC sweeps).

## Not modelled
- As S5e.
- Nonlinearity and offset of the DACs; replica staleness between updates; the replica read-out circuit; the span trimming circuit; a temperature-dependent replica estimate.
- The periphery is sized in S5g.

## Record (after the freeze)

### Run
- Frozen at commit 9953094. The independent check (a) was written at commit 1a8b42d without reading `S5f_reselect.py` or `S5f_terms.py`.
- Smoke run `results/S5f_20261210_1724_smoke` (W15|linear|0.2, C and G):
  - R1f-R5f pass; both groups were decided in 8 rounds (38 rows with exact values, 136 with data-line terms, 4 new layouts, 4 delay cells), as in the dev smoke. R4f had no pair to compare.
  - The independent check (a) passes: 12 searches (10 chosen, 2 none), 191 rows ahead proved failing.
- Main run `results/S5f_20261210_1835`: 4 planned segments of 60 min, 2026-12-10 18:36 to 22:41 JST (`run.log`, `run_info_run_*.json`).
  - The segment budget was 60 min (the config text names 80). The shorter budget keeps a round started near the end of a segment within the 2-hour limit of a background process.
  - Segment 1 (18:36-19:46): the replica Monte Carlo at the 53 grid points (761 s), R2f, R3f, R1f, 2 rounds.
  - Segment 2 (19:46-20:58): 2 rounds; 29 of 48 groups decided.
  - Segment 3 (20:59-22:01): 3 rounds; 40 of 48.
  - Segment 4 (22:01-22:41): 7 rounds, the last without new work; 48 of 48.
  - Segments 1-3 ended at their budget. No error and no restart.
  - Decisions at 22:41.
- New records:
  - 18 layouts (f000-f017), all clean;
  - 18 delay cells, all evaluable;
  - 20 energy rows, no Monte Carlo cell-point;
  - 152 rows with exact budget values, 454 rows with data-line terms.
  - Every budget was respected (300 delay cells, 6000 energy rows, 200 Monte Carlo cell-points, 1500 exact rows).
- Correction to the independent check (found on 2026-12-10 before its run on the main run, commit 4d17a60):
  - Its informational field `e_rep_nondecreasing_in_t` reversed the grid order, which is already ascending in t, and so tested the opposite direction. It read `false` on the smoke run.
  - It now tests the grid order for each level set. The field has no effect on the pass.
  - On the stored terms, e_rep does not decrease in t at any of the 53 points, for 16 and for 15 levels. The claim under "Known before the freeze" holds.

### Checks
- R1f passes: with e_add = 0 the code reproduces all 48 S5e selections without new work.
- R2f passes.
- R3f passes: 18 terms, deviation 0.
- R4f passes: 304 exact values (19 pairs of 8 supply-node rows; U 96, M 208) had stored S4v-format values.
  - The recomputed values equal the stored ones, and lower bound <= B <= upper bound in all 304.
  - B equals the lower bound in all 304 (largest difference 2.8e-17). The upper bound is at least 8.3e-4 above B.
- R5f passes:
  - controls R3 and R4 pass on the 18 new layouts;
  - extraction equals the drawing (largest deviation 4.5e-13 nm);
  - the lower node at theta is within 5.2e-5 LSB of V_sw(R);
  - every case of every new cell settled.
- R6f (a) passes (`independent_check.json`, 84 s):
  - 254 searches checked, none pending: 175 chosen, 62 none, 17 none within budget.
  - 3211 rows ahead of the outcomes, all proved failing. By first condition: cap 2698, delay 195, clipping 169, budget 131, not evaluable 11, unbuildable 7. None is undecidable, and none meets all conditions.
  - The 131 budget failures are decided by the lower bound without e_DL (106), by the lower bound with the stored e_DL (17) and by exact values (8).
  - All 175 chosen rows pass the budget.
  - Terms:
    - the 53 grid points and times;
    - 106 e_rep values;
    - 2544 e_DL values (24 sampled entries);
    - the replica Monte Carlo rerun at a = 1 and at grid point 25 is identical;
    - R3f's 18 terms.
  - R4f: the 304 values, and 34288 own bound checks.
  - 540 delay values; 480 array choices and 60 labels.
  - Largest relative deviation 2.2e-16.
  - Budget reading: the outcome is the same under the level-wise and the row-by-row reading in all 254 searches. Two stored rejected lists match the level-wise reading only: as in S5e, they hold a 9th rejection from the level that reached 8.
- R6f (b) passes (`s5a/independent_check.json`): the S5a independent check on the new cells f000 (U|dac_remap|0.2|40|INV_S|2.6563|0.9487) and f005 (M|dac_remap|0.15|8|INV_Sn4|0.84|4). 846 values, none failed; largest deviation 0.054 of its tolerance.

### Decisions
- Q1f: CO_DESIGN_EXISTS_24/24 and DELAY_SAFE_24/24 for C and G at every dataset and table bound.
  - Every chosen co-design meets the delay condition against its baseline (largest ratio of any quantity 0.44-0.99).
  - The protocol writes DELAY_SAFE_k/24; the code writes k over the number of groups with a co-design, as S5e did. That number is 24 in every label, so the two readings agree.
- Q2f (A(M*) / A(U*) <= 0.80): C 22-23/24, G 22-24/24. S5e had the same ranges.
  - C one shared table: 23/24 (S5e 22) for wine, breast cancer, synthetic and digits; 22/24 (S5e 23) for iris.
  - C one table per feature column: 22/24 (S5e 23).
  - G: unchanged, except one shared table, wine: 24/24 (S5e 22).
- Q3f (provisional; r_eff <= 0.80 with the 8-bit table, supply node 0). In brackets: the 10-bit table, then S5e.

| set | table copies | iris | wine | breast cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | one shared | 8/24 (8; 8) | 8/24 (8; 8) | 14/24 (14; 13) | 16/24 (16; 15) | 15/24 (16; 15) |
| C | one per feature column | 8/24 (8; 8) | 8/24 (8; 8) | 8/24 (8; 8) | 8/24 (8; 8) | 8/24 (8; 8) |
| G | one shared | 7/24 (7; 11) | 20/24 (18; 16) | 24/24 (23; 23) | 24/24 (24; 24) | 24/24 (24; 24) |
| G | one per feature column | 6/24 (6; 6) | 6/24 (6; 6) | 6/24 (6; 6) | 13/24 (13; 12) | 13/24 (13; 12) |

### Reported
- **Records.**
  - U_n and M_{u,n} with their budget values are in `selections.json` and `decision.json`: `budget_over_L`, `budget_pair`, and `budget_exact` (exact value, or upper bound where the bounds decided).
  - Array choices with both tables are in `decision.json` (`choices`).
- **Changes against S5e** (`S5f_posthoc_consistency.py`, `posthoc_consistency.json`, part B).
  - 64 of the 258 S5e slots changed, in 27 groups:
    - U input remap 14, U supply 16;
    - M_{remap,remap} 14, M_{supply,supply} 12, M_{supply,remap} 8.
  - Four M slots are gone, because G W14 nonlinear 0.2 and G W15 v1_b+0.5 0.2 have no supply-node baseline any more. No slot is new.
  - Reasons:
    - 51: the S5e key fails the budget (1 by its exact value, 50 by the lower bound with the S5f data-line terms);
    - 13: the U_u of the slot changed. In 1 the S5e key exceeds the energy cap of the new U_u. In 6 an earlier row of the search order qualifies under the new U_u. In 3 S5e had no record. In 3 there is no S5f U_u.
  - All 39 records that exceed in S5e post hoc 2 sit in changed slots.
  - Array choices: 222 of 480 changed with the 10-bit table (C 71/240, G 151/240), in 26 groups; 225 with the 8-bit table.
  - Supply node:
    - a supply-node baseline exists in 17 C and 14 G groups (S5e 17, 16);
    - a supply-node co-design exists in 9 C and 8 G groups (S5e 8, 8).
  - G with one shared table, iris (11 -> 7):
    - lost: five W15 v1 and v0.6 groups at 0.2 LSB had r_eff 0.796 in S5e. Their U at the input remap (0.3 V, k 96, INV_Sn2) fails the budget, and the new pair (U 0.2 V, k 96, INV_Sn4; M|dac_remap|0.15|8|INV_Sn4|0.84|4) has r_eff 0.821. W15 v1_b+0 0.3 loses its supply-node co-design (budget) and moves to the input remap (2.108).
    - gained: W14 nonlinear 0.2 (1.061 -> 0.753) and W15 v2_b+0.5 0.3 (0.968 -> 0.643).
- **Binding term** (`S5f_report_terms.py`, `binding_terms.json`).
  - Method: for each of the 175 chosen records, the budget value at the five stored drift factors (the lower bound of the protocol) is taken over the pairs of the scenario and decomposed at its largest point.
  - Where S5f did not evaluate the pair exactly, B lies between this value and the recorded upper bound. Where it did, R4f found the two equal.
  - Results:
    - largest value 0.9994 L (a U at the supply node), median 0.953 L; 97 records above 0.95 L;
    - e_add^2 is 0.8-11.9 % of the squared value (median 4.3 %);
    - e_rep is the largest of the three terms in 174 records. e_SL is the largest in 1, an M at the supply node bound at a = 1;
    - the largest point is a(1y) in 159 records and a = 1 in 16 (15 M at the input remap, 1 M at the supply node).
- **S5e post hoc 2 under the S5f terms** (`posthoc_consistency.json`, part A).
  - S5e post hoc 2 used 16 levels for every column and set e_add = 0 at a = 1. Its script gives as the reason that programming sits on a code of the supply-line DAC. That does not hold: D = 0.15 / 0.2 / 0.3 V are 85.25 / 113.67 / 170.5 steps of 1.8/1023 V.
  - With the S5f terms (the first 15 levels for e14 columns, e_rep and e_SL at a = 1), the same 39 of the 144 records exceed, in the same 24 groups, and no record changes side. The 24 e14 records move by at most 0.36 %.
  - With the S5f lower bound (five stored points, e_DL where S5f computed it), 44 exceed.
- Part B of `S5f_posthoc_consistency.py` was extended after its first run on the decided records. That run left 8 changed M slots without a listed reason. The extension adds the reasons that come from a changed U_u (its energy cap and search order) and from a missing U_u, and it also lists slots that exist only in S5f (none).

### Limitations
- As in the protocol and S5e.
- The array choice remains provisional: the table is counted as flip-flop cells only; the supply node's adjustable supply is counted as zero area; the drivers are not sized (S5g).
- The `changed_vs_s5e` field of `decision.json` compares the 10-bit choice with S5e. 3 choices change with the 8-bit table but not with the 10-bit one.
- The binding term is the decomposition of the lower bound (see above), not of B, where B was not evaluated.
