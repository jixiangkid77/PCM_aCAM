# S5e protocol: re-selection of the final C and G groups with the post-layout delay and the array periphery in the selection

Frozen before the smoke run. Plan: `experiments/S5e_config.json`; code: `experiments/S5e_reselect.py`. Reused, read only:
- the S4v selection rules (`select_range`);
- the range values, energies and Monte Carlo records of S4q, S4t, S4u, S4v and S4w;
- the S4s layout generator and checks (as S4x);
- the S5a extraction, settings, jobs and metric definitions (with S5a amendment 1);
- the S5a main-run records;
- the E6 array sizes and look-up-table area.

## Why
- S5a: in 5 of 19 pairs the co-design is slower or costs more per search than its baseline:
  - settling up to 1.22;
  - search time up to 1.27;
  - energy up to 1.25.
- S5c: the input-remap look-up table removes the array advantage of small arrays, and in the groups where the baseline uses the supply node and the co-design the input remap, only the co-design pays for a table.
- The S4 selection sees neither. S5e puts both in the rule and repeats the C and G selections at 0.2 and 0.3 LSB.

## Rule
- **Baselines per node.** U_n is the S4v baseline search restricted to node n (input remap, supply).
- **Co-designs per baseline and node.** M_{u,n} is the S4v co-design search restricted to node n, with energy cap E'(u) and the delay condition against u.
  - The delay condition requires, at the three S5a conditions and both drift ends, every one of settling maximum, search time and energy per search to be <= u's. All three come from the extracted layout with the S5a code.
  - Within an area level the order of checks is: stored energy, cap, model clipping, range, Monte Carlo, delay. The first level with a row meeting everything gives the row with the smallest E'.
  - A search that has rejected 8 rows by delay stops (NONE_WITHIN_BUDGET).
  - A row without a layout is generated with the S4s generator; a row without a clean layout fails the delay condition.
- **Array choice** per dataset (the five E6 datasets), table bound (one shared table; one per feature column) and group:
  - cost = N A_layout + P(node), where P = copies x 51.2 k um^2 at the input remap and 0 at the supply node;
  - U* is the cheapest baseline; M* is the cheapest of the co-designs M_{U*,n};
  - r_eff = cost(M*) / cost(U*).
- Mplus is not repeated.
- **Range condition** (exact, as S4v), evaluated in a fixed order to save time:
  - Combos are ordered by how often they bind the S4v Part B selections.
  - A row is evaluated one combo at a time for its first three combos, then all remaining pairs at once.
  - A row whose evaluated pairs already exceed its limit fails, since its range error can only be larger.
- **Prefetch:** energies of up to 10 further pool rows are computed when a search waits for energies (deterministic values, so only the run time changes).
- **Budgets:** 200 new Monte Carlo cell-points, 6000 new energy rows, 800 new range rows, 220 new delay cells.
- **Segments:** the run goes in planned segments of at most 100 minutes, resumed from the stored records. Range values run in two processes (Python model evaluation); every ngspice job runs alone.

## Known before the freeze
- Program checks in a scratch folder outside the repository, on the smoke group W15|linear|0.2 (C and G).
- First dev run: with one combo at a time and a 20-row range prefetch, one range row cost about 2.8 min; a full main run would have needed about a day of range evaluation alone. The screening order above replaced it (about 20 s per screened row and combo).
- R1e passed (2 groups). R2e passed: c29 and c03 re-evaluated with the S5e code equal the S5a metrics.
- The dev run stopped at the smoke budget of 6 delay cells (one container restart during the dev runs; the stored records were reused).
  - G was decided:
    - U_remap = U|dac_remap|0.3|96, U_supply = U|supply|0.3|64;
    - M: remap/remap M|dac_remap|0.3|2|INV_Sn2 (delay ratios 0.53-0.70), supply/remap M|dac_remap|0.3|2|INV_S (0.37-0.62), supply/supply M|supply|0.2|16|INV_Sn8|1.68|4 (0.59-0.99);
    - no co-design at the supply node for the input-remap baseline.
  - C was still pending at a supply-node co-design.
- Timing:
  - layout 6-26 s;
  - delay of a new cell 160-195 s;
  - energy about 15 s per row;
  - range about 20 s per row and combo.
- Memory: about 1 GB with two range processes.

## Checks
- **R1e**: with no node restriction and no delay condition, the code reproduces the S4v Part B U and M of every C and G group at 0.2 and 0.3 LSB.
- **R2e**: the evaluation code reproduces the S5a metrics of c29 and c03 (pair p00) at every condition and drift end: settling within 3 % or 0.5 ns; t_s and energy per search within 1 %.
- **R3e**: new layouts:
  - every new layout clean, with the S4s controls R3 and R4 passing;
  - every new extracted cell equal to its drawing (1 nm);
  - for every new cell: the lower node at theta within 0.001 LSB of V_sw(R), and every case settled.
- **R4e**: independent checks:
  - (a) `experiments/S5e_independent/s5e_independent_check.py`, written from this protocol and the plan without reading `S5e_reselect.py`, recomputes from the stored tables every search result (order, conditions, delay comparison) and every array choice and r_eff;
  - (b) the S5a independent check on the S5a-format folder of the new cells.

Decisions only if R1e, R2e and R3e pass and every group is decided; final only if R4e passes.

## Criteria (per scenario, table bound and dataset)
- **Q1e**: ARRAY_ADVANTAGE_<n>/<N>, groups with r_eff <= 0.80, against the S5c count of the current selections.
- **Q2e**: CO_DESIGN_EXISTS_<n>/<N> and DELAY_SAFE_<n>/<n>.
- **Q3e**: CELL_ADVANTAGE_<n>/<N>, groups with A(M*) / A(U*) <= 0.80.
- **Reported**:
  - U_n and M_{u,n} with areas, E', margins, delay ratios, leakage weight and C_ML;
  - rows rejected by delay, with the failing quantity, and unbuildable rows;
  - choices and r_eff per dataset and bound;
  - changes against S4v/S4x;
  - new layouts, energies, Monte Carlo records and delay cells.

## Not modelled
- As S5a and S5c: periphery other than the table (common periphery is the same for U and M), the area of the adjustable supplies, an SRAM table, the periphery's delay and energy.
- Mismatch in the delay (S5d).
- The 0.1 LSB groups.

## Record (after the freeze)

### Run
- Frozen at commit a34d3ee. The independent check (a) was written at commit be8540e without reading `S5e_reselect.py` or `S4v_drift_range.py`. It was then updated from the texts of amendments 1-3, still without reading the code.
- Smoke run `results/S5e_20261209_1306_smoke` (W15|linear|0.2, C and G): R1e-R3e pass. It stopped at the smoke budget of 6 delay cells (`budget_exceeded_delay`, 1 of 2 groups decided). The independent check (a) on it agrees on the 11 decided searches (1 pending).
- Main run `results/S5e_20261209_1410`: 19 planned segments, 2026-12-09 14:10 to 2026-12-10 13:45 JST (`run.log`, `run_info_run_*.json`).
  - Segment budgets: 100 min for segment 1, 80 min for segments 2-16, 60 min from segment 17. The shorter budget keeps a round started near the end of a segment within the 2-hour limit of a background process.
  - Segment 2 was stopped by hand to apply amendment 2.
  - Segment 9 stopped on the ngspice error that led to amendment 3.
  - Segment 15 was cut short by a container restart. The stored records were intact, and segment 16 resumed from them.
  - All other segments ended at their budget. The last segment found every group decided.
- Correction (found on 2026-12-10, after the decisions): the config's segment text says the range values are computed by "Python model evaluation, no ngspice". The device curves of the model come from short ngspice DC sweeps (`law_predict.divider_sensitivity` -> `spice_iv.iv_sweep`), which ran in the two range processes. The values do not depend on this, and the stored results are unchanged.
- Amendments:
  - 1 (`S5e_amendment_1.json`, run time only): a range job is split into row chunks.
  - 2 (`S5e_amendment_2.json`, run time only): every kind of pending work of a round is done in that round, and the first-combo screening of up to 4 further rows is prefetched.
  - 3 (`S5e_amendment_3.json`): a cell whose ngspice run fails is not evaluable and fails the delay condition. This applied to two cells:
    - e053 M|supply|0.15|16|INV_Sx12|0.84|2 at ss27_m40_v162, a(1y), as the amendment records;
    - e080 M|supply|0.15|16|INV_Sx12|0.42|2, with the same ngspice message ("Timestep too small"). Its stored record holds the error text but not the failing condition.
  - The date field of amendment 3 reads 2026-12-09. It was written and committed on 2026-12-10 at 02:16:57 JST (commit d5979e5).
- New records:
  - 89 layouts, 85 clean. The 4 unclean ones are unbuildable: M|supply|0.15|16|INV_Sx12|1.68|4, M|supply|0.2|16|INV_Sx12|1.68|4, M|supply|0.2|8|INV_Sn4|0.42|1, M|supply|0.3|8|INV_Sn4|0.42|1.
  - 86 delay cells, of which 2 are not evaluable.
  - 398 energy rows, 278 range rows, 45 Monte Carlo cell-points (390 records).
  - Every budget was respected.

### Checks
- R1e passes: 48 groups reproduce the S4v Part B U and M.
- R2e passes: c29 and c03 re-evaluated equal the S5a metrics (settling deviation 1e-16 s, energy 2e-11 relative).
- R3e passes:
  - controls R3 and R4 pass on all 85 clean new layouts;
  - extraction equals the drawing (largest deviation 9e-13 nm);
  - the lower node at theta is within 5.0e-5 LSB of V_sw(R);
  - every case of every evaluable new cell settled.
- R4e (a) passes (`independent_check.json`):
  - 258 searches checked: 178 chosen, 61 none, 19 none within budget.
  - 3205 rows ahead of the outcomes, all proved failing: cap 2774, delay 224, clipping 155, range 33, unbuildable 10, not evaluable 9. None is undecidable and none meets all conditions.
  - 243 rejections with the same reasons and ratios.
  - 2520 delay values (deviation 1.9e-16); 960 values against the S5a per-cell table (3.7e-12).
  - 480 array choices and 60 labels match exactly.
  - Budget reading: the plan's level-wise reading and a row-by-row reading give the same outcome in all 258 searches. Two stored rejected lists hold a 9th rejection from the level that reached 8.
- R4e (b) passes (`s5a/independent_check.json`): the S5a independent check on the new cells e013 (U) and e000 (M). 846 values, none failed; largest settling deviation 0.14 of its tolerance.

### Decisions
- Q2e: CO_DESIGN_EXISTS_24/24 and DELAY_SAFE_24/24 for C and G at every dataset and table bound. Every chosen co-design meets the delay condition against its baseline (largest ratio of any quantity 0.46-0.99).
- Q1e (groups with r_eff <= 0.80; S5c count of the S4v/S4x selections in brackets):

| set | table copies | iris | wine | breast cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | one shared | 8/24 (0) | 8/24 (0) | 13/24 (19) | 15/24 (22) | 15/24 (22) |
| C | one per feature column | 8/24 (0) | 8/24 (0) | 8/24 (0) | 8/24 (0) | 8/24 (0) |
| G | one shared | 11/24 (9) | 16/24 (20) | 23/24 (22) | 24/24 (24) | 24/24 (24) |
| G | one per feature column | 6/24 (0) | 6/24 (0) | 6/24 (0) | 12/24 (11) | 12/24 (9) |

- Q3e (A(M*) / A(U*) <= 0.80): C 22-23/24, G 22-24/24.

### Reported
- **Records.** U_n and M_{u,n} with areas, E', margins, delay ratios and rejections are in `decision.json`. Leakage weight and C_ML per cell, condition and drift end are in `delay.json` for new cells and in the S5a records for reused cells. Array choices are in `decision.json` (`choices`).
- **Supply node.**
  - A supply-node baseline exists in 17 C and 16 G groups. There is none in the six W15 v0.6 groups, C W15 v1_b-0.5 0.2, G W15 v1_b-0.5 0.2 and G W15 v1_b+0 0.2.
  - A supply-node co-design exists in 8 C and 8 G groups, always against the supply-node baseline.
  - The other groups with a supply-node baseline have no supply-node co-design (C 9, G 8):
    - delay rejections in C 6 and G 3 (with unbuildable rows in some);
    - only an unbuildable row in G 1;
    - no row meeting the cap, clipping and range conditions in C 3 and G 4.
- **Small arrays** (iris and wine, one shared table):
  - U* is at the supply node in C 15-17 and G 14-16 groups.
  - Where M* is at the supply node (8 C and 8 G groups), U* is too, so r_eff = r_cell.
    - C: 0.629-0.798.
    - G: 0.601-1.008. Six of the 8 are <= 0.80; the exceptions are W15 linear 0.2 (1.008) and W15 v2_b+0.5 0.3 (0.968).
  - Elsewhere M* is at the input remap.
    - Against a supply-node U*, r_eff is 1.692-6.049 (C iris), 0.823-2.235 (C wine), 1.061-4.323 (G iris) and 0.805-1.580 (G wine).
    - Against an input-remap U*, r_eff is 0.608-1.035.
  - Against S5c: C 0 -> 8 groups <= 0.80 (8 gained, none lost); G iris 9 -> 11 (6 gained, 4 lost); G wine 20 -> 16 (1 gained, 5 lost).
- **Large arrays** (synthetic and digits, one shared table):
  - U* is at the input remap in C 17 and G 18-19 groups; M* is at the input remap in all 24.
  - r_eff: C 0.631-1.066; G 0.385-0.688.
  - C: 22 -> 15 groups <= 0.80 for both datasets, 7 lost and none gained.
    - C W15 v1 and v0.6 at 0.3 LSB (6 groups, in breast cancer too): the delay condition rejected the first three input-remap co-design rows (largest ratios 1.049, 1.011 and 1.017). The chosen M|dac_remap|0.2|8|INV_Sn4|0.42|2 has r_cell 0.798. Digits r_eff: 0.805, against 0.720 in S5c.
    - C W14 nonlinear 0.3: M|dac_remap|0.2|2|INV_S|0.84|1 was rejected (settling 1.219). The chosen M|dac_remap|0.2|2|INV_S|0.42|2 has digits r_eff 0.809, against 0.773 in S5c.
  - C W15 linear and v2 at 0.3 LSB: U* is at the supply node, and M* is M|dac_remap|0.3|2|INV_S|0.42|2 (r_cell 0.594). Digits r_eff: 0.631, against 0.720 in S5c.
  - G: 24/24, as in S5c.
- **Breast cancer** (one shared table): C 19 -> 13 (the six C W15 v1/v0.6 0.3 groups lost); G 22 -> 23 (W15 linear 0.3 gained).
- **One table per feature column:**
  - r_eff <= 0.80 where U* and M* are both at the supply node: C 8 groups at every dataset (0.629-0.798); G 6 of 8.
  - G synthetic and digits: also 6 groups with an input-remap M* (0.705-0.730).
  - All other choices are above 0.80: C 0.873-21.7, G 0.811-15.6.
- **Delay rejections:** 224 records, 101 distinct baseline/co-design pairs.
  - 177 records are in supply-node searches and 47 in input-remap searches.
  - Above the baseline: settling in 222 records, search time in 186, energy in 163 (all three in 161).
  - The largest failing ratio is at ff27_85_v198 in 194 records, at ss27_m40_v162 in 23, and at tt27 in 7.
  - 222 of the 224 settle more slowly than the baseline at ff27_85_v198.
- **Unbuildable and not evaluable:** 10 rejection records come from the 4 unbuildable layouts, and 9 from the 2 cells that are not evaluable.
- **Changes against S4v/S4x** (groups whose (U*, M*) differs from the S5c pair; iris, wine, breast cancer, synthetic, digits):
  - C shared: 18, 17, 13, 13, 13.
  - C per feature column: 18 each.
  - G shared: 17, 16, 14, 11, 11.
  - G per feature column: 17, 17, 17, 16, 17.

### Post hoc (after the decisions; not part of the plan)
- **Periphery of the supply node** (`S5e_posthoc_supply_periphery.py`, `posthoc_supply_periphery.json`).
  - The plan counts the supply node's adjustable supplies as zero area. Here every supply-node design is charged P_s per array, the same for both table bounds, and the array choice is otherwise repeated unchanged. Step 0 repeats the 480 stored choices exactly.
  - Groups with r_eff <= 0.80 (C | G; iris, wine, breast cancer, synthetic, digits):

| P_s (um^2) | C shared | C per column | G shared | G per column |
|---|---|---|---|---|
| 0 | 8, 8, 13, 15, 15 | 8, 8, 8, 8, 8 | 11, 16, 23, 24, 24 | 6, 6, 6, 12, 12 |
| 1 000 | 4, 4, 13, 15, 15 | 4, 4, 8, 8, 8 | 10, 17, 23, 24, 24 | 5, 6, 6, 12, 12 |
| 5 000 | 3, 4, 9, 15, 15 | 3, 4, 4, 8, 8 | 10, 17, 23, 24, 24 | 5, 5, 6, 12, 12 |
| 20 000 | 0, 3, 13, 15, 15 | 0, 3, 4, 4, 4 | 7, 19, 24, 24, 24 | 1, 5, 5, 12, 12 |
| 51 249 (one table) | 0, 0, 11, 11, 11 | 0, 3, 3, 4, 4 | 9, 24, 24, 24, 24 | 0, 5, 5, 11, 12 |

  - The full grid (0-100 000 um^2) is in the JSON file. The counts do not fall monotonically, for two reasons:
    - A larger P_s can move U* to the input remap, and M* is then chosen among the co-designs against that baseline.
    - A supply-node baseline with an input-remap co-design gains from P_s.
  - Pairs with U* and M* both at the supply node, one shared table: P_s at which the pair itself reaches 0.80, P* = 5 N (0.8 A_U - A_M).
    - C iris: 152 (4 pairs with r_cell 0.798), 2 680, 16 157-19 331.
    - C wine: 564 (4), 9 933, 59 872-71 635.
    - G iris: 964-23 576.
    - G wine: 3 572-87 365.
  - The small-array result of C in Q1e (8/24) rests on the zero-area supply node:
    - half of it is lost at 1 000 um^2 per array (iris: 500);
    - all of it is lost at 20 000 um^2 (iris) and 40 000 um^2 (wine).
  - C at 51 249 um^2 and above: the larger datasets fall to 10-11 groups. In C W15 linear and v2 at 0.3 LSB, U* moves to the input remap, and the co-design against it has r_eff 0.805 (digits), 0.816 (synthetic) and 0.840 (breast cancer).
  - G loses mainly on iris: 6-11 groups with one shared table, and none from 30 000 um^2 with one table per feature column.

- **The chosen cells against the S1 compensation budget** (`S5e_posthoc_compensation_budget.py`, `posthoc_compensation_budget.json`).
  - S1 defined three errors of the compensation itself: the replica estimate, the data-line DAC and, at the supply node only, the supply-line DAC. Its rule is e_cell <= g sqrt(L^2 - e_add^2).
  - The S4q, S4v and S5e sign-offs use e_cell only. S4q lists the reference circuits as not modelled ("ideal tracking of the nominal devices"), but none of the three lists names the replica estimate or the DACs.
  - Applied here: the S1 rule with the S1 reference setting (1024 replicas, e_rep(1 y) = 0.0459 LSB; supply-line DAC 10 bits full scale 1.8 V, e_SL 0.0152 / 0.0228 / 0.0304 LSB for D = 0.3 / 0.2 / 0.15 V at a(1y)) and e_DL = 0, to the 144 cell records used by the array choice. It is evaluated at a(1y) and at the drift factor of the range maximum (1 or a(1y)), so the count is a lower bound.
  - Results:
    - 39 of the 144 records exceed (U input remap 10 of 36, U supply 15 of 33, M input remap 8 of 59, M supply 6 of 16).
    - With e_SL alone, 8 exceed.
    - 24 of the 48 groups have at least one exceeding record.
  - The S5e selections therefore do not meet their targets under the S1 budget. Tightest case: C W15 v2_b-0.5 0.3 LSB, U|supply|0.3|24|INV_Sn4|2.0576|0.7348, 0.9997 of its limit without the budget, at least 1.011 with it.
  - Later check (S5f, `results/S5f_20261210_1835/posthoc_consistency.json`, part A):
    - This post hoc used 16 levels for every column and set e_add = 0 at a = 1. Its script assumes that programming sits on a code of the supply-line DAC, which does not hold: D = 0.15 / 0.2 / 0.3 V are 85.25 / 113.67 / 170.5 steps of 1.8/1023 V.
    - With the first 15 levels for the e14 columns, and with e_rep and e_SL at a = 1, the counts above are unchanged: 39 of 144, 24 groups, and no record changes side. The e14 records move by at most 0.36 %.

### Limitations
- As in the protocol.
- The supply node's adjustable supplies are counted as zero area. This favours supply-node choices, above all for small arrays.
- The table is counted as E6's flip-flop area (2^8 entries x b_DL bits of sky130_fd_sc_hd__dfxtp_1, 20.0192 um^2 each: cells only, without write decoder, read multiplexer or routing). It is neither an upper nor a lower bound of a laid-out table (corrected after the decisions; an earlier line of this Record called it an upper bound).
- The delay condition uses the nominal cell (no mismatch).
- One group per scenario and target in the paper's sense; the 0.1 LSB groups are not repeated.

### Later note (2026-12-11)
- "Why" says that the co-design is slower or costs more per search in 5 of 19 S5a pairs. The S5a records give 6: p00, p04, p05, p08, p11 and p12 (5 is the count for the search time alone).
- The array counts of Q1e use one table area (51 249 um^2) and no area at the supply node. They are not points of the S5g box; S5h classifies the decisions over it.
- The selections of this step do not meet the S1 compensation budget (post hoc 2); S5f replaces them.
