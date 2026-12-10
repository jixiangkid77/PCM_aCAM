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
