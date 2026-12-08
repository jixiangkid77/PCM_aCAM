# S4v protocol: cross-temperature sign-off over the whole drift range, from programming to one year

Frozen before the smoke run. Plan: `experiments/S4v_config.json`; code: `experiments/S4v_drift_range.py`. Everything else comes from:
- S4q (run `results/S4q_20261202_2158`): spaces, plan, selections, energies, Monte Carlo records; `S4q_noniso.py`: two-point values, Selector rules, jobs;
- S4t (run `results/S4t_20261207_0611`): PCM term and selections;
- S4u (run `results/S4u_20261207_1911`): Part B stars, energies and Monte Carlo records.

## Why
- S4q signed off the cross-temperature error at the drift factor of one year, a(1y) = 0.497.
- S4u Part A evaluated the final cells at a = 1, a(1 day), a(30 days) and a(1 year), only at each cell's binding corner and supply. 22 of 144 roles exceed their limit at a = 1, by up to 1.44, and meet it at a(1y):
  - all in the scenario C at 0.2 LSB, designers M and Mplus;
  - two distinct cells.
- A PCM read right after programming has a = 1. A sign-off over the lifetime therefore needs the limit at every drift factor between a(1y) and 1, at every corner, supply and temperature pair of the scenario.
- Part A checks the stored final cells over this range. Part B repeats the S4q selections of C and G with the range condition added.

## Drift range
- Grid: a_k = 1 - k (1 - a(1y)) / 50 for k = 0..50 (both ends exact), plus a(1 day) and a(30 days). The factors come from the models at 27 C of each combo, as in S4u.
- For a row, pair and column, e_range is the largest S4q pair_values over the grid. For a role, it is the largest e_range / limit over the scenario's error pairs at all 15 corner-supply combos:
  - C: (27 C -> T) for T = -40, 27, 85 C;
  - G: all nine ordered pairs.
- Each record also stores the values at a = 1, a(1y), a(1 day) and a(30 days), and the factor where the maximum lies.

## Part A (check of stored cells)
- **S4q final selections** (Monte Carlo rule) of C and G at 0.1, 0.2 and 0.3 LSB:
  - U: limit 1.10 g r*;
  - M and Mplus: limit g r*;
  - the limit is S4q's stored binding limit.
- **S4t final selections** (not model-only) of C and G at every sigma_Ea, with the S4t PCM term added at each pair: e' = sqrt(e(a)^2 + T^2). T does not depend on a.
- **S4u Part B**: U0, and M_star and U_star of every decided group. sigma_max is recomputed with e_range in place of e(a(1y)), with S4u's rule.

## Part B (selections under the range condition)
- Scenarios C and G, all S4q groups. 0.1 LSB is reported only.
- The S4q selection rule, unchanged:
  - U: family U, limit 1.10 g r*. M: family M, limit g r*, energy cap E'(U). Mplus: families M and U, limit g r*, energy cap E'(U).
  - Pool: feasible at every point of the scenario, error at a(1y) within the limit at every error pair, model clipping within the family cutoff.
  - Rows in increasing area. The first area level with a passing row is taken, and in it the row with the smallest E'.
  - Passing: stored energy within the cap, clipping rule (model cutoff, Monte Carlo in the band).
- **Added condition for every designer:** e_range <= limit at every error pair of the scenario.
- Order of checks within a level:
  1. stored energy and energy cap;
  2. clipping rule, using stored records only;
  3. range condition, evaluated where missing;
  4. new Monte Carlo, only for rows that pass the range condition.
  The selection does not depend on this order; it only avoids Monte Carlo of rows that the range condition removes.
- Energies and Monte Carlo records:
  - stored first: S4q and those S4q reuses, then S4t, then S4u, all made with the S4q jobs and seeds; where two sources hold the same record, the first is used and the pair is reported as identical or different;
  - new ones with the S4q jobs and seeds.
- Budgets: 120 new Monte Carlo cell-points and 6000 new energy rows. Groups left pending are reported.
- A run stopped by the time limit of a background process is started again on the same folder. Stored range values, energies and Monte Carlo records are reused, and run.log marks each start.

## Known before the freeze
- S4u Part A, at binding combos only:
  - 22 of 144 roles above the limit at a = 1: C at 0.2 LSB, M and Mplus, cells M dac_remap 0.3 V k2 INV_Sx2 0.42/2 and INV_S 0.42/2, 1.19-1.44;
  - every baseline and every G role within the limit;
  - the isothermal pairs are monotone in a at the four factors (1200 of 1200 columns).
- Timing: a model takes about 7 s to load; after that, a pair of a row takes about 0.05 s and each further a about 0.5 ms.
- Program check: the code was run once on the smoke settings in a scratch folder outside the repository (R1v, R2v, R3v passed). On its one group (W15, linear read, 0.2 LSB), the C co-design cell changed from INV_S 0.42/2 to INV_S 0.84/2 (M/U 0.469 -> 0.575) with stored records only; the G selection did not change; three S4q cells had no interior maximum.
- Not known: the other groups, the other cells over the 15 combos, and the S4t and S4u cells over the range.

## Checks
- **R1v**: every evaluated row reproduces, at a(1y), the stored S4q space value of every pair and column within 1e-9 relative (or 1e-12 absolute). Non-finite values must be non-finite in both.
- **R2v**: at a = 1 and T_P = T_R, every linear column is below 1e-9 LSB.
- **R3v**: the Part B selection code with the range condition switched off reproduces the S4q final selections (U, M, Mplus and status) of every C and G group, from stored records only.
- **R4v** (independent check, `experiments/S4v_independent/s4v_independent_check.py`, written from this protocol and the plan without reading `S4v_drift_range.py`), for every decided Part B selection:
  - the range error is recomputed with S4q pair_values on its own grid;
  - area, energy (stored records), model clipping and the stored Monte Carlo decision meet the conditions;
  - no row of a smaller area level, and no row of the same level with a smaller E', meets all conditions with stored records.

Decisions only if R1v, R2v and R3v pass; final only if R4v passes.

## Criteria
- **Q1v** (per scenario, S4q final roles at 0.2 and 0.3 LSB): RANGE_SIGNOFF_HOLDS_<scn> if every role has e_range / limit <= 1; otherwise RANGE_SIGNOFF_FAILS_<scn>_<n>/<N>.
- **Q2v** (C, Part B at 0.2 and 0.3 LSB): CO_DESIGN_ADVANTAGE_HOLDS_C if M/U <= 0.80 in every group; otherwise ADVANTAGE_FAILS_C_<groups:ratio>, or NO_DESIGN_C_<groups>; INCOMPLETE_C_<n> while groups are pending.
- **Q3v** (G): the same.
- **Q4v**: INTERIOR_MAX_<n>/<N>, the Part A roles whose largest range error lies strictly inside the range and exceeds the larger end value by more than 1 %.
- **Reported**:
  - 0.1 LSB and Mplus;
  - every selection that changed: old and new cells, areas, energies, ratios;
  - the S4t roles over the range, per sigma, and the S4u tolerances over the range;
  - new energies and Monte Carlo records.

## Not modelled
- Drift beyond one year; a temperature-dependent drift.
- Device pools of new cells.
- Layouts of new cells.
- Re-selection of S4t and S4u (Part A reports the effect on their cells).

## Record (after the freeze)

### Run
- Frozen 2026-12-08 at commit acc5951. Independent check at commit ca68809, written without reading `S4v_drift_range.py`.
- Before the freeze, the code was run once on the smoke settings in a scratch folder outside the repository (see Known before the freeze).
- Smoke run `results/S4v_20261208_1402_smoke`: R1v (12240 comparisons, identical), R2v and R3v pass.
- Main run `results/S4v_20261208_1431`, in two segments on the same folder:
  - Segment 1 started 14:31; R3v passed (72 groups). Part A had evaluated 10 of 15 combos when it ended at the 2-hour limit of a background process (16:31).
  - The stored files were checked to parse and the folder was copied outside the repository. Segment 2 started at 16:40 (marked in run.log) and reused the stored range values.
  - Part A finished at 17:38 (95 cells over all 15 combos).
  - Part B finished at 18:12: status decided, 50 rounds, 46 new energy rows, no new Monte Carlo, no energy conflict.
  - Decide at 18:12.

### Checks
- R1v passes: 160560 comparisons at a(1y) with the stored S4q spaces, identical.
- R2v passes: at a = 1 and T_P = T_R, at most 1.9e-14 LSB.
- R3v passes: without the range condition, the selection code reproduces the S4q selections of all 72 C and G groups.
- R4v passes (independent_check.json, 3608 s):
  - 62 decided selections and 186 designers;
  - the range recomputed on its own grid (103 points per combo) equals the stored value (relative deviation 0); at a(1y) it matches the space within 5.7e-16;
  - 2539 rows ahead examined (energy above cap 2135, Monte Carlo fail 208, range fail 156 plus 40 without stored Monte Carlo); none meets all conditions, and none is undecidable.
  - It also passed on the smoke run.

### Decisions
- Q1v: RANGE_SIGNOFF_FAILS_C_22/72 and RANGE_SIGNOFF_HOLDS_G.
- Q2v: ADVANTAGE_FAILS_C_W14|nonlinear|0.2:0.956, the group that already failed in S4q. The other 23 C groups are <= 0.80.
- Q3v: CO_DESIGN_ADVANTAGE_HOLDS_G.
- Q4v: INTERIOR_MAX_0/1252.

### Reported
- **Part A, S4q final roles** (largest e / limit over the range, at all 15 combos):
  - C at 0.2-0.3 LSB: U 0.851-0.991; M and Mplus 0.732-1.437.
  - The 22 roles above 1 (C, 0.2 LSB, M and Mplus) are those S4u found at the binding combos (1.19-1.44). The other 14 combos add none.
  - G: U 0.941-0.997, M and Mplus 0.755-0.979.
  - C at 0.1 LSB (reported): 24 of 36 roles above 1, up to 1.916 (M dac_remap 0.2 V k8 INV_Sn8 0.84/4).
  - Every maximum above the limit lies at a = 1, at sf, 1.98 V, 27 -> 85 C.
  - No role has its maximum inside the range: the sign-off over the range equals that at its two ends.
- **Part A, S4t final roles**: in C, roles above 1 are 46/108 at 0 and 0.25 meV, 22/108 at 0.5, 22/72 at 0.75, 0/72 at 1.0, 2/72 at 1.25 and 1.5 (both U), and 0/36 at 2.0. No G role is above 1.
- **Part A, S4u Part B**: at 0.2-0.3 LSB, the tolerated sigma_max of U0, M_star and U_star is the same over the range as at a(1y). At 0.1 LSB, the M_star of C W14 linear and nonlinear (0.497 meV) has no tolerance over the range.
- **Part B, selections that changed** (all C, M and Mplus; U unchanged everywhere):

| Groups | Old M (S4q) | New M | M/U old -> new | New M range / limit |
|---|---|---|---|---|
| W15 nonlinear 0.2 LSB (9) | dac_remap 0.3 V k2 INV_Sx2 0.42/2 | dac_remap 0.2 V k8 INV_Sn2 0.84/2 | 0.484 -> 0.542 | 0.910 |
| W15 linear 0.2 LSB | dac_remap 0.3 V k2 INV_S 0.42/2 | dac_remap 0.3 V k2 INV_S 0.84/2 | 0.469 -> 0.575 | 0.681 |
| W14 linear 0.2 LSB | dac_remap 0.3 V k2 INV_S 0.42/2 | dac_remap 0.2 V k2 INV_S 0.84/2 | 0.469 -> 0.575 | 0.892 |
| W15 nonlinear 0.1 LSB (9) | dac_remap 0.2 V k8 INV_Sn8 0.84/4 | dac_remap 0.15 V k8 INV_Sn4 1.68/8 | 0.389 -> 0.760 | 0.909 |
| W15 linear 0.1 LSB | dac_remap 0.2 V k8 INV_Sn8 0.84/4 | dac_remap 0.3 V k2 INV_S 1.68/4 | 0.425 -> 0.461 | 0.946 |
| W14 linear and nonlinear 0.1 LSB | dac_remap 0.2 V k2 INV_Sx4 0.84/4 | dac_remap 0.15 V k4 INV_Sx8 1.68/8 | 0.525 -> 1.245 | 0.591 |

- **M/U at 0.2-0.3 LSB**: C 0.542-0.956 (23 of 24 <= 0.80; previously 0.469-0.956); G 0.304-0.516 (24 of 24, unchanged).
- The G 0.1 LSB W15 groups have no U, as in S4q.
- **Post hoc** (`experiments/S4v_posthoc_s4r_followup.py` -> `posthoc_s4r_followup.json`): the S4r follow-up cells of G W14|nonlinear|0.2, which S4s laid out, over the range:
  - U 0.976 and M 0.835 of the limit, both at a(1y);
  - at a(1y) they reproduce the S4q spaces within 3.1e-16.

### Limitations
- As in the protocol.
- Part B starts from the S4q selections, not from the S4r follow-up of G W14|nonlinear|0.2; that follow-up is checked post hoc.
