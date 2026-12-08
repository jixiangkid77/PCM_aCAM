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
