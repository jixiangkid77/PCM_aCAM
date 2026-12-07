# S4u protocol: share of the cross-temperature error caused by the PCM drift compensation, and the tolerated PCM activation-energy spread within the baseline's area

Frozen before the smoke run. Plan: `experiments/S4u_config.json`; code: `experiments/S4u_drift_tolerance.py`. Everything else comes from S4q (run `results/S4q_20261202_2158`: spaces, plan, selections, energies, Monte Carlo records; `S4q_noniso.py`: two-point values, clipping rule, jobs) and S4t (PCM term).

## Why
**Part A.** Threshold verify absorbs transistor mismatch at its operating point in any verify-programmed analog CAM, whatever the device. Two things move the operating point after verify:
- a change between programming and read temperature, which every device sees;
- a global drift compensation (factor a), which only a drifting device such as PCM needs. It acts at one temperature as well.

At one temperature and a = 1 the re-exposed error is zero by construction (S4q models). Across temperatures it is not. Part A measures how much of the cross-temperature error of the final cells the drift compensation causes. It evaluates the same cells with a = 1 (no drift, no compensation), a after 1 day, 30 days and 1 year.

**Part B.** S4t (post hoc) found that within the baseline's area a co-design cell tolerates a larger PCM activation-energy spread in 38 of 48 groups, choosing only among cells S4t had selected. Part B decides it over all candidate rows. It compares against the best baseline row of the same area and energy, not only against the baseline of record, and uses the S4q clipping rule.

## Part A
- Cells: every distinct U, M and Mplus row of the S4q final selections of C and G at 0.2 and 0.3 LSB (Monte Carlo rule).
- For each cell, at the corner and supply of its binding pair in S4q: all nine (T_P, T_R) pairs of -40, 27 and 85 C. S4q pair_values is evaluated at a = 1, a(1 day), a(30 days) and a(1 year), from the same models.
- For each role (scenario, group, designer): the largest e / limit over the role's pairs at that combo (C: programmed at 27 C; G: all nine), per drift factor.

## Part B
- Groups: the S4q groups of C and G with a U and an M at sigma 0 (0.1-0.3 LSB). U0 is the S4q final baseline, with area A_U0 and worst-case energy E_U0.
- Tolerance of a row: sigma_max = min over the scenario's error pairs of sqrt(limit^2 - e^2) / t, where t is the PCM term per meV of S4t. Pairs with t = 0 require e <= limit, and sigma_max = 0 if e >= limit at a pair with t > 0.
- M*: family M, limit g r*, area <= A_U0, model clipping <= the M cutoff, feasible. Rows are taken in decreasing sigma_max (ties: smaller area, then key); M* is the first row with E' <= E_U0 that passes the S4q clipping rule.
- U*: the same for family U, at the limit 1.10 g r* and the U cutoff.
- Energies and Monte Carlo records: stored records first, new ones with the S4q jobs and seeds. Budgets: 60 new Monte Carlo cell-points and 6000 new energy rows; groups left pending are reported.

## Known before the freeze
- The S4t post hoc result.
- One test of pair_values (M remap D 0.15 V k4 INV_Sn2 0.84/4, tt, 27 -> 85 C): e15 0.1117 at a(1 year) = 0.497, 0.0597 at a = 1; zero to 7e-15 at a = 1 and P = R.

## Checks
- **R1u**: Part A at a(1 year) reproduces the stored S4q space values of every pair and column within 1e-9 relative (or 1e-12 absolute).
- **R2u**: at a = 1 and T_P = T_R every linear column is zero (below 1e-9 LSB).
- **R3u** (independent check, `experiments/S4u_independent/s4u_independent_check.py`, from this protocol without reading `S4u_drift_tolerance.py`):
  - sigma_max of M* and U* recomputed from the raw S4q space files;
  - M* and U* meet the area, energy (stored records) and model-clipping conditions;
  - no row with a larger sigma_max under the same conditions has a model clipping below the band or a stored passing Monte Carlo decision.

Decisions only if R1u and R2u pass; final only if R3u passes.

## Criteria (0.2 and 0.3 LSB)
- **Q1u** (per scenario): ratio e(a = 1) / e(a(1 year)) of the largest e / limit at the binding combo. DRIFT_MAJOR if the median is <= 0.6, DRIFT_MINOR if >= 0.9, otherwise DRIFT_PARTIAL; median and range reported.
- **Q2u** (per scenario): ROLES_WITHIN_LIMIT_WITHOUT_DRIFT_<n>/<N>, the roles whose largest e / limit at a = 1 is at most 0.5.
- **Q3u** (per scenario): TOLERANCE_ADVANTAGE if sigma_max(M*) > sigma_max(U*) in at least 75 % of the decided groups, otherwise TOLERANCE_MIXED; ratios and areas reported.
- **Reported**: 0.1 LSB groups; U0's own sigma_max; the 1 day and 30 day values.

## Not modelled
- A non-drifting device's own non-idealities (relaxation, read noise, its own temperature dependence).
- Re-selection without drift: Part A evaluates the cells selected with drift.
- Device pools.

## Record (after the freeze)

### Run
- Frozen 2026-12-07 19:10 JST: config 5ef8e8b8, S4u_drift_tolerance.py 3a8b2d93, protocol b6baa662. All run_info files of the smoke and main runs carry the same 81 hashes.
- Before the freeze, the code was run once on the smoke settings in a scratch folder outside the repository.
- Smoke run results/S4u_20261207_1910_smoke: R1u and R2u passed. Part B stopped at the smoke Monte Carlo budget of 0 as expected.
- Main run results/S4u_20261207_1911, in four segments on the same folder. Each of the first three ended at the 2-hour limit of a background process; run.log marks each restart. Before each restart, the stored files were checked to parse and the folder was copied outside the repository.
  - Segment 1 started 19:11:42 and finished Part A (25 cells, about 15 s each) by 19:22.
  - Segments 2-4 started at 21:48:18, 23:48:26 and 01:48:35 and reused the stored Part A, energies and Monte Carlo records.
  - Part B stopped at 02:46:11 with status budget_exceeded: the next round would have needed 61 new cell-points. In total, 63 new energy rows and 496 new Monte Carlo records at 60 cell-points; no energy conflict.
  - Decide at 02:46:13.

### Checks
- R1u passes: 2700 comparisons of Part A at a(1 year) with the stored S4q spaces, identical.
- R2u passes: at a = 1 and T_P = T_R, at most 1.6e-14 LSB.
- R3u passes (independent check; independent_check.json):
  - sigma_max, area, energy and clipping of every decided M* and U* match the recomputation;
  - every star meets its conditions;
  - no row with a larger sigma_max under the same conditions would pass;
  - pending stars are counted and skipped.
  - On the smoke run it also passed, and it caught planted errors in a copy (13 failures).

### Decisions
- Q1u: DRIFT_PARTIAL_C (median e(a = 1)/e(a(1 year)) 0.659, range 0.472-1.663) and DRIFT_PARTIAL_G (0.673, 0.632-0.966).
- Q2u: ROLES_WITHIN_LIMIT_WITHOUT_DRIFT_C_24/72 and _G_0/72.
- Q3u: TOLERANCE_ADVANTAGE_C (14/14 decided groups) and TOLERANCE_ADVANTAGE_G (6/6).

### Reported
- **Part A**, largest e / limit at the binding combo over the 72 roles of each scenario:

| | a = 1 | 1 day | 30 days | 1 year |
|---|---|---|---|---|
| C | 0.36-1.44 | 0.55-0.91 | 0.64-0.96 | 0.73-0.99 |
| G | 0.57-0.95 | 0.64-0.96 | 0.67-0.97 | 0.75-1.00 |

  - The isothermal pairs alone at 1 year give 0.27-0.83, against zero at a = 1.
  - Some co-design cells programmed at 27 C have a larger error without drift (up to 1.44 of the limit): their sizes were chosen at the drifted operating point aI, where the current change partly offsets the temperature change. A design for a non-drifting device needs its own selection with a = 1.
- **Part B**:
  - U* is U0 in every decided group: no baseline row of at most U0's area and energy tolerates more.
  - M* tolerates the larger spread in every decided group:
    - C: 1.02-3.13 times at 0.2-0.3 LSB (W15 at 0.3 LSB 1.02: 2.40 against 2.37 meV, with a row S4t had not selected) and 2.40-4.60 at 0.1 LSB;
    - G: 2.37-7.85 times at 0.2-0.3 LSB and 1.79-2.14 at 0.1 LSB.
  - Area of M*: 0.61-1.00 of U0.
  - At 15 meV (as S4t post hoc, around 27 C, cold side, lower bounds):
    - 0.2 LSB: co-design 7.3-9.2 K, baseline 0.9-3.1 K;
    - 0.3 LSB: co-design 11.5-13.6 K, baseline 2.8-13.0 K.
  - Pending: 28 of the 48 groups at 0.2-0.3 LSB (C W15 at 0.2 LSB; G W15 nonlinear reads), M* left pending by the Monte Carlo budget. For each of them, a co-design cell that S4t selected with the clipping rule (post hoc, S4t) already tolerates 1.17-5.61 times U*'s spread; this is a lower bound for M*.

### Limitations
- As in the protocol.
- Part B decided 20 of the 48 groups at 0.2-0.3 LSB; the other 28 rest on the S4t post hoc lower bound.
