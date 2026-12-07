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
