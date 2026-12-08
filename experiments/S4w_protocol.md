# S4w protocol: the S4t selections with the PCM activation-energy spread, signed off over the whole drift range

Frozen before the smoke run. Plan: `experiments/S4w_config.json`; code: `experiments/S4w_pcm_range.py`. Everything else comes from:
- S4q (run `results/S4q_20261202_2158`): spaces, plan, Selector rules, jobs;
- S4t (run `results/S4t_20261207_0611`): PCM term (`PCMSpaces`), sigma grid, criteria, selections;
- S4v (run `results/S4v_20261208_1431`): range values (`range.json`, read only), range job and grid, and the selection with the range condition (`select_range`);
- energies and Monte Carlo records of S4q (and those S4q reuses), S4t, S4u and S4v, all made with the S4q jobs and seeds.

## Why
- S4v found that the S4q cross-temperature sign-off at a(1y) misses errors at a = 1, right after programming, and repeated the S4q selections with the range condition.
- S4v Part A also evaluated the S4t selections over the range. In C, the roles above their limit are:
  - 46 of 108 at 0 and 0.25 meV;
  - 22 of 108 at 0.5 meV;
  - 22 of 72 at 0.75 meV;
  - 2 baseline roles at 1.25 and 1.5 meV.
- No G role exceeds its limit.
- S4w repeats the S4t selections with the same range condition.

## Selection
- Scenarios C and G; all S4q groups (0.1, 0.2, 0.3 LSB); sigma_Ea = 0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0 and 15 meV, in increasing order, with one shared store.
- The S4t selection is unchanged: the S4q Selector on e' = sqrt(e^2 + T^2), Monte Carlo rule.
- The S4v range condition, with the PCM term: sqrt(e_range^2 + T^2) <= limit at every error pair of the scenario.
  - e_range is the S4v range error of the S4q column.
  - T is the S4t PCM term of the pair; it does not depend on a.
- The order of checks within an area level is that of S4v: stored records first, the range condition before any new Monte Carlo.
- Range values come from the S4v run. Rows not evaluated there are evaluated with the S4v range job and stored in this run's `range.json`.
- Budgets: 120 new Monte Carlo cell-points and 6000 new energy rows. A sigma that would exceed a budget stops; its pending groups are reported and larger sigma values are not run.
- The S4t model-only selections and the S4t post hoc analysis are not repeated.
- A run stopped by the time limit of a background process is started again on the same folder. Stored range values, energies and Monte Carlo records are reused, and run.log marks each start.

## Known before the freeze
- S4v (decided) at sigma 0:
  - the range condition changes 12 C groups at 0.2 LSB and 12 C groups at 0.1 LSB;
  - it keeps 23 of 24 C groups (0.54-0.96) and 24 of 24 G groups (0.30-0.52) at M/U <= 0.80;
  - no new Monte Carlo was needed.
- S4v Part A over the S4t selections, as listed under Why.
- Program check: the code was run once on the smoke settings in a scratch folder outside the repository. R1w and R2w passed; on the smoke groups at 0.75 meV, C W15 linear 0.2 LSB changed from INV_S 0.42/2 to INV_S 0.84/2 (M/U 0.399 -> 0.489); the other three selections did not change.
- S4u Part B at 0.2 and 0.3 LSB: the tolerances of U0, M_star and U_star are the same over the range as at a(1y). At 0.1 LSB, two M_star cells have no tolerance over the range.

## Checks
- **R1w**: the selection code with the range condition switched off reproduces the S4t selections (Monte Carlo rule: status, U, M, Mplus) of every C and G group at every sigma that S4t decided, from stored records only.
- **R2w**: sigma 0 reproduces the S4v Part B selections (status, U, M, Mplus) of every C and G group.
- **R3w** (independent check, `experiments/S4w_independent/s4w_independent_check.py`, written from this protocol and the plan without reading `S4w_pcm_range.py` or `S4v_drift_range.py`), for every decided selection at every sigma:
  - the range error is recomputed with S4q pair_values on its own grid, and the PCM term from the S4t formula; together they meet the limit;
  - area, energy, clipping and the stored Monte Carlo decision meet the conditions;
  - no row of a smaller area level, and no row of the same level with a smaller E', meets all conditions with stored records.

Decisions only if R1w and R2w pass; final only if R3w passes.

## Criteria (0.2 and 0.3 LSB, as S4t)
- **Q1w** (per scenario): DESIGNS_EXIST_UP_TO_<sigma>_<scn>, the largest grid value at which every group has a U and an M; NO_DESIGN_AT_0_<scn> if sigma 0 fails.
- **Q2w** (per scenario): ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_<scn> if, at every sigma up to the Q1w value, every group with U and M has M/U <= 0.80, except groups above 0.80 at sigma 0; otherwise ADVANTAGE_FAILS_<scn>_<sigma:group:ratio,...>.
- **Q3w**: at 15 meV, NO_DESIGN_AT_LITERATURE_SPREAD_<scn>, or the groups with a design.
- **Q4w**: AREA_ADVANTAGE_AT_0.75_<n>/<N>, the groups of C and G with M/U <= 0.80 at 0.75 meV.
- **Reported**:
  - per sigma and group: the U, M and Mplus rows, areas and ratios, and the S4t selection they replace;
  - the largest sigma with U and M per group (0.1-0.3 LSB);
  - new energies and Monte Carlo records.

## Not modelled
As S4t and S4v.
