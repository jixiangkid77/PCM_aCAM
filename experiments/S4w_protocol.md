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

## Record (after the freeze)

### Run
- Frozen 2026-12-08 at commit 75f9efb; independent check at commit c79c4df, written without reading `S4w_pcm_range.py` or `S4v_drift_range.py`.
- Before the freeze, the code was run once on the smoke settings in a scratch folder outside the repository (see Known before the freeze).
- Smoke run `results/S4w_20261208_1921_smoke`: R1w and R2w pass. Its selections are identical to the scratch run.
- Main run `results/S4w_20261208_1921`, in one segment (19:21-20:08 JST, 2 workers):
  - all ten sigma values decided;
  - range values of rows not in S4v evaluated and stored in range.json;
  - 1 new energy row, no new Monte Carlo, no energy conflict.

### Checks
- R1w passes: without the range condition, 362 S4t selections at all ten sigma values are reproduced.
- R2w passes: sigma 0 reproduces the 72 S4v Part B selections.
- R3w passes (independent_check.json, 6237 s):
  - 362 selections and 1066 designers;
  - the range with the PCM term recomputed on its own grid equals the stored value within 2.3e-16;
  - 11880 PCM terms equal PCMSpaces.term within 2.6e-16;
  - 9628 rows ahead examined, none meets all conditions, none undecidable.
  - It also passed on the smoke run.

### Decisions
- Q1w: DESIGNS_EXIST_UP_TO_1.5_C and DESIGNS_EXIST_UP_TO_0.75_G (as S4t).
- Q2w: ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_C and _G (as S4t).
- Q3w: NO_DESIGN_AT_LITERATURE_SPREAD_C and _G (as S4t).
- Q4w: AREA_ADVANTAGE_AT_0.75_48/48 (as S4t).

### Reported
- M/U at 0.2-0.3 LSB, against S4t (Monte Carlo rule; groups with U and M):

| sigma (meV) | C (S4w) | C (S4t) | G (S4w = S4t) |
|---|---|---|---|
| 0 | 0.542-0.956 (24, 23 <= 0.80) | 0.469-0.956 | 0.304-0.516 (24) |
| 0.25 | 0.542-0.956 (24, 23) | 0.453-0.956 | 0.339-0.516 (24) |
| 0.5 | 0.538-0.944 (24, 23) | 0.439-0.944 | 0.321-0.552 (24) |
| 0.75 | 0.489-0.705 (24, 24) | 0.399-0.705 | 0.345-0.524 (24) |
| 1.0 | 0.542-0.692 (24, 24) | same | 0.386-0.813 (14, 12) |
| 1.25 | 0.542-0.694 (24, 24) | 0.542-0.846 | 0.331-0.497 (12) |
| 1.5 | 0.672-0.767 (24, 24) | 0.692-0.846 | 0.456-1.191 (12, 2) |
| 2.0 | 0.623-0.697 (12, 12) | same | none |
| 3.0, 15 | none | none | none |

- **Changed selections:**
  - Up to 0.75 meV, the M of the 11 C groups at 0.2 LSB that S4v changed (the nine W15 nonlinear groups, W15 linear and W14 linear).
  - At 1.25 and 1.5 meV, C W14 linear and nonlinear at 0.2 LSB: the S4t U (dac_remap 0.15 V k40 INV_Sn2) exceeds its limit at a = 1 and is replaced:
    - 1.25 meV: U dac_remap 0.2 V k40 INV_Sn4, M dac_remap 0.2 V k2 INV_Sx2 0.84/2, M/U 0.846 -> 0.599;
    - 1.5 meV: U dac_remap 0.3 V k48 INV_S, M dac_remap 0.2 V k2 INV_Sn2 0.84/4, M/U 0.846 -> 0.672.
  - No G selection changed.
- The largest sigma with U and M per group (0.1-0.3 LSB) is the same as in S4t for every group.

### Limitations
- As in the protocol.
- The S4t post hoc analysis is not repeated. Over the drift range, S4v Part A found the decided S4u stars (U0, M_star, U_star) unchanged at 0.2-0.3 LSB; the post hoc below covers the 28 pending groups.

### Post hoc (after the decisions)
- `experiments/S4w_posthoc_s4u_bounds.py` -> `posthoc_s4u_bounds.json`.
- For the 28 groups at 0.2-0.3 LSB that S4u Part B left pending, it recomputes over the drift range the tolerated sigma_max of the S4t-selected co-design cell (the S4u lower bound) and of U_star.
- It uses the stored range values of S4v and S4w; every row had them.
- The values are the same as at a(1y). The co-design cell tolerates 1.17-5.61 times U_star's spread in all 28 groups, as in S4u.
