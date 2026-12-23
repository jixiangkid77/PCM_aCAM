# S4q protocol: co-design and sign-off with programming and read at different temperatures

Frozen before the smoke run. The plan is `experiments/S4q_config.json`; the code is `experiments/S4q_noniso.py` with the laws in `experiments/S4q_law.py`. The cost model, spaces, guards, nonlinear reads and energies are those of S4j and S4m (same code); the Monte Carlo clipping procedure is that of S4mc; the selection rules are those of S4md / S4me / S4o; the pools and the two-pool cell evaluation are those of S4n and S4p.

## Why
S4p showed that the isothermal 25-point selections exceed their limits in 17 of 36 cases when they are programmed at 27 C and read at -40 C or 85 C, even with references that track the nominal devices; programmed at the read temperature, all of them meet their limits.

All selections so far assume that programming and read happen at the same point. A cell is programmed once and read over the operating range, so the sign-off has to cover the temperature between programming and read. Whether the co-design keeps its area advantage under such a sign-off is not known.

## What is done
**Two-point laws.** The first-order laws are extended to threshold verify at a point P and read at a point R after one year of uniform drift, with references that track the nominal devices at R (`S4q_law.py`). The same instance (mismatch draws) is assumed at both points:
- the divider deviation and the switching-point deviation are linear in the same PDK parameters at P and at R;
- the remap error is (G/dG)[eps_R(aI) - eps_P(I) - (delta_R - delta_P)/D];
- the supply-node error keeps the isothermal form in delta with delta_P at programming and delta_R at read, plus the change of the divider deviation between P and R;
- the nonlinear reads use the pcm_iv form with rho(delta_P, delta_R);
- the upper branch adds its nominal two-point residual (the map follows the lower divider, the upper divider sits at V_Y*) as a mean.

At P = R every term reduces to the isothermal model.

**Grid.** 5 corners (tt, ss, ff, sf, fs) x 3 temperatures (-40, 27, 85 C) x 3 supplies (1.62, 1.8, 1.98 V) = 45 points. The supply is static per chip: programming and read share the corner and the supply. The 25 S4j points are a subset.

**Space.** For every row of the S4j spaces, at every point:
- the isothermal S4j columns (area, static energy, e_cell, c15, the nine nonlinear e_cell);
- the S4m W14 columns (e14, c14, e14_nl).

For every ordered pair of different temperatures of each corner and supply (6 per combo), the same error columns from the two-point laws.

Rows that miss every group at the combo's 27 C point are not evaluated at its other temperatures. Such a row has its smallest error column above 1.10 x 0.3 LSB x guard, both top-level clippings above its family's cutoff, or is infeasible. This pruning is applied only where the combo's 27 C point is an S4j point. Every scenario contains the 27 C points, so no selection is affected.

**Scenarios** (decided):
- **I45**: programming and read at the same point; errors and clipping at all 45 points.
- **C**: programming at 27 C at the chip's corner and supply, read at -40, 27 and 85 C. Errors at the pairs 27 -> T; clipping at the 27 C points only.
- **G**: programming and read at any of the three temperatures. Errors at all nine ordered pairs per corner and supply; clipping at all 45 points.

A row is usable only if it is feasible at every point. The energy is the worst-case E' over the 45 points.

**Check scenario I25** (not decided): I45 restricted to the 25 S4j points. It must reproduce S4o.

**Groups and designers.** The 36 groups of S4o:
- W14: linear and nonlinear (V0 1 V, beta 0);
- W15: linear and the nine nonlinear grid points;
- 0.1, 0.2 and 0.3 LSB each.

Designers:
- U: U rows, limit 1.10 r guard;
- M: M rows, limit r guard, energy cap E'(M) <= E'(U);
- Mplus: M and U rows under the M rules (reported).

Smallest area, ties by the lowest worst-case E'; no area cap. The error of a row is the maximum over the scenario's error entries of the group's column.

**Clipping sign-off.** As S4md / S4me / S4o, at the scenario's programming points:
- fail above the family's cutoff (U 8 %, M 6 %);
- Monte Carlo where the model lies in the band (U above 5 %, M above 4 %): 2000 instances per branch and 6000 more where the Wilson interval contains 5 %; the larger branch decides;
- records of S4mc, S4md, S4me and S4o are reused for the same hardware and point.

**Validation of the laws.**
- Retrospective: the model against the S4p tracked system values for the eight S4p cell-nodes at their S4p pairs (27 -> -40 / 85 C at tt, sf, ff, 1.8 V) and at 27 C, per branch.
- Prospective: the confirmation below.

**Confirmation.** For every U, M and Mplus selection of the linear groups at 0.2 and 0.3 LSB in C and G:
- pools of 2000 instances (S4n builder, the same instances at every point) at the pair where the model error over limit is largest over the cell's roles;
- the S4p two-pool cell evaluation with tracked references;
- e_sys per encoding with 2000 bootstrap replicates;
- model against system per branch.

At most 40 pools.

## Checks (gate)
- **R1q**: the isothermal W15 values at the 25 S4j points equal the S4j spaces (relative difference <= 1e-12), with the same sets of feasible rows (rows pruned at the 27 C point excluded).
- **R2q**: the two-point laws at P = R equal the isothermal per-level model for every row at every combo's 27 C point (linear and nonlinear reads, both branches), relative difference <= 1e-12.
- **R3q**: on I25 the selection code reproduces S4o: the model_only selections with the model clipping, and the S4o selections with the Monte Carlo sign-off (U, M, Mplus of all 36 groups).
- **R4q**: stored worst-case energies agree where two earlier runs give the same row and point.

The decisions are made only if R1q-R4q pass.

## Criteria
- **Q1a**: NONISO_MODEL_HOLDS_ON_S4P if every cross-pair comparison of the retrospective validation lies within max(15 % of the system value, 0.02 LSB); otherwise NONISO_MODEL_FAILS_<n>_OF_<m>.
- **Q1b**: NONISO_MODEL_HOLDS_PROSPECTIVE if every branch of every confirmed role is within the same tolerance; otherwise NONISO_MODEL_FAILS_PROSPECTIVE_<n>_OF_<m>.
- **Q2 (C)**: CO_DESIGN_ADVANTAGE_HOLDS_C if M/U <= 0.80 in every 0.2 and 0.3 LSB group (both encodings, all reads). Otherwise ADVANTAGE_FAILS_C_<groups:ratio>, or NO_DESIGN_C_<groups> where a group has no U or no M.
- **Q3 (G)**: the same for G.
- **Q4**: FINAL_CELLS_HOLD_IN_SYSTEM if every confirmed role meets its limit at its pair in the system (point estimate); otherwise FINAL_CELLS_EXCEED_<list>.
- **Reported**:
  - the I45 selections and their difference to the 25-point selections;
  - 0.1 LSB in every scenario, and Mplus;
  - the area cost of C and G against I45;
  - binding pairs and points, model clipping and Monte Carlo per selection;
  - the confirmation in full.

## Known before the freeze
- **S4p.** Its results and both reviews, including review A's decomposition (the change of the divider curve carries the excess).
- **Development checks of the laws.**
  - At P = R they equal the isothermal per-level model within 4.4e-16 (six rows at tt27).
  - Against fresh 400-instance pools of three cells not used by S4p, the model / pool ratios of the encoded rms (lower / upper branch) were:
    - M supply D0.2 k4 INV_Sn2 0.84/2, tt 27 -> -40 C: 1.069 / 1.028;
    - U remap D0.2 k12 INV_S, sf 27 -> 85 C: 1.109 / 1.022;
    - M remap D0.3 k8 INV_Sn2 0.84/4, ff 27 -> -40 C: 1.017 / 0.998.
  - The excess of the U remap lower branch comes mostly from the top two levels, where the pool excludes clipped instances.
- **Program check.** All phases ran on 16 rows of the largest devices at tt, 1.8 V in a scratch folder outside results/: space, loading, selection loop with energies, confirmation plan, two 20-instance pools, two-pool evaluation, validation and decide. It led to three changes before the freeze, none of which alters a value:
  - the smoke rows take the largest devices;
  - R2q also counts non-finite mismatches;
  - the quadrature grids and moments are cached across rows (outputs identical before and after).
- **Not seen before the freeze.** No S4p value was compared with the two-point laws. No selection under C or G was made.
- **Smoke run.** One combo (tt, 1.8 V) with a few rows, tiny Monte Carlo and pools. Its folder keeps the suffix _smoke, and its decisions are not interpreted.

## Limitations stated in advance
- **PCM.** Its temperature dependence is not modelled; a state-dependent activation energy matters at about 0.06-0.11 LSB per meV.
- **References.** Ideal tracking of the nominal devices.
- **Supply.** Static between programming and read.
- **Temperatures.** Only -40, 27 and 85 C. The errors grow with the temperature difference, so the extreme pairs are taken to bound the intermediate ones.
- **Mismatch model.** The PDK mismatch model is not validated over temperature.
- **Model scope.** Static energy, footprint area, aging not included.
- **Confirmation.** The nonlinear reads are confirmed by the model only (the pools hold a linear PCM).

## Record (after the freeze)

### Run
- Frozen 2026-12-02 21:53:48 JST (config 7d0b88d2, S4q_noniso.py 0754e385, S4q_law.py 5d862564, protocol eca57dd6). Smoke run results/S4q_20261202_2153_smoke: all phases ran; R1q 0.0, R2q 6.0e-16, R4q no conflict; R3q fails as expected with 16 rows; its decisions are not interpreted.
- Main run results/S4q_20261202_2158: init 21:58 (15 combos, 45 points, 6966 rows).
- Space phase (one process, two workers), restarted from the saved states whenever the background process reached its time limit; run_info_space_<time>.json holds the hashes of each start (only S4q_noniso.py changed, see Corrections):
  - 21:58 (0754e385, frozen code): tt_v180 and sf_v180 written at 23:19 (4838 s, 4865 s); then stopped for correction 1.
  - 23:20 (a162f5c1): ff_v180 00:19 (3574 s), ff_v198 00:36 (4566 s); ss_v198 and sf_v198 stopped at 01:20 in stage 2.
  - 01:20 (545dcc5b): ss_v198 resumed at stage 2 row 922, written 01:33 (4310 s); sf_v198 resumed at stage 2 row 0, written 01:40 (3700 s); tt_v198 02:35 (3716 s); fs_v198 02:41 (3650 s); ff_v162 and ss_v162 stopped at 03:20 in stage 2.
  - 03:20 (545dcc5b): ff_v162 resumed at stage 2 row 251, written 03:41 (3935 s); ss_v162 resumed at stage 2 row 0, written 03:46 (3831 s); ss_v180 04:37 (3379 s); fs_v180 04:42 (3386 s); tt_v162 and sf_v162 stopped at 05:20 in stages 2 and 1.
  - 05:20 (545dcc5b): tt_v162 resumed at stage 2 row 387, written 05:34 (3362 s); sf_v162 resumed at stage 1 row 4738, written 05:41 (3394 s); fs_v162 07:05 (5443 s). Space phase done 07:05.
  - The elapsed time of a resumed combo counts the work before the last saved state and after the restart; the work between the last saved state and the stop (at most 300 s) was repeated.
  - 23009 DC sweeps at each 27 C point and 17999-23009 at -40 C and 85 C. Rows kept: 3166-3682 where the 27 C point is an S4j point; 6430-6806 at ff and ss, 1.62 V and 1.98 V (rows infeasible at 27 C skipped, see Implementation notes). Rows feasible at all three temperatures: 3093-3590 and 6204-6466.
  - Read-only scan of the 15 space files (s4q_dev/space_checks.py, scratch): R2q at most 1.06e-15 over 6418-6806 rows per combo, no non-finite mismatch; no total e15 / e14 hides a non-finite branch value; every total equals the larger branch within rounding (review B: 86005 isothermal e15 totals differ in the last bit, relative 4.4e-16); no non-finite error column; pair records exist exactly for the rows feasible at all three temperatures.
- Validate 07:05 (Q1a, below).
- Select from 07:05 (run_info_select_<time>.json for every start):
  - energies of 226 rows at the new points 07:06-07:32; Monte Carlo rounds of 1000-instance jobs from 07:32;
  - the machine restarted at about 08:40, 09:34 and 14:23 (all processes stopped, files kept) and the background process reached its time limit at 11:35, 13:35 and 16:24; each time the phase was started again within minutes and continued from the stored records. The selection is a function of the stored energies and records and every Monte Carlo job has a fixed seed, so the outcome is that of an uninterrupted run; only the grouping of jobs into rounds differs, and the round count in run.log restarts with each start;
  - 16:38: stop at the frozen budget ("81 simulated cell-points would exceed 80"): 672 new records of 78 cell-points, 267 rows of new energies, 140 of 180 selections decided. The state is kept as selections_budget80.json, and decide on it as decision_budget80.json, decide_budget80.log and run_info_decide_budget80.json;
  - 16:39: correction 3 applied, select started again with the budget of 200 (time limits at 18:39 and 20:39, started again each time);
  - 21:01:54: done; 170 of 180 selections decided (the other ten are G, W15 at 0.1 LSB, where no U row meets its limit); 1016 new records of 122 cell-points (26.1 CPU h), 267 rows of new energies, no energy conflict, no duplicate record.
- Confirm 21:02-22:37: 13 cells (24 roles), 26 pools (budget 40), every pool's nominal switching points equal the model's within 1e-10 V; 300-1241 s per pool (3.1 CPU h; review B ran at the same time).
- Decide 22:38:03 (decision.json, decide.log). A decide at 21:02 on the completed selections, before the confirmation, gave the same C, G and Q1a labels.

### Corrections (1 and 2 change no value and were made before any selection; 3 changes only the Monte Carlo budget)
1. **Saved state of the space jobs (23:05, S4q_noniso.py a162f5c1).** A combo took 81 min at tt and sf, 1.8 V (27 C 25 min incl. R2q, -40 C 29 min, 85 C 23 min, pairs 4 min) and longer where nothing is pruned, more than one background process may run (2 h). space_job saves its state (stage, row, values, R2q accumulators and the three models with their DC sweeps) every 300 s and after each stage, resumes from it, and deletes it once the combo is written; the model log function is a module-level no-op so that the models can be saved. The computation and its order are unchanged. Check: the smoke combo with a state saved about every 5 s, uninterrupted and killed during the 85 C stage and resumed, gave the frozen code's output (all values and sweep counts; elapsed time excluded); review A repeated the test with kills in the 27 C stage (R2q accumulators part-filled), the -40 C stage and the pair stage: identical. tt and sf at 1.8 V were computed by the frozen code; the run was stopped and restarted at 23:20 for the other 13 combos.
2. **Labels of validate and decide (23:24, S4q_noniso.py 545dcc5b; space_job unchanged: the file with these edits reverted has the sha a162f5c1).** After review A:
   - a selection search stopped by a budget is reported as INCOMPLETE_<scenario>_<groups> instead of NO_DESIGN (the protocol has no label for it; S4md and S4me used INCOMPLETE);
   - every decision (Q1a, Q1b, Q2, Q3, Q4) is made only if R1q-R4q pass, as the protocol says (the frozen code gated only Q2 and Q3);
   - Q1a without any comparison reads NONISO_MODEL_NOT_TESTED (it read NONISO_MODEL_FAILS_0_OF_0);
   - labels of a scenario with several outcomes are joined by ";".
   Tested on a copy of the smoke run (including a forced pending group).
3. **Monte Carlo budget 80 -> 200 (decided 2026-12-03 at about 13:26, applied at 16:38 after the search stopped at the budget; config 7d0b88d2 -> 1704a59a, with an "amendments" entry).**
   - The budget of 80 new cell-points was a resource cap set from the 1-7 new cell-points of S4md, S4me and S4o. It appears only in the config (max_mc_cellpoints), not in this protocol, which also has no label for a stopped search. On the 45-point grid many more programming points lie in the band: the co-design cells sit at 4-5 % top-level clipping at most 27 C points, so their Monte Carlo lands close to 5 % and mostly needs 8000 instances.
   - Planning estimate behind the decision (scratch script s4q_dev/mc_demand.py, sha256 3cf69322..., run at 13:25 with 48 new cell-points done): the frozen Selector on the stored records, each Monte Carlo result not yet simulated replaced by the model (pass if the model minus an offset is at most 5 %; offsets M 0 and U 0.8 pp, taken from the S4q records then stored), each missing energy by the largest stored energy of the row. Output s4q_dev/mc_demand_1326.json (sha256 d09d8bb2..., written 13:26:43): about 73 more cell-points (C about 40, G about 33, I45 and I25 none). The output also holds provisional selections and ratios for every scenario and group, C failing only at W14 nonlinear 0.2 (0.956) and G holding; 38 of the 48 C and G groups at 0.2 and 0.3 LSB equal the final selections (review B). At 13:26 I read the printed counts and at about 13:48 the per-group statuses (decided or no U per scenario and target), not the cells or ratios; this is my own account. The decision is recorded in the session log (13:28) and in a scratch draft of this Record; no file in the repository dates it. The script that applied it (apply_budget_amendment.sh, sha256 37568836...) was written at 14:55, before the stop.
   - Rule: if the search stops at 80, the budget becomes 200 and the search continues from the stored records; the band, cutoff, instance counts, extension rule, order and stopping rule are unchanged and no record is discarded.
   - Outcome under the frozen plan (budget 80): INCOMPLETE for the ten W15 groups at 0.2 LSB in C and in G, plus ADVANTAGE_FAILS_C_W14|nonlinear|0.2:0.956 (decision_budget80.json). The ten W15 groups at 0.1 LSB in C were pending too; 0.1 LSB is reported only and enters no label. The stop came at 78 new cell-points because a round is run whole (the next round needed 3 more: 81 > 80). Every U was decided at 80; the amendment completed the M and Mplus selections of those 30 groups and changed none of the 140 selections decided at 80.
   - Both final labels were already fixed at 80 (review B): with only the records at the stop, the ratios of the pending groups lay between the smallest remaining candidate and the smallest row that needed no further Monte Carlo, 0.469-0.604 (C W15 linear 0.2), 0.484-0.542 (C W15 nonlinear 0.2), 0.339-0.355 (G W15 linear 0.2) and 0.304-0.318 (G W15 nonlinear 0.2), all below 0.80. The amendment turned INCOMPLETE into the labels that these bounds already gave.

### Decisions
- Checks: R1q (25 points, 132941 row comparisons, largest relative difference 0, no row-set mismatch; rows pruned at the 27 C point excluded), R2q (15 combos, 99272 rows, largest relative difference 1.06e-15, no non-finite mismatch), R3q (I25 reproduces S4o: U, M and Mplus of all 36 groups with the Monte Carlo sign-off and with the model clipping) and R4q (no energy conflict) pass.
- Q1a NONISO_MODEL_HOLDS_ON_S4P: 72 of 72 cross-pair branch comparisons within max(15 %, 0.02 LSB), model / system 0.961-1.035 (largest |difference| / tolerance 0.258); isothermal 36 of 36.
- Q1b NONISO_MODEL_HOLDS_PROSPECTIVE: 32 distinct cell-encoding-branch comparisons (24 roles) within the tolerance; model / system 0.993-1.033 (lower branch) and 0.968-1.033 (upper); largest |difference| / tolerance 0.223.
- Q2 (C) ADVANTAGE_FAILS_C_W14|nonlinear|0.2:0.956. The other 23 groups at 0.2 and 0.3 LSB: 0.469 (W14 linear 0.2), 0.469 (W15 linear 0.2), 0.484 (W15, all nine nonlinear reads, 0.2), 0.705 (W14 linear 0.3), 0.689 (W14 nonlinear 0.3), 0.692 (W15 linear and nonlinear, 0.3).
- Q3 (G) CO_DESIGN_ADVANTAGE_HOLDS_G: 0.366 (W14 linear 0.2), 0.500 (W14 nonlinear 0.2), 0.339 (W15 linear 0.2), 0.304 (W15 nonlinear 0.2), 0.504, 0.381, 0.516, 0.421 at 0.3 LSB (same order).
- Q4 FINAL_CELLS_HOLD_IN_SYSTEM: every confirmed role meets its limit at its pair (point estimates), e_sys / limit 0.708-0.996 (C: U 0.846-0.987, M 0.708-0.878; G: U 0.964-0.996, M 0.910-0.990); the 95 % intervals of 8 roles (6 distinct cell-encodings) contain the limit (upper bounds 1.010-1.026).
- Reported:
  - I45 equals I25 (and S4o) in all 24 groups at 0.2 and 0.3 LSB; it differs only at 0.1 LSB (12 roles: 11 U, 1 M), e.g. W15 linear 1.326 -> 2.130 (M 28.18 -> 45.26 um^2; Mplus / U stays 1.000).
  - The failing C group: U is the remap cell D 0.15 V k32 INV_Sn2 2.3759/0.8485 (20.62 um^2, E' 1013 fJ), M is D 0.15 V k4 INV_Sx2 1.68/2 (19.72 um^2, E' 997 fJ); the energy cap alone makes it fail (After the run).
  - Mplus equals M in every decided C and G group.
  - 0.1 LSB: C 0.525 (W14 linear and nonlinear), 0.425 (W15 linear), 0.389 (W15 nonlinear); G 0.521 (W14 linear), 0.470 (W14 nonlinear), no U row for W15 (the best U row is at 1.0008 of its limit).
  - Binding pairs (0.2 and 0.3 LSB): in C the supply-node baselines bind on the cold read (27 -> -40 C, sf, 1.98 V), the remap baselines on the hot read (27 -> 85 C at 1.62 V), 21 of 24 co-design roles on the cold read; in G every binding pair spans -40 C and 85 C: the remap baselines programmed at -40 C and read at 85 C (ff, 1.62 V), the supply baselines and 22 of 24 co-design roles programmed at 85 C and read at -40 C.
  - The Monte Carlo sign-off used 122 new cell-points (98 for the decided groups, 24 only for reported ones) and 17 cell-points of earlier runs.

### Implementation notes (no change)
- Rows infeasible at the combo's 27 C point are skipped at every combo, including the four whose 27 C point is not an S4j point (ff and ss at 1.62 V and 1.98 V); the protocol states the pruning only where the 27 C point is an S4j point. I45, C and G require feasibility at all 45 points and are unaffected. For I25, 326 row-points that S4j has feasible were not computed (146 at ssm40_v162, 180 at ssm40_v198); one hardware among them (D 0.2 V, k2, INV_Sx8, 0.42/4, both nodes) is feasible at all 25 S4j points, but it clips 11.5-27 % at level 15 and its W14 error (up to 0.40 LSB supply, 0.46 LSB remap) exceeds every W14 limit, so no selection is affected (review B; my check). R1q passes because these rows count as pruned.
- A row whose Monte Carlo is pending holds back its whole area level, and E' is computed for every row of a level in the pool (no effect; review B).
- New S4q energies would replace stored ones without a conflict check; no row-point overlaps (no effect; review B).
- The Q1b label counts confirmed roles (24), not branch comparisons (32); both give HOLDS.
- For the input remap, the nonlinear columns at P != R use the linear-PCM coefficient of (delta_R - delta_P); with the pcm_iv read it is coth(D/V0)/V0 instead of 1/D: at most 0.51 % of the encoded rms (upper branch) and 0.03 % (lower) over six remap rows at tt and sf (review A). Its effect on the selections is in After the run.
- e15 = max(rms(lower), rms(upper)) would return the lower value if the upper were NaN; the scan above found no such case.
- All pools (S4n, S4p, S4q confirmation) use the same 2000 E4 draws; in that sample the upper divider's vth0 variance is 1.052, and the semi-exact Monte Carlo on these draws gives model / pool 0.982-1.017 for the upper branch read cold where the first-order law gives 0.961-0.978 (review A).

### After the run (experiments/S4q_posthoc.py, results/S4q_20261202_2158/posthoc.json; not part of the decisions)
- Areas against I45 (0.2 and 0.3 LSB): in C the baseline changes by 0.90-1.67 times and the co-design by 0.73-1.59 times, and the ratio rises above I45 in 11 of 24 groups (C programs at 27 C only, so it drops the isothermal -40 C and 85 C entries and the clipping there; e.g. W15 at 0.3 LSB 0.621 -> 0.692); in G the baseline grows by 1.00-2.63 times and the co-design by 0.83-1.53 times, and the ratio falls in all 24 groups.
- Energy cap of the failing C group: without the cap the smallest M rows meeting the limit and the sign-off are four high-energy INV_M cells (7.66-9.58 um^2, all at D 0.3 V, 13.55-13.65 pJ), then D 0.3 V k2 INV_S 0.42/2 (9.63 um^2, 1475 fJ, ratio 0.467); with the cap scaled by 1.05 the M is D 0.15 V k4 INV_Sn2 1.68/2 (17.51 um^2, 1048 fJ, ratio 0.849), by 1.10 D 0.2 V k4 INV_Sn4 0.84/2 (14.48 um^2, 1114 fJ, ratio 0.702). The binding energies are at ff85_v198, computed new by S4q.
- Remap rows' nonlinear errors at P != R scaled by 1 -/+ 0.0051 (review A's largest effect, applied uniformly; a sensitivity, not a bound, since the selections bind at ff and sf, 1.62 V, outside the six checked rows):
  - x0.9949: C W14 nonlinear 0.2 M -> D 0.15 V k4 INV_Sn12 0.42/4 (19.18 um^2; this row is 0.513 % above its limit unscaled, so the change needs a cut of at least that), ratio 0.956 -> 0.930; C W15 nonlinear 0.2 (all nine reads) U -> D 0.3 V k40 INV_Sn4 (24.70 um^2, 0.159 % above its limit unscaled) and, through the energy cap, M -> D 0.2 V k8 INV_Sn2 0.84/2 (14.14 um^2), ratio 0.484 -> 0.573. Energies of 3 new rows computed and stored in posthoc.json; one baseline Monte Carlo (D 0.15 V k32 INV_S at ff27_v198, model 7.8 %) replaced by the model.
  - x1.0051: G W14 nonlinear 0.2 U -> D 0.15 V k80 INV_Sn8 (39.93 um^2; the frozen U is within 0.34 % of its limit) and M -> D 0.15 V k4 INV_Sn2 0.84/4 (17.57 um^2), ratio 0.500 -> 0.440; energy of 1 new row.
  - No decision changes.

### Audit (two independent reviews, each finding checked)
Review A (code and physics), on the smoke run and the code while the main space phase started:
- Independent first-order implementation (21 rows, 5 pairs incl. 1.62 V, linear and two nonlinear reads): against S4q_law.branch_levels at most 1e-14 (remap) and 1.5e-7 (supply, quadrature); against the stored columns at most 4.4e-8.
- Semi-exact Monte Carlo (20000 PDK samples, verify and read solved exactly) / law: 0.989-1.024 (median 1.004) for selectable rows; the law is slightly optimistic, by at most about 2 %.
- Against S4p (8 cell-nodes, tracked references): 72 of 72 cross-pair branch comparisons within tolerance, model / system 0.961-1.035; the law reproduces the S4p exceed / pass verdict in 36 of 36 cell-node-points.
- Intermediate temperatures (tt, 7 near-binding rows; reads at -20, 0, 50, 70 C; 17 intermediate pairs): at most 0.994 (C) and 0.992 (G) of the grid maximum.
- Static supply: a 10 % supply change between programming and read adds 12-31 % to the upper branch of the remap cells and up to 49 % for U supply k10 (lower branch unchanged).
- Its findings on the code led to correction 2 and to the implementation notes on the pruning, the remap coefficient, max / NaN and the shared draws.

Review B (blind recomputation from the stored files with its own code, then comparison and interpretation):
- Its step 1 (hashed at 21:22:15, before it opened any frozen output) equals the frozen outputs in every compared item: 930 designer cells, 994 Monte Carlo point results and 620 ratios of selections.json and selections_budget80.json, all statuses and labels, R1q per point, the 216 R3q rows, the 108 validate rows, and the 24 confirmation rows (e_sys, limits, model and system per branch, bootstrap bounds, pass flags).
- Code against protocol: the pruning at the four combos whose 27 C point is not an S4j point, the missing budget label (fixed by correction 2 before any selection), the blocking of an area level by a pending row, the energy overwrite without a conflict check, and the role counting of Q1b; none changes a decision (Implementation notes).
- Budget amendment: rules unchanged, no record discarded (the first 672 records reproduce selections_budget80.json), hashes consistent (config 7d0b88d2 until 16:38:39, 1704a59a from 16:39:04, code 545dcc5b in every select and decide). Unsound in my first account: it said the estimate was read only for its counts and the decision was taken before any selection was seen, which no stored file can show while the estimate's output holds provisional selections; correction 3 now states what the files show and what rests on my account, and that both labels were already fixed at 80.
- Statements for the paper and report: 17 of 19 confirmed (two with a rounding or wording fix: the C range is 0.469-0.705, and the INCOMPLETE labels name only the 0.2 LSB groups); "the baseline grows more than the co-design" holds for G only (in C both move either way); the remap sensitivity first held its new energies only in memory and carried state across the two factors, so it was redone in S4q_posthoc.py with the energies stored; the C W14 nonlinear change in it is knife-edge (0.513 %).
- The G co-design cells sit closer to their limits in the system than the C ones (0.910-0.990 against 0.708-0.878) because the selection put them there: the model already gave 0.893-0.973 against 0.732-0.859.

### Reading
- With programming and read at different temperatures in the sign-off, the co-design keeps its area advantage in 47 of the 48 decided groups (C 0.469-0.705, G 0.304-0.516), and the selected cells meet their limits in the device-pool system with the laws within 3.3 %. The one failure (C, level 14, nonlinear read, 0.2 LSB, 0.956) is set by the energy cap E'(M) <= E'(U): the baseline meets its limit at D = 0.15 V with 1013 fJ, which holds the co-design to D = 0.15 V; it is a property of the equal-energy comparison, not of the re-exposed error.
- Covering every temperature pair (G) hurts the baseline more than the co-design (up to 2.6 times against 1.5 times its isothermal area), so the ratio falls in every group. Covering only reads after a 27 C programming (C) moves both cells either way, because C drops the isothermal cold and hot entries; its ratio is above the isothermal one in 11 groups.
- The isothermal 45-point selections equal the 25-point ones at 0.2 and 0.3 LSB, so the 1.62 V and 1.98 V points add nothing there; what changes the cells is the temperature between programming and read.
- In the system the G cells reach 0.91-1.00 of their limits; with eight 95 % intervals containing the limit, the sign-off has no margin left for effects outside the model: PCM temperature dependence, reference errors, supply changes between programming and read, and aging.
- The Monte Carlo sign-off over 45 points cost 122 cell-points (26 CPU h) because the co-design cells clip at 4-5 % at many points; a sign-off rule that needs Monte Carlo at every point in the band scales with the number of points, and the budget should be set from an estimate on the actual grid.

### Later note (2026-12-11)
- "Final cells" in this Record are the S4q selections. Later steps replaced them: S4v (sign-off over the whole drift range) changed 11 C groups, S5e added the delay condition and per-node baselines, and S5f the compensation budget.
- Of the S5f cells, 9 of 27 baselines and 6 of 24 co-design cells are S4q cells. The ratios and the count of 47 of 48 groups given here describe the S4q rule only.
