# S4o protocol: superset comparison (co-design space extended by every baseline device)

Frozen before the smoke run. The plan is `experiments/S4o_config.json` and the code is `experiments/S4o_superset.py`. The code reuses:
- the S4md evaluation (S4m evaluator) for level-14 rows;
- the S4me energy code for level-15 rows;
- the S4mc Monte Carlo procedure;
- the stored S4mc, S4md and S4me evaluations, energies and Monte Carlo records.

## Why
The co-design (M) of the 25-point comparison comes from an equal-divider grid:
- divider W 0.42-1.68 um and L 0.15-8 um;
- pull-down 1-16 times the minimum area;
- the baseline inverters plus a minimum inverter.

The baseline (U) devices are not in this grid: they use a uniformly upsized divider and pull-down, k up to 256, with L values between the grid steps. The paper attributes the baseline's win at 0.1 LSB with a linear read to this gap (25-point ratios 1.49 with level 15 not programmed and 1.24 with it; clipping model).

If the co-design designer may take every baseline device, its selection can only shrink. This experiment asks two questions:
1. Does it then match the baseline at 0.1 LSB?
2. Does anything change at 0.2 and 0.3 LSB?

The answers separate the effect of the grid from that of the rules: the baseline's 10 % error allowance and the energy cap.

## What is done
**Groups.**
- Level 15 not programmed (W14): linear and nonlinear read.
- All 16 levels programmed (W15): linear read and the nine S4j nonlinear grid points.
- Each at 0.1, 0.2 and 0.3 LSB, which gives 36 groups.

**Designers.**
- U: unchanged baseline rules (U rows, limit 1.10 r guard).
- M: unchanged co-design rules (M rows, limit r guard, energy cap E'(M) <= E'(U)).
- Mplus: the co-design rules applied to M rows and U rows together.
- All three take the smallest area, with ties broken by the lowest worst-case E'.
- M and Mplus are searched without an area cap, so a ratio above 1 can be reported.

**Pools.** Taken from the tt space of the encoding, as in S4md / S4me:
- tt error within the limit;
- tt top-level clipping at most 8 % for U rows and 6 % for M rows.

**Clipping sign-off.** As in S4md / S4me, with band and cutoff following the family of the row:
- U rows: Monte Carlo above 5 %, fail above 8 %.
- M rows: Monte Carlo above 4 %, fail above 6 %.
- 2000 instances per branch, plus 6000 more where the Wilson interval contains 5 %; the larger branch decides.
- Stored S4mc, S4md and S4me records are reused. A record counts all 16 levels, so it serves both encodings.

**Row values.**
- W15 rows come from the S4j spaces; their energies are computed when first needed (the S4me energy.json is reused).
- W14 rows are evaluated when first needed, in two stages: first at sf85, sf27_v198, ff85_v198 and ffm40, then at the remaining points.
  - A row that misses its error limit or the clipping cutoff at an evaluated point is out, exactly as it would be after all 25 points.
  - A usable row is always evaluated at all 25 points.

## Checks
- **R1o**: the model-clipping replay of the same code reproduces the U and M selections of S4m (W14) and S4j (W15) at 0.1-0.3 LSB, including their worst-case E'.
- **R2o**: the Monte Carlo selections at 0.2 and 0.3 LSB equal S4md (W14) and S4me (W15).
- **R3o**: the new records are within 1e-6 V of the nominal and have at most 1 % invalid instances, and there are no duplicate records.

## Criteria
- **O1**: if A(Mplus) = A(M) in every 0.2 and 0.3 LSB group, SUPERSET_LEAVES_0.2_0.3_UNCHANGED; otherwise SUPERSET_CHANGES_<groups>.
- **O2**: at 0.1 LSB with the linear read, per encoding:
  - CO_DESIGN_MATCHES_BASELINE_WITH_SUPERSET_<enc> if A(Mplus)/A(U) <= 1;
  - otherwise BASELINE_STILL_WINS_<enc>.
- **Reported**:
  - every group's U, M and Mplus, the family of Mplus and both ratios;
  - at 0.1 LSB, the Monte-Carlo-signed-off selections against the clipping-model ones of S4m / S4j;
  - every simulated cell-point.
- **Gate**: decisions only if R1o, R2o and R3o pass.

## Known before the freeze
**Earlier results.** All results up to S4me. The S4n run was in progress, its builds not yet evaluated.

**Look-ahead on the stored W15 values** (model clipping; energies only where S4me had them):
- At 0.2 / 0.3 LSB no U row below 13.185 um2 meets the co-design rules.
- At 0.1 LSB (linear), the U rows of 19.755 um2 (k20 INV_Sn8, supply) and 21.245 um2 (k24 INV_Sn8, supply) meet both error limits.
  - S4me measured them at ff85_v198: 6.50 % and 4.84 %.
  - The baseline and the superset co-design may therefore select the same device.

**Look-ahead on the stored W14 values.**
- The S4m 0.1 LSB baseline (16.02 um2, supply) is at 0.995 of its limit, so it misses the co-design limit.
- About 190 pool rows below the relevant areas had not been evaluated, almost all for the nonlinear 0.1 LSB group (rows with tt clipping between 5 and 6 %); hence the two-stage evaluation.

**Smoke run.** Two 0.1 LSB groups, 20 instances, at most 2 simulated cell-points, 12 evaluated row-points (a request is cut at this budget) and 6 energies. Its folder keeps the suffix _smoke.

## Limitations stated in advance
- As S4md / S4me: design model for the errors, isothermal points, static energy, footprint area.
- The superset adds whole baseline cells. A baseline pull-down with a grid divider, or the reverse, is not added.
- Decisions use point estimates of the Monte Carlo shares.
- 0.05 LSB is not covered.

## Record (after the freeze)

### Run
- Look-ahead before the freeze on the stored W15 values and the stored W14 evaluations (see "Known before the freeze").
- First freeze and smoke run results/S4o_20261202_1644_smoke (16:44:35-16:44:50): the two 0.1 LSB groups requested 72 W14 row-points in one batch, more than the smoke budget of 12, so the run stopped before evaluating anything (status budget_exceeded); the decide phase ran on the empty store. The code was then changed for smoke runs only (a smoke run cuts its evaluation requests at the budget and goes on; a main run still stops when a request would exceed its budget), the smoke line of the protocol was updated, and the files were frozen again (16:45:25; code bb6a957c... to ec3a4a67..., protocol def6bf53... to a2c7fe09..., config b39292cb... unchanged).
- Second smoke run results/S4o_20261202_1645_smoke (16:45:38-16:50:12): 3 W14 rows (12 row-points), energies of 12 W15 rows in one batch, 8 Monte Carlo parts of 10 instances at one cell-point (D0.3 k2 INV_Sn8 1.68/4 at sf85, first chunk and extension). W15|linear|0.1 was decided at smoke size (U k24 INV_Sn8 supply, 21.245 um2; M 28.180 um2; Mplus = U, ratio 1.000), so the outcome of the main run for this group was visible before it, with 20 instances per branch; W14|linear|0.1 stayed pending at the budget. Decide: R3o passes; R1o fails and O1 / O2 read CHECKS_FAILED by construction, because a smoke run skips the model-only replay.
- Main run results/S4o_20261202_1744: init 17:44:04; run 17:44:13-18:11:11 (1614 s, two processes): 24 W14 rows evaluated (222 row-points; 18 rows only at the four screening points, 72 row-points; six rows at all 25 points, 150 row-points: supply node, D 0.3 V, k20 / k24 / k28 / k32 INV_Sn8 and k20 / k24 INV_Sn12) and energies of 28 W15 rows, during the model-only replay and the search; one Monte Carlo round of 4 parts (D0.3 k2 INV_Sn8 1.68/4 at sf85, both branches, first chunk; 106-291 s per part); decide 18:11:17. Budget used: 222 of 2500 row-points, 1 of 60 cell-points.
- The 136 hashes are equal in all phases of the main run and of the second smoke run, and equal the current files.

### Corrections
- The protocol says the files were frozen before the smoke run and mentions one smoke run; there were two, with a second freeze after the first (see Run). The second smoke run fails R1o by construction (the replay is skipped in smoke runs); the protocol does not say so.
- The smoke energy limit (6 rows) is checked before a request, so the second smoke run computed one batch of 12 rows (as in S4me).
- The config places the E' equality check in R3o, the protocol and the code in R1o. The O1 and O2 labels do not carry the ratios that the config names; the ratios are in decision.json and tables.md.
- decision.json lists only the cell-point with new Monte Carlo records; the config asks for every simulated cell-point. The cell-points that decided the final searches are listed under Audit (all from stored records except sf85).
- The W14 rows evaluated here have no frozen check of their own (S4md had R3d). The only selection that uses them is Mplus of W14|linear|0.1 (21 of its 25 points evaluated here); see Audit for the checks made afterwards.
- The hash set does not include files that the evaluations, energies and Monte Carlo parts read (E4_config.json, E3b_config.json, P0_config.json, E5_reliability_cost.py); their current hashes are those recorded by many earlier runs (130, 108, 103 and 33 run_info files contain them).

### Decisions
- Checks: R1o (the model-clipping replay reproduces the U and M selections and their worst-case E' of S4m and S4j in all 36 groups), R2o (the Monte Carlo selections at 0.2 and 0.3 LSB equal S4md and S4me in all 24 groups) and R3o (4 new records of 1000 instances: nominal switching point within 5.6e-17 V, no invalid instance, no duplicate) pass.
- O1 SUPERSET_LEAVES_0.2_0.3_UNCHANGED: in all 24 groups at 0.2 and 0.3 LSB, Mplus is the M cell itself.
- O2 W15 (linear read, 0.1 LSB): CO_DESIGN_MATCHES_BASELINE_WITH_SUPERSET_W15. U = k24 INV_Sn8 2.0576/0.7348 at the supply node, D 0.3 V, 21.245 um2, E' 3011.2 fJ (model clipping 5.68 % at ff85_v198, stored Monte Carlo 387 of 8000 = 4.84 %); Mplus is the same cell (ratio 1.000; its error is 0.890 of the co-design limit); M = D 0.3 V k2 INV_Sn8 1.68/4, 28.180 um2 (ratio 1.326; Monte Carlo at sf85: lower branch 75 of 2000 = 3.75 % at level 15, model 4.20 %).
- O2 W14 (linear read, 0.1 LSB): BASELINE_STILL_WINS_W14. U = k16 INV_Sn4 1.68/0.6 at the supply node, 16.020 um2, E' 3037.5 fJ, error 0.995 of its limit (1.095 of the co-design limit); Mplus = U-family k20 INV_Sn8 1.8783/0.6708 at the supply node, 19.755 um2 (ratio 1.233, error 0.921 of the co-design limit, E' 3016.0 fJ); M = D 0.2 V k2 INV_S 1.68/4, 23.888 um2 (ratio 1.491).
- Reported: at 0.1 LSB the Monte Carlo sign-off changes only the W15 linear-read baseline (21.245 against 22.697 um2 with the clipping model; ratio 1.326 against 1.242); with the nonlinear reads the co-design wins with either sign-off and the superset changes nothing (W14 0.564: U k144 57.319 um2, M 32.310 um2; W15 0.768 in all nine reads: U k160 64.279 um2, M 49.385 um2).

### Audit (two independent reviews, each finding checked)
- Reproduction: review B wrote its own parsers and selection code and froze its numbers (hashes kept) before opening decision.json; all 36 groups, the three designers in both modes (key, area, E', family, model clipping, error over limit, ratios), R1o (36 of 36, largest E' difference 0 fJ), R2o (24 of 24), R3o, O1, O2 and the counts of new work agree with decision.json and tables.md, 0 disagreements; the exact z = 1.95996 gives the same selections. Review A's own selection code reproduces U, M and Mplus of all 36 groups in both modes; it re-ran one new Monte Carlo part (seed rebuilt from the rule; all 16 level counts identical), one new W14 evaluation (the decisive Mplus row at fs85, its worst e14 point; all fields identical) and one new energy (25 points identical). Both rebuilt the 108 pools from the tt spaces (identical); the tt values equal the tt27 point values.
- Selection code against S4md / S4me (A): the only differences are the intended ones (no area cap, two-stage W14 evaluation, model cutoff before the energy cap, band and cutoff by the family of the row, counting level by encoding, reuse of all stored records); guards, 25-point feasibility, ties, the cap (equality allowed) and the Monte Carlo rule match. Screening cannot change a selection: a row out at an evaluated point is out after 25 points under the same rule; of the 18 rows evaluated at 4 points only, 6 are out at sf85 and 12 lie above every selection.
- Checks of the new W14 evaluations made afterwards (A; the area and error of the decisive row at all 25 points checked by me, difference 0): all 222 new row-points equal the S4j spaces in area, energy, e_cell, c15 and the nonlinear error; the six rows that include tt27 equal the S4m tt space in 8 quantities; the per-point energies equal the W15 energy code for 27 rows.
- Cell-points that decided the final searches (A, B; all from stored records except sf85), each counted at the level of its encoding: passes: D0.3 k24 INV_Sn8 at ff85_v198, level 15 (upper 91 of 2000 + 296 of 6000 = 4.84 %, 4.39-5.33 %; decides U and Mplus of W15|linear|0.1 and U of all W15 groups at 0.2 / 0.3), D0.3 k2 INV_Sn8 1.68/4 at sf85 (new, lower 3.75 %), D0.3 k10 INV_Sn2 at ff85_v198, ff85 and sf85, level 14 (4.86 %, 4.28 %, 4.28 % of 8000), D0.15 k4 INV_S 0.84/2 at ff85_v198, level 14 (4.50 % of 8000); fails: at ff85_v198 level 15 D0.3 k20 INV_Sn8 (130 of 2000, 5.50-7.67 %), k24 INV_Sn4 (136), k28 INV_Sn2 (156), k32 INV_Sn2 (133), k28 INV_Sn4 (5.45 % of 8000); D0.2 k4 INV_Sn2 0.84/2 at ffm40 level 15 (5.89 % of 8000); D0.2 k2 INV_S 0.84/1 at ffm40 level 14 (5.03 % of 8000); at ff85_v198 level 14 D0.3 k10 INV_S (135 of 2000), D0.2 k20 INV_S (123), D0.15 k20 INV_Sn2 (133). Reuse of a record for the other encoding never decided anything.
- O1 is decided at the pool level (A, B; checked with my own script on the tt spaces): in no 0.2 or 0.3 LSB group does a U row smaller than the co-design cell meet both the co-design error limit and the 8 % clipping cutoff at tt; where such rows meet the error limit (7 rows in W14 0.3, 7 in W15 linear 0.2, 38 in W15 linear 0.3), their tt clipping is 10.1 % or more (closest area: 9.648 against 9.626 um2 in W14 linear 0.3). The superset leaves 0.2 and 0.3 LSB unchanged because no smaller baseline cell is both accurate enough and programmable; O1 depends on no Monte Carlo record and no new evaluation. The 24 groups contain only 4 distinct selections.
- W15 linear 0.1 (A, B): the match is the identity case: the co-design rules adopt the baseline's own cell (U family, supply node, 0.890 of the co-design limit, energy cap met with equality, E' 1.99 times that of the grid co-design), so the co-design rules do not bind there; it does not mean that a grid device matches the baseline. The only smaller U row in the Mplus pool, k20 INV_Sn8 at the supply node (19.755 um2, 0.975 of the co-design limit, model clipping 7.30 %), fails the energy cap first (3016.04 against 3011.23 fJ; checked) and would also fail Monte Carlo; the 47 smaller M rows fail the error limit (1.33-4.66 times). The baseline's own pass rests on a point estimate whose interval contains 5 %; if it failed, U would become k28 INV_Sn8 (22.697 um2, 0.824 of the co-design limit) and Mplus would again equal U. The ratio 1.326 also depends on the new sf85 pass of the grid co-design.
- W14 linear 0.1 (A, B): all 68 Mplus rows below 19.755 um2 are M rows at the remap node that fail the error limit first (closest 1.175 times, 18.875 um2); no U row below it is in the Mplus pool, because the seven smaller U-pool rows already exceed the co-design limit at tt (1.020-1.098 times); the selected baseline is at 1.027 of the co-design limit at tt (checked) and 1.095 at ff85_v198, and the next smaller U row misses the baseline limit by 0.09 %. The Mplus cell meets the energy cap with 0.7 % margin and has 2.4 times the energy of the grid co-design.
- Correction of my reading (B): the superset removes 52.5 % of the W14 area gap at 0.1 LSB (M 23.888 to Mplus 19.755 against U 16.020; ratio 1.491 to 1.233), so with level 15 not programmed the grid explains about half of the baseline's win and the 10 % error allowance the rest, not the whole of it.
- W14 nonlinear 0.1 (B): the grid co-design passes the energy cap by 0.28 % (1101.85 against 1104.97 fJ). The nine W15 nonlinear reads give one identical result, because both selections use the remap node.
- Latent issues that did not fire (A): keys are stored with 6 significant digits (all current values round-trip); max() and comparisons would let a NaN pass (no NaN or inf in any record, space or energy); chunk_state does not check part sizes (all 96 reused parts have 1000 instances, the 26 S4mc records 2000); R1o and R2o do not assert coverage (36 of 36 and 24 of 24 covered); 27 hardware cells exist both as U and M rows, so the family of a row, not its device, sets band and cutoff (none of them is in any pool, tt clipping 32-34 %); in a smoke run an S4mc record of 2000 would count as part 0 of a 20-instance chunk.

### Reading
- At 0.2 and 0.3 LSB the area advantage does not depend on the baseline devices missing from the co-design grid: no baseline cell smaller than the co-design cell is both within the co-design error limit and programmable, so the superset co-design selects the grid cell in all 24 groups.
- At 0.1 LSB with a linear read the baseline wins. With all 16 levels programmed this comes from the grid alone: the superset co-design adopts the baseline's own cell (ratio 1.00). With level 15 not programmed the grid explains about half of the gap (1.49 to 1.23) and the baseline's 10 % wider error limit the rest (its cell is at 1.095 of the co-design limit).
- With the nonlinear reads at 0.1 LSB the co-design wins with or without the superset (0.56 and 0.77).
- Not tested: mixed devices (a baseline pull-down with a grid divider or the reverse), 0.05 LSB.
- For the paper: "With every baseline cell added to the co-design space (frozen), no selection at 0.2 or 0.3 LSB changes, and at 0.1 LSB with a linear read the co-design selects the baseline's own cell (1.00) when level 15 is programmed and still loses (1.23) when it is not, because the baseline's cell meets only its 10 % wider error limit."
