# S4me protocol: Monte Carlo sign-off of the level-15 clipping (all 16 levels programmed)

Frozen before the smoke run. The plan is `experiments/S4me_config.json` and the code is `experiments/S4me_mc_signoff.py` (S4j row values and rules, the S4mc Monte Carlo procedure, the S4md decision rule and adaptive search).

## Why
With all 16 levels programmed, S4j selected over 25 PVT points a uniformly upsized baseline (U) of 21.925 um2 and an equal-divider co-design (M) of 13.185 um2 at 0.2 and 0.3 LSB, ratio 0.601, for the linear read and at all nine nonlinear grid points. The baseline is bound by the model clipping of the top level (c15). S4mc and S4md showed at level 14 that the clipping model overestimates the baseline's clipping in every comparison (24 of 24, by 0.11-2.10 pp) and errs in both directions for the co-design; with Monte Carlo near the limit the level-14 ratios rose from 0.705-0.761 to 0.753-0.785. The 0.601 ratio, which the abstract quotes, rests on the same model.

## What is done
- Groups: linear read at 0.2 and 0.3 LSB (error e_cell), and the nine S4j nonlinear grid points at 0.2 and 0.3 LSB (error e_cell|<grid>, joint selection as in S4j J4).
- Row values at the 25 points from the S4j spaces; a row is feasible if it is present in all 25 spaces. The worst-case E' of a row (inverter energy at every point with the stored V_Y*, as in the S4j decide phase) is computed when first needed.
- Clipping sign-off of a row at level 15: Monte Carlo of threshold-verify programming (S4mc procedure, both branches) at every point where the model c15 exceeds 5 % (U) or 4 % (M), in decreasing model order, stopping at the first point that does not pass; the model elsewhere. 2000 instances per branch; a branch whose Wilson 95 % interval contains 5 % is extended by 6000 instances; the point passes if the larger branch share is at most 5 %. Rows with model c15 above 8 % (U) or 6 % (M) at any point fail without simulation. New chunks run as parts of at most 1000 instances on two processes. No earlier Monte Carlo is reused.
- Selections as in S4j: U = smallest area meeting 1.10 r* at all points and the clipping sign-off (ties: lowest worst-case E'); M = the same with r* and E'(M) <= E'(U), searched up to the area of U. Checks in the order feasibility, error, model cutoff, energy cap, Monte Carlo.
- Pools from the S4j tt27 space: U with tt error within the limit, tt c15 at most 8 % and area up to the S4j U (21.925 um2); M with tt error within the limit and tt c15 at most 6 %.

## Checks
- R1e: the same selection code with the model only (clipping pass if c15 <= 5 % at all points) reproduces the S4j selections of all groups.
- R2e: every new Monte Carlo record has its nominal switching point within 1e-6 V of the model and at most 1 % invalid instances.
- R3e: the worst-case E' computed here equals the S4j values of its selected U and M within 1e-6 fJ, and at every simulated cell and point the larger branch model value at level 15 equals the S4j c15 of that hardware and point within 1e-9.

## Criteria
- D1: W15_ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF if A(M)/A(U) <= 0.80 at 0.2 and 0.3 LSB with the linear read; otherwise W15_ADVANTAGE_FAILS_UNDER_MC_SIGNOFF_<targets> (a group without M up to the area of U fails); INCOMPLETE if the budget of 60 simulated cell-points stops the search.
- D2: W15_JOINT_HOLDS_UNDER_MC_SIGNOFF if the ratio is at most 0.80 for both targets at all nine grid points; otherwise W15_JOINT_FAILS_UNDER_MC_SIGNOFF; INCOMPLETE as for D1.
- Reported: selections and ratios against S4j; for every simulated cell and point the model decision against the Monte Carlo decision (undecided points listed as such).
- Decisions only if R1e, R2e and R3e pass.

## Known before the freeze
- S4j selections and decisions; S4mc and S4md results, audits and post hoc analyses (level-14 model bias; W14 ratios 0.753 / 0.785 / 0.761 / 0.785 with Monte Carlo sign-off).
- A look-ahead on the S4j spaces (model values only, listed in the config): up to 21.925 um2, 14 (0.2 LSB) and 16 (0.3 LSB) U rows that meet the linear error limit lie between 5 and 8 % in the model, the smallest at 19.052 um2 (model at most 7.01 %); 96 / 272 exceed 8 %. Up to 13.185 um2, 6 / 10 M rows that meet the error limit lie between 4 and 6 %. The S4j M is 0.87 % below the energy cap of the S4j U. Worst-case energies of other rows were not computed.
- A smoke run (linear 0.2 LSB, 20 instances in parts of 10, at most 8 rows with energy and 2 simulated cell-points; the model-only replay is skipped) checks the code; its folder is kept with the suffix _smoke.

## Limitations stated in advance
- As S4j: design model for the errors, isothermal points, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation.
- Monte Carlo covers clipping at level 15 only; points outside the band and rows beyond the cutoffs rely on the model; the level-14 bias is the reason for the band, not a measured level-15 bias.
- The decision uses point estimates (with the extension near the limit), not a confidence requirement.
- 0.1 LSB is not covered.

## Record (after the freeze)

### Run
- Program check before the first freeze (no files written): an energy computation and a Monte Carlo job of the S4j U at ff85_v198 in the same process failed with a KeyError, because the energy models hold only the stored V_Y* of the inverters and the Monte Carlo needs the full inverter characterization; the code now keeps separate models for the two uses. The recomputed worst-case E' of the S4j U and M equal the S4j values exactly (1405.2949, 1393.0963 fJ), and the level-15 model value of the Monte Carlo equals the S4j c15 (0.0485 at ff85_v198).
- First freeze and smoke run results/S4me_20261202_0210_smoke (02:10:34-02:12:10): the model-only replay used up the smoke limit of 6 rows with energy (14 rows, as a whole batch of 12 was computed), so the smoke run stopped before any Monte Carlo. The code then skipped the replay in smoke runs, the smoke limit became 8 rows, and the protocol line on the smoke run was updated; second freeze 02:12:42.
- Second smoke run results/S4me_20261202_0212_smoke (02:12:42-02:14:10): 8 rows with energy, 16 records of 10 instances at 2 cell-points (first chunk, extension, next band point), smoke budget reached; decide: R2e pass, R1e and R3e fail as expected in a smoke run (replay skipped, energy of the S4j M not computed), model c15 difference 0. Its 38 hashes and those of the three run_info files of the main run equal the frozen files; the first smoke run differs in the three S4me files only.
- Main run results/S4me_20261202_0214: init 02:14:26; run 02:14:33-03:10:25 (3348 s, two processes): energies of 49 rows (02:14-02:19; the model-only replay and the first U rows of the search), 9 Monte Carlo rounds (02:19-03:10) with 28 more rows of energy before rounds 5 and 8; decide 03:10:47.
- 46 records of 1000 instances at 7 cell-points; 77 rows with energy; 7 of the 60 cell-points of the budget used. Upper-branch parts took 167 s on average, lower-branch parts 73 s. Caches are written to a temporary file and renamed.

### Corrections
- The protocol says the files were frozen before the smoke run and mentions one smoke run; there were two, and the plan was frozen again after the first (see Run). The second smoke run fails R1e and R3e by construction (the replay is skipped, so the S4j energies are missing); the protocol does not say so.
- The code docstring says Monte Carlo runs at every point of the band; config, protocol and code stop at the first point that does not pass. The row decisions are the same.
- R3e compares the model value of the first part of the first chunk per branch with the S4j c15; the plan says every simulated cell and point. The model arrays of all 46 records are identical within each cell, point and branch, so the result is the same.
- Energies are computed in batches ahead of the search (8 U, 12 M rows): 77 rows, of which the replay and the search needed 38. Cost only.
- The hashes cover 38 files but not the whole import chain (S4m_level15.py, S4l_window.py, S4_cell_system.py, S4c_cell_system.py, S4e_cell_system.py, P0_codesign_probe.py, E3b_upper_branch.py, src/pcm_acam/*.py and the PVT model library). Audit A: these files equal the hashes recorded in the S4j and S4mc run_info files and are older than the run.
- Not triggered: R2e does not flag NaN; a branch with no valid instance would count as a share of 0; row keys use 6 significant digits (no collisions in the 25 spaces); a group without U is reported as failing, a case the protocol does not define.
- The post hoc run wrote a bytecode cache file to experiments/__pycache__/ (ignored by .gitignore, not delivered).

### Decisions
- Checks: R1e (the model-only replay gives the S4j U and M in all 20 groups), R2e (46 records; nominal switching point within 1.4e-13 V; no invalid instances) and R3e (worst-case E' of the S4j selections reproduced with difference 0; model c15 at the 7 cell-points equal to the S4j c15, difference 0) pass.
- D1 W15_ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF: ratio 0.621 at 0.2 and 0.3 LSB with the linear read (S4j 0.601). D2 W15_JOINT_HOLDS_UNDER_MC_SIGNOFF: 0.621 for both targets at all nine grid points.
- Selections (all 20 groups): U D 0.3 V k24 INV_Sn8 2.0576/0.7348, input remap, 21.245 um2, E' 1403.7 fJ (model c15 above 5 % only at ff85_v198, 5.68 %); M D 0.3 V k4 INV_Sx2 0.84/1, input remap, 13.185 um2, E' 1393.1 fJ, model c15 at most 3.12 % (the S4j M).
- Monte Carlo, deciding branch, pooled (first chunk / extension; model; Wilson 95 %), all at ff85_v198 for U:
  - U k24 INV_Sn8 (21.245 um2), upper: 387 of 8000 = 4.84 % (4.55 % / 4.93 %; 5.68 %; 4.39-5.33 %): pass.
  - U k28 INV_Sn4 (20.503 um2), upper: 436 of 8000 = 5.45 % (5.05 % / 5.58 %; 5.79 %; 4.97-5.97 %): fail.
  - U k24 INV_Sn4 (19.052 um2) 6.80 % of 2000 (7.01 %; 5.78-7.99 %), k28 INV_Sn2 (19.201) 7.80 % (7.96 %; 6.70-9.06 %), k20 INV_Sn8 (19.755) 6.50 % (7.30 %; 5.50-7.67 %), k32 INV_Sn2 (20.622) 6.65 % (7.05 %; 5.64-7.83 %): fail.
  - M D 0.2 V k4 INV_Sn2 0.84/2 (13.173 um2, model 5.0-5.5 % at all 25 points), ffm40, lower: 471 of 8000 = 5.89 % (5.50 % / 6.02 %; 5.52 %; 5.39-6.42 %): fail.
- Model against Monte Carlo at the 7 cell-points: 6 agree; the selected U fails in the model and passes in Monte Carlo.

### Post hoc (outside the plan)
- experiments/S4me_posthoc.py (posthoc.json). Model minus Monte Carlo at level 15: U 12 of 12 branches positive (+0.16 to +0.90 pp, mean +0.53; level 14 in S4mc and S4md: +0.11 to +2.10 pp, mean +0.84); M 2 of 2 negative (-0.37 pp lower branch, -0.25 pp upper branch, one rejected cell at one point).
- Reversals (band points without a decided Monte Carlo from the model): if U k24 INV_Sn8 failed at ff85_v198, U would be the S4j U and the ratio 0.601; if U k28 INV_Sn4 passed, U would be 20.503 um2 with the same M and the ratio 0.643. Interval rules on all instances: pass only if the Wilson upper bound is below 5 %: 0.601; fail only if the lower bound is above 5 %: 0.643.

### Audit (two independent reviews, each finding checked)
- Both reproduce the selections, ratios, checks and both decisions in all 20 groups from the stored data with their own code; audit B wrote its numbers before opening decision.json and matched all branch counts, shares, Wilson bounds and model values. Audit A rebuilt the pools, checked the check order, band, cutoff, decision rule, pooling and search (no row selected while a smaller or equal-area row is undecided; every candidate up to the selected area has its energy; the 7 simulated cell-points are exactly those the search needed), the 46 seeds, the hardware and point of every job, and the counts (46 records, 77 energy rows, 9 rounds); it re-ran two stored parts (counts identical at all 16 levels) and recomputed the energy of 4 rows at all 25 points with SPICE (difference 0), and listed nine differences from the S4j decide phase, none with an effect on this run (intended clipping rule; M searched up to the area of U; tie order; limit arithmetic; pre-filtered pools; one model per point and use; filter order; same 6400 feasible rows; S4j variants outside the plan). The repository was not modified by the audits.
- Findings that change the reading, taken into the post hoc section and the reading: the selected U passes with 387 of 8000 (13 instances below the limit) and the next smaller U fails with 436 of 8000 (36 above), both inside their Wilson intervals; reversing either, or either interval rule, gives 0.601 or 0.643, the M is unchanged in both cases (caps 1405.3 and 1402.9 fJ), and the extensions alone give the same decisions (4.93 %, 5.58 %, 6.02 %); reversing the selected U reaches two unsimulated band rows (21.413 um2, model 7.83 %; 21.717 um2, 6.96 %) that fail by the model; the M is bound by the energy cap (margin 0.75 %, 0.87 % in S4j; the nearest excluded M, 12.275 um2, is 0.92 % above it); the selected U relies on the model at its other 24 points (next highest 4.84 % at ff85) and the M at all 25 (at most 3.12 %); the 12 U comparisons are all at ff85_v198 and 10 rest on 2000 instances; the M bias comes from one rejected cell at one point and is not significant (z -1.4 and -0.9); the parts are homogeneous (chi-square 14.1 on 21 df, p 0.87), and in all three extended branches the first chunk lies below its extension.
- Statement-level corrections in my draft interpretation: "less biased than at level 14" holds for the means only (U +0.53 against +0.84 pp; the ranges overlap); "energies reproduced exactly" refers to the two S4j rows, the other 75 energies have no stored reference.

### Reading
- With the top-level clipping signed off by Monte Carlo near the limit, the 25-point comparison with all 16 levels programmed gives 0.621 instead of 0.601 at 0.2 and 0.3 LSB for every read: the baseline shrinks by 3.1 % and the co-design, bound by the energy cap, is unchanged. Every reversal of a near-limit decision and both interval rules stay within 0.601-0.643, far below 0.80; a looser energy cap would lower the ratio (12.275 um2 M: 0.578).
- At level 15 the clipping model is still conservative for the baseline (12 of 12 comparisons, mean +0.53 pp against +0.84 pp at level 14), on one point only; for the co-design the one cell simulated was slightly underestimated, without significance. The level-14 ratios of S4md (0.753-0.785) are not affected.
