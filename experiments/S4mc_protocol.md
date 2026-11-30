# S4mc protocol: completion of the S4m checks

Frozen before init. The plan is `experiments/S4mc_config.json` and the code is `experiments/S4mc_check.py` (it reuses the S4m evaluator and rules and the S4j Monte Carlo procedure).

## Why
The two S4m audits left two checks unfinished:
1. Minimality of the 25-point selections. S4m evaluated rows lazily (point by point, stopping at the first failure); the level-14 values of the smaller rows at the PVT points were not stored, so the selections could not be verified from the records (one audit's own re-evaluation stopped after an hour).
2. Programmability at the PVT points. The level-14 clipping model decides the baseline and partly the co-design, but clipping had been checked by Monte Carlo only at tt (level 15, earlier cells); at the deciding PVT points neither the clipping nor the ordering of clipping over the levels was checked (the other audit's model check stopped at a time limit).

## What is done
- Candidates: for each variant (linear, nonlinear), target (0.1, 0.2, 0.3 LSB) and family (U, M), every S4m tt row that meets the W14 rule at tt and is not larger than the S4m selection (main set 0.2/0.3 LSB: 118 rows; low set 0.1 LSB: 279; 387 distinct).
- Exhaustive evaluation: every candidate at every one of the 25 points (no early stop), with e14, e14_nl, c13, c14, c15, the level of the largest model clipping among levels 0-14, and E'. One CSV per point.
- Selections recomputed from these values by a routine written for this check (rules as S4m: limits, c14 <= 0.05, energy cap and ties on the largest E' over the points).
- Monte Carlo of threshold-verify programming (2000 instances per branch, PDK mismatch of divider, pull-down and inverter; shared data line for the upper bound): the selected 0.2/0.3 LSB cells at their worst-clipping point and at tt27, and, for each selection, the largest smaller candidate that fails only by clipping, at its worst-clipping point.

## Checks
- R1c: at tt27 every candidate reproduces the S4m tt space (8 quantities, 1e-12).
- R2c: Monte Carlo nominal switching point equal to the model within 1e-6 V; non-finite conductances <= 1 %.
- R3c: recomputed selected rows reproduce the S4m worst-case quantities and worst points (1e-9).

## Criteria
- N1: recomputed selections equal the S4m selections at 0.2 and 0.3 LSB, linear and nonlinear: MINIMALITY_CONFIRMED / MINIMALITY_FAILS_<groups> (0.1 LSB reported).
- N2: for every selected row and point, the model clipping of levels 0-14 is largest at level 14: TOP_LEVEL_BINDS / TOP_LEVEL_FAILS (counts over all rows reported).
- N3: |c14 model - c14 MC| <= max(1.5 pp, 25 % of the MC value) for every branch: CLIP_MODEL_HOLDS_AT_PVT / CLIP_MODEL_FAILS_AT_PVT_<n>.
- N4: selected cells: Wilson 95 % lower bound of the measured c14 (larger branch) <= 0.05; rejected cells: upper bound >= 0.05: CLIP_DECISIONS_CONSISTENT / CLIP_DECISIONS_INCONSISTENT_<cells>.
- Decisions only if R1c and R2c pass (N1 also needs R3c or a differing selection).

## Known before the freeze
- S4m selections, worst points and audit findings; candidate counts; S4j Monte Carlo run times.
- A smoke run (two rows at tt27, 20 instances) checks the code; its folder is kept with the suffix _smoke.

## Limitations stated in advance
- As S4m: design model, isothermal, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation.
- The Monte Carlo covers clipping at programming only (not the drift errors); one seed per cell and point.

## Record (after the freeze)

### Run
- Freeze: config, code and protocol before the smoke run (00:18:09, results/S4mc_20261201_0018_smoke: two rows at tt27, 20 instances; R1c difference 0). The same 27 hashes appear in the smoke run and in all eight run_info files of the main run (results/S4mc_20261201_0019), and they equal the frozen files.
- init 00:19:43 (387 rows). eval 0:13 00:19:51-01:31:08 and mc selected 00:19:51-01:40:04 ran in parallel; eval 13:25 01:31:14-02:39:34. To use the idle core, the last points were also started in separate processes (23:25 02:12:22-02:23:05; 22:23 02:25:06-02:30:46). A point is skipped if its CSV exists, and each CSV is written to a temporary file and then renamed, so the main process skipped the three points written by the other processes and no point was computed twice (its run_info still lists all twelve points). mc rejected 02:39:51-02:58:38 (3 jobs, 1127 s); decide 02:58:53-02:58:54.
- Extra files in the run folder: mc_rejected.stdout and decide.stdout (console copies of the logs) and posthoc_measured_clip.json (post hoc, below).

### Corrections
- Gate wording: the protocol says N1 also needs "R3c or a differing selection", the config says N1 needs R3c; the code follows the protocol. No effect: R3c passed without differences.
- R2c is implemented as "NaN conductances <= 1 %". An instance whose switching point reaches V_SL (conductance +inf) counts as valid and clipped, as in the model (P_clip = 1 for delta >= D). No effect: the invalid fraction is 0 in all 26 branches.
- The smaller-row counts in decision.json include only rows feasible at all points (nonlinear 0.1 LSB M: 218 instead of 220; the two rows are infeasible at ten points and also fail the error limit and the energy cap). The failure categories overlap.
- The roles of a Monte Carlo row name only the groups that created the job. The rejected cell k12 / INV_S is listed for nonlinear 0.3 LSB only, but the same hardware also fails only by clipping at linear 0.2 LSB (supply row) and linear 0.3 LSB (both rows).

### Decisions
- Checks: R1c (387 rows, difference 0 in all eight quantities), R2c (nominal switching points within 4.1e-12 V; invalid fraction 0) and R3c (the selected rows reproduce the S4m worst-case quantities and worst points exactly) pass.
- N1 MINIMALITY_CONFIRMED: the recomputed 25-point selections equal the S4m selections in all six groups; area ratios 1.491 / 0.705 / 0.732 (linear read) and 0.564 / 0.761 / 0.732 (nonlinear read) at 0.1 / 0.2 / 0.3 LSB. In the four 0.2 / 0.3 LSB groups every smaller U fails by clipping (two also by error), and every smaller M fails by the energy cap, by clipping or by error: U is clipping-bound and M energy-cap-bound.
- N2 TOP_LEVEL_BINDS: level 14 carries the largest model clipping of levels 0-14 at all 9655 feasible row-points (387 rows x 25 points; 20 row-points are infeasible: two nonlinear 0.1 LSB M rows at ten points).
- N3 CLIP_MODEL_FAILS_AT_PVT_1: 25 of 26 comparisons within max(1.5 pp, 25 %). The exception is in the conservative direction: the upper branch of the rejected U cell D 0.3 V, k 8, INV_Sn4, 1.1879/0.4243 at ff85_v198, model 7.95 %, measured 5.85 % (its lower branch: +1.48 pp, just inside).
- N4 CLIP_DECISIONS_CONSISTENT: 13 of 13 cell-points. Level-14 clipping of the larger branch, measured (model; Wilson 95 %):
  - selected, worst point: M D 0.15 V k4 INV_S 0.84/2 (nonlinear 0.2 LSB) 4.55 % at ff85_v198 (4.44 %; 3.72-5.55 %); M D 0.2 V k2 INV_S 0.84/1 (0.3 LSB, both reads) 5.65 % at ffm40 (4.79 %; 4.72-6.75 %); M D 0.3 V k1 INV_S 0.84/1 (linear 0.2 LSB) 3.90 % at ffm40 (3.69 %; 3.14-4.84 %); U D 0.2 V k20 INV_Sn2 (nonlinear 0.2 LSB) 4.00 % at ff85_v198 (4.45 %; 3.23-4.95 %); U D 0.3 V k12 INV_Sn2 (0.2 / 0.3 LSB) 3.10 % at ff85_v198 (4.23 %; 2.43-3.95 %); at tt27 all cells 3.45 % or less.
  - rejected, worst point ff85_v198: U D 0.2 V k20 INV_S (15.46 um2) 6.15 % (6.74 %; 5.18-7.29 %); U D 0.3 V k12 INV_S (12.31 um2) 4.30 % (5.22 %; 3.50-5.28 %); U D 0.3 V k8 INV_Sn4 (12.68 um2) 5.85 % (7.95 %; 4.90-6.97 %).

### Post hoc (outside the plan)
- Model minus measured level-14 clipping: U 14 of 14 positive (+0.11 to +2.10 pp; 8 of 14 beyond 1.96 binomial standard errors of the measured share; sign test p = 6e-5); M 7 positive and 5 negative (-0.86 to +0.66 pp; |z| 1.7 or less). The clipping model is conservative for the uniformly upsized cells; for the co-design cells no bias is resolved, and at the binding point of the 0.3 LSB M it under-predicts by 0.86 pp.
- Two cells lie on the other side of the limit as point estimates, neither significantly: the selected 0.3 LSB M (5.65 % at ffm40; the model gives more than 4 % at 18 points and 4.78 % at sfm40, which was not simulated) and the rejected U k12 / INV_S (4.30 % at ff85_v198, its only point above 5 % in the model; 4.58 % or less elsewhere).
- experiments/S4mc_posthoc_measured_clip.py (posthoc_measured_clip.json): the measured shares replace the model for the simulated cells and points; the rules are otherwise frozen. With the U values (or all values) substituted, U becomes k12 / INV_S, 12.307 um2, at linear 0.2, linear 0.3 and nonlinear 0.3 LSB; at 0.3 LSB its worst-case E' (1455.1 fJ) raises the energy cap and admits M D 0.3 V k1 (9.233 um2), so all three ratios become 0.750; nonlinear 0.2 LSB stays 0.761 and 0.1 LSB is unchanged. With only the M values substituted, the 0.3 LSB M lies above the evaluated rows and is not determined.
- Coverage: the rejected-cell rule tests the largest smaller row, not the one closest to the limit. U D 0.3 V k10 / INV_Sn2 (12.259 um2; model above 5 % at ff85, sf85 and ff85_v198, at most 6.30 %) was not simulated. If it were programmable, the ratios would be 0.753 at linear 0.2 LSB and 0.783 at 0.3 LSB (energy cap 1420.7 fJ, so the 0.3 LSB result would rest on the M D 0.2 V k2 cell measured at 5.65 %).

### Audit (two independent reviews, each finding checked)
- Both reproduce the four decisions, the selections, the worst points, the Wilson intervals and the rejected cells. Audit A reproduced two stored Monte Carlo branches exactly with its own code (counts identical at all 16 levels), checked the procedure against the clipping model and against E4 row_model.program_targets (same physics; E4 counts non-finite conductances as clipped), ran a DC spot check of the programmed branches, and confirmed the hashes. Audit B rebuilt the candidate set from the S4m tt space (identical, 387 rows) and wrote its numbers before opening decision.json.
- Findings that change the reading, taken into the post hoc section: the one-sided model bias for U; the two point estimates on the other side of the limit; N4 only tests that a decision is not contradicted (at the simulated points 3 of 5 selected cells are below 5 % and 1 of 3 rejected cells above 5 % at 95 %); only the worst model point and tt27 were simulated; the coverage of the rejected-cell rule; with a smaller U the energy cap changes, so M must be re-selected (0.750, not 9.593/12.307 = 0.780).
- N2 is close to a property of the model (the model clipping never decreases with the level); the measured counts are also largest at level 14 among levels 0-14 in all 26 branches.
- Documentation findings: gate wording, R2c definition, smaller-row counts and roles (Corrections); the Monte Carlo hardware key includes the family (no effect); the R1c, R3c and N2 comparisons would not flag NaN (none occur); hashes() does not cover all upstream configs and the PVT model library, as in S4m (the library matches its manifest, and the eval values equal the S4j spaces at all 25 points); recompute() differs from S4m select in three ways without effect (area spread over the points 0; smallest area gap between candidates 5.9e-4 um2).
- Inherited, not new: minimality holds under the S4m energy definition (16-level average) and within the S4m tt space; the linear 0.3 LSB ratio depends on the U tie-break (0.705 with the other equal-area U).

### Reading
- Under the frozen rules the S4m level-14 selections and ratios stand: they are minimal over the 25 points, level 14 binds, and the measured clipping contradicts no decision at 95 %.
- The clipping model is conservative for the baseline, whose area is clipping-bound. With the measured clipping where it was simulated, the ratios at 0.2 / 0.3 LSB would be 0.750-0.761 instead of 0.705-0.761, and an untested baseline row could raise the 0.3 LSB ratio to 0.78. Every determined case stays below 0.80, but at 0.3 LSB the margin to the criterion is within the uncertainty of the clipping model.
