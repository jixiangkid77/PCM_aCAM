# S4md protocol: Monte Carlo sign-off of the level-14 clipping

Frozen before init. The plan is `experiments/S4md_config.json` and the code is `experiments/S4md_mc_signoff.py` (it reuses the S4m evaluator and rules and the S4mc Monte Carlo procedure).

## Why
S4mc confirmed the S4m level-14 selections under the frozen model rules, but its Monte Carlo showed that the result depends on the clipping model near the 5 % limit:
1. The model is conservative for the uniformly upsized cells (U): model above the measured share in 14 of 14 comparisons, by 0.11-2.10 pp. U is clipping-bound, so U may be oversized.
2. For the co-design cells (M) the differences have both signs (-0.86 to +0.66 pp); the selected 0.3 LSB M measured 5.65 % at ff, -40 C (model 4.79 %), and it was simulated only there and at tt27.
3. The rejected-cell rule tested the largest smaller baseline, not the ones closest to the limit; one of them (12.31 um2) measured 4.30 % (model 5.22 %), another (12.26 um2, model up to 6.30 %) was not simulated.

## What is done
- Groups: linear and nonlinear read, 0.2 and 0.3 LSB (the groups in which the co-design has the advantage).
- Clipping sign-off of a row: Monte Carlo of threshold-verify programming (S4mc procedure, both branches) at every point where the model is close to the limit - for U where the model c14 exceeds 5 % (the model is conservative for U), for M where it exceeds 4 % - and the model elsewhere. 2000 instances per branch; a branch whose Wilson 95 % interval contains 5 % is extended by 6000 instances; the point passes if the larger branch share is at most 5 %. Rows with model c14 above 8 % (U) or 6 % (M) at any point fail without simulation.
- Selections as in S4m (W14): U = smallest area meeting the error limit (1.10 r*) and the clipping sign-off at all 25 points (ties: lowest worst-case E'); M = the same with the limit r* and the energy cap E'(M) <= E'(U), searched up to the area of U.
- Pools: U rows with error at tt within the limit, c14 at tt at most 8 % and area not above the S4m selection; M rows with error at tt within the limit and c14 at tt at most 6 %.
- Rows are evaluated at the 25 points when first needed (the whole U pool and the M pool up to the S4m M selection first, for check R1d); Monte Carlo runs in rounds on two processes until every group is decided, each new chunk split into parts of at most 1000 instances (the seed carries the part index). S4mc measurements count as the first 2000 instances of their cell and point.

## Checks
- R1d: the same selection code with the model only reproduces the S4m selections of the four groups.
- R2d: every new Monte Carlo record has its nominal switching point within 1e-6 V of the model and at most 1 % invalid instances.
- R3d: every row evaluated here reproduces the S4m tt space at tt27 (8 quantities, 1e-12); the 26 S4mc Monte Carlo records are loaded.

## Criteria
- D1: ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF if A(M)/A(U) <= 0.80 in all four groups; otherwise ADVANTAGE_FAILS_UNDER_MC_SIGNOFF_<groups> (a group without M up to the area of U fails); INCOMPLETE if the budget of 60 simulated cell-points stops the search.
- Reported: selections and ratios against S4m; for every simulated cell and point, the model decision against the Monte Carlo decision.
- Decisions only if R1d, R2d and R3d pass.

## Known before the freeze
- S4m and S4mc results, audits and the S4mc post hoc analysis (with the 26 S4mc measurements in place of the model the ratios become 0.750 / 0.750 / 0.761 / 0.750).
- Model profiles of the selected cells, pool sizes and the smaller U rows that fail only by model clipping (listed in the config).
- A smoke run (nonlinear 0.2 LSB, 20 instances, at most 3 new rows and 2 simulated cell-points) checks the code; its folder is kept with the suffix _smoke.

## Limitations stated in advance
- As S4m: design model for the errors, isothermal points, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation.
- Monte Carlo covers clipping only; points outside the band and rows beyond the cutoffs rely on the model and on the S4mc bias range; one seed stream per cell, point, branch and chunk.
- The decision uses point estimates (with the extension near the limit), not a confidence requirement.
- 0.1 LSB is not covered.

## Record (after the freeze)

### Run
- Smoke runs. results/S4md_20261201_2320_smoke (23:20:37-23:24:42) ran an earlier version of config, code and protocol without parts: one process stayed idle while the other simulated the slower upper branch. The parts were then added (monte_carlo.part_size 1000 and parts, the part index as last seed element, smoke.part_size, longest jobs first), and results/S4md_20261201_2326_smoke (23:26:19-23:30:10; 1 new row, 10 records of 10 instances at 2 cell-points, smoke budget reached; decide: checks pass, INCOMPLETE) ran the frozen files. Its 34 hashes and those of run_info_init and run_info_run of the main run equal the frozen files; the first smoke run differs in the three S4md files only. With a first chunk of 20 instances, the smoke run combined an S4mc record (2000 instances, stored as part 0 of the first chunk) with one new part of 10 (D 0.2 V k20 INV_S at ff85_v198: 2010 instances); in the main run (first chunk 2000) every S4mc record is the whole first chunk, and no new first-chunk record exists at the 13 S4mc cell-points.
- Main run results/S4md_20261201_2330: init 23:30:31; run 23:30:37-01:27:13 (6996 s, two processes): 16 rows evaluated first (the U pools and the M pools up to the S4m M areas, 23:30-00:04), 8 Monte Carlo rounds (00:04-01:03:55), then 12 M rows after the S4m 0.3 LSB M failed (01:03:55-01:27:13); decide 01:27:50; post hoc after the audits.
- 50 new records of 1000 instances at 7 cell-points (5 new, 2 extended from S4mc), 28 rows evaluated; 7 of the 60 cell-points of the budget used. Upper-branch parts took 175 s on average, lower-branch parts 74 s.
- The caches (eval_new.json, mc.json) are rewritten in place after every row or record, not atomically; a validated copy was kept outside the repository during the run and was not needed. decide.stdout and posthoc.stdout are console copies.

### Corrections
- decision.json compares the model with the Monte Carlo decision only where the Monte Carlo decision is complete (16 cell-points). The S4mc cell-points of the rejected U cells k12 / INV_S (12.307 um2; 4.30 % of 2000, Wilson 95 % 3.50-5.28 %) and k8 / INV_Sn4 (12.680 um2; 5.85 %, 4.90-6.97 %) at ff85_v198 would need the extension under the S4md rule; the search never reached them, so they are undecided and left out. The plan asks for every simulated cell and point.
- The decide phase writes no run_info, although the config asks for hashes in every phase. After decide, the 34 hashed files equal the frozen values, and no repository file was newer than decide.log.
- The protocol says Monte Carlo runs "at every point" of the band; config and code stop at the first point that does not pass. The row decisions are the same.
- Rows are evaluated in batches ahead of the search (8 U, 12 M). After round 8, 12 M rows were evaluated; only the supply-node row at 9.626 um2 was needed, the other 11 (9.646-10.209 um2) lie above the selection. Of the 28 rows, 17 were needed (16 for R1d, 1 for the search). Cost only.
- Not triggered: a group without U counts as decided in the run phase but gives INCOMPLETE in decide, and the protocol does not define the case; R3d would not flag NaN, and the Monte Carlo index would overwrite a duplicate (point, branch, chunk, part) key (none occur: 13 S4mc cell-points x 2 branches, no NaN); the hashes do not cover the 25 S4mc eval_<point>.csv files and the PVT model library, as in S4mc (audit A: the S4mc rows on the search path and the 28 new rows equal the S4j spaces at all 25 points, and eval_row reproduces eval_<point>.csv).

### Decisions
- Checks: R1d (the model-only replay gives the S4m U and M rows of all four groups), R2d (50 records; nominal switching point within 5.9e-14 V of the model; no invalid instances) and R3d (28 rows equal the S4m tt space at tt27, difference 0; 26 S4mc records loaded) pass.
- D1 ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF. Area ratio M/U (S4m in brackets): linear read 0.753 (0.705) at 0.2 LSB and 0.785 (0.732) at 0.3 LSB; nonlinear read 0.761 (0.761) and 0.785 (0.732).
- Selections: U D 0.3 V k10 INV_Sn2 1.3282/0.4743, 12.258 um2, at linear 0.2 LSB (supply, E' 3072.0 fJ) and at linear and nonlinear 0.3 LSB (input remap, 1420.7 fJ); M D 0.3 V k1 INV_S 0.84/1, 9.233 um2, at linear 0.2 LSB (unchanged); M D 0.2 V k2 INV_S 0.42/2, 9.626 um2, at 0.3 LSB with both reads (E' 1168.4 fJ; model at most 3.86 % (sf85), 3.62 % at ffm40, no band point, not simulated); nonlinear 0.2 LSB unchanged (U D 0.2 V k20 INV_Sn2, 16.259 um2; M D 0.15 V k4 INV_S 0.84/2, 12.376 um2).
- Monte Carlo, deciding branch, pooled (first chunk / extension; model; Wilson 95 %):
  - U k10 INV_Sn2 (12.258 um2), upper branch: ff85_v198 389 of 8000 = 4.86 % (4.65 % / 4.93 %; 6.30 %; 4.41-5.36 %), ff85 4.28 % (5.35 % / 3.92 %; 5.54 %; 3.85-4.74 %), sf85 4.28 % (5.20 % / 3.97 %; 5.23 %; 3.85-4.74 %): pass. Lower branch 1.65-2.05 % of 2000.
  - U D 0.3 V k10 INV_S (11.462 um2) at ff85_v198 6.75 % of 2000 (7.26 %; 5.73-7.93 %) and U D 0.15 V k20 INV_Sn2 (16.259 um2) at ff85_v198 6.65 % (7.71 %; 5.64-7.83 %): fail.
  - M D 0.2 V k2 INV_S 0.84/1 (S4m 0.3 LSB M, 9.593 um2), ffm40, lower branch: 402 of 8000 = 5.03 % (5.65 % / 4.82 %; 4.79 %; 4.57-5.53 %): fail by two instances.
  - M D 0.15 V k4 INV_S 0.84/2 (nonlinear 0.2 LSB M), ff85_v198, upper branch: 360 of 8000 = 4.50 % (4.55 % / 4.48 %; 4.44 %; 4.07-4.98 %): pass.
- Model against Monte Carlo at the 16 decided cell-points: 12 agree. Seven of the 16 are not band points (tt27 and points far from the limit); at the 9 band points the decisions differ at 4, and these 4 decide the selections: the three band points of U k10 INV_Sn2 (model fail, Monte Carlo pass) and M k2 0.84/1 at ffm40 (model pass, Monte Carlo fail).

### Post hoc (outside the plan)
- experiments/S4md_posthoc.py (posthoc.json). Model minus Monte Carlo over all S4mc and S4md branches, pooled where extended: U 24 of 24 positive (+0.11 to +2.10 pp; the 10 new branches +0.52 to +1.44 pp); M 7 positive and 5 negative (-0.23 to +0.66 pp; the S4mc value of -0.86 pp at the M ffm40 point is -0.23 pp with 8000 instances).
- Against S4m, the U at 0.2 and 0.3 LSB is 6.45 % smaller and the 0.3 LSB M 0.34 % larger. The 9.233 um2 M stays excluded at 0.3 LSB by the energy cap (1439.6 fJ against 1420.7 fJ of the new U; 1417.9 fJ for the S4m U); it misses the cap by 18.9 fJ (1.3 %) and would give 0.753. The S4mc post hoc estimate of 0.750 assumed the U k12 / INV_S (12.307 um2, 1455.1 fJ), whose cap admits it.
- Near-limit decisions reversed, other points without a decided Monte Carlo from the model or, where S4mc simulated them, from its first 2000 instances: if M k2 0.84/1 passed at ffm40 (its other 17 band points, model 4.30-4.78 %, by the model), the 0.3 LSB ratio would be 0.783; if U k10 INV_Sn2 failed at ff85_v198, the 0.2 / 0.3 LSB selections move to the U of 13.104 um2 (model: 0.705 / 0.735) or 12.307 um2 (first chunk: 0.750 / 0.750). Interval rules on all instances of a simulated point, model elsewhere: pass only if the Wilson upper bound is below 5 %: 0.705 / 0.735 / 0.761 / 0.735; fail only if the lower bound is above 5 %: 0.753 / 0.783 / 0.761 / 0.783. The frozen point-estimate rule gives the highest 0.3 LSB ratio, and D1 holds under all variants.
- Over-dispersion: the shares of the 1000-instance parts (with the S4mc records as one part) are not quite homogeneous (chi-square 56.5 on 40 df, p = 0.04), mainly because the first chunks at ff85 and sf85 (5.35 % and 5.20 %) exceed their extensions (3.92 % and 3.97 %; z = 2.7 and 2.4). A chunk is extended only when its interval contains 5 %, so the first chunk of an extended point is biased towards the limit; in the pooled share it carries a quarter of the weight. The M decision at ffm40 rests on two instances, and its extension alone gives 4.82 %.

### Audit (two independent reviews, each finding checked)
- Both reproduce the selections, ratios, checks and D1 from the stored caches with their own code; audit B wrote its numbers before opening decision.json and matched all 32 branch shares and Wilson bounds. Audit A rebuilt the pools, checked the band, cutoff, decision and pooling rules, the search (a pending row blocks its area level, no E' ties, cap from U, M up to the area of U), the 50 seeds, the hardware and point of every job (model values at levels 13-15 equal the evaluated rows) and the counts (28 rows, 50 records in log, cache, run_info and decision.json), and re-ran two stored parts (counts identical at all 16 levels). The repository was unchanged by both audits.
- Findings that change the reading, taken into the post hoc section and the reading: the two decisive Monte Carlo results lie inside their Wilson intervals (margins of 11 and 2 instances), and both go against the co-design; the rule variants and reversals (audit A, enumerating the outcomes of every unsimulated cell the search would then need: 0.705-0.785 in every group); the selected 0.3 LSB M was not simulated, its 0.84/1 sibling measured 5.03 % at ffm40 where its own model is 3.62 %, and with the largest M under-prediction seen (0.86 pp, S4mc first chunk) it stays below 5 %; D1 would fail at 0.3 LSB only for an M above 9.807 um2; the 0.3 LSB ratio depends on the energy cap; the nonlinear 0.2 LSB M passes with an upper bound of 4.98 %, and its reversal cannot be evaluated (152 M rows between 12.38 and 16.26 um2 are not evaluated; an M of at most 13.01 um2 would keep the ratio at 0.80 or below); the over-dispersion of the parts.
- Documentation findings: the two undecided cell-points, the missing run_info of decide, the wording "at every point", the batches of rows evaluated ahead, the first smoke run and the smoke code path, and the latent issues listed under Corrections. Statement-level corrections in my draft interpretation: the 8000 instances refer to the deciding (upper) branch only, and a reversal through the 12.680 um2 U (0.728) is reachable only if its ff85_v198 extension and its six unsimulated band points (model 5.43-6.99 %) all passed.

### Reading
- With the level-14 clipping signed off by Monte Carlo wherever the model is near the limit, the co-design needs 0.753-0.785 of the baseline's area at 0.2 and 0.3 LSB with both reads, and the frozen 0.80 criterion holds. The ratios are higher than the model-only 0.705-0.761 because the model is conservative for the baseline, which is clipping-bound: the baseline shrinks by 6.5 % at 0.2 and 0.3 LSB, while the co-design changes by at most 0.3 %.
- The margin to the criterion is 0.015 at 0.3 LSB. The two decisions that set it lie inside their 95 % intervals, but every other outcome, and both interval rules, give a lower ratio (0.705-0.783); the result also rests on the energy cap, which excludes the 9.233 um2 M by 1.3 %.
- Points outside the band (including the selected 0.3 LSB M, 0.14 pp below it) and rows beyond the cutoffs rely on the model; for the baseline the model was conservative in all 24 comparisons, for the co-design it erred by -0.23 to +0.66 pp.
