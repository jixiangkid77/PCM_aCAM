# S4n protocol: forest-system confirmation of the selections at their worst PVT points

Frozen before the smoke run. The plan is `experiments/S4n_config.json` and the code is `experiments/S4n_system_pvt.py`. The code reuses the E4 pool procedure and cell model (`CellModel`, `pcm_states`, `forest_state`), the E5 forest set and PCM setup, the S4j model at a PVT point and the S4m evaluator.

## Why
The 25-point selections rest on the design model for the bound errors. That model consists of the first-order laws of both branches and the shared-data-line residual, evaluated at every point. The selections are:
- S4md, level 15 not programmed (W14): ratios 0.753 / 0.785 (linear read, 0.2 / 0.3 LSB) and 0.761 / 0.785 (nonlinear read).
- S4me, all 16 levels programmed (W15): ratio 0.621.

What has been tested so far:
1. Clipping, by Monte Carlo near the limit (S4mc, S4md, S4me).
2. The error laws, by transistor Monte Carlo per branch at PVT points (S4j J1: 16 of 16 within 15 %). This covered the S4j cells only, without the shared data line.
3. The forest system, i.e. the E4 pools of both branch types and the E5.4 bound errors over 300 forests, at tt only (S4 to S4g).

The selected cells sit close to their error limits at their worst points:
- Five of the eight selected cell-nodes have a model error / limit ratio of 0.94 to 0.99.
- The baselines selected by S4md and S4me were never simulated for errors.

## What is done
**Cells.** Every U and M selection of S4md (W14, four groups) and S4me (W15, 20 groups). This gives 8 cell-nodes on 7 hardware cells; the hardware is defined by the pull-down, the inverter and the divider W/L.

**Points.** Each cell-node gets three points:
- tt27;
- the point of its largest model error relative to its limit;
- the point of its largest model clipping at the top programmed level.

Every cell-node is then evaluated at all points of its hardware. From the stored model values (read while writing this plan) this gives 20 instruments:
- k10 INV_Sn2 1.3282/0.4743 (W14 U, supply and remap): tt27, ff85_v198, sf27_v198.
- k1 INV_S 0.84/1 (W14 M, 0.2 LSB): tt27, ffm40, sf85.
- k2 INV_S 0.42/2 (W14 M, 0.3 LSB): tt27, sf85.
- k20 INV_Sn2 1.8783/0.6708 (W14 U, nonlinear 0.2 LSB): tt27, ff85_v198, sf27_v198.
- k4 INV_S 0.84/2 (W14 M, nonlinear 0.2 LSB): tt27, sf85, ff85_v198.
- k24 INV_Sn8 2.0576/0.7348 (W15 U): tt27, ff85_v198, sf27_v198.
- k4 INV_Sx2 0.84/1 (W15 M): tt27, ffm40, sf85.

**Pools.** The E4 procedure for the two branch types of the 6T2M cell (L6T, UINV):
- 2000 instances;
- the E4 mismatch draws, so the same instances appear at every point;
- built by SPICE with the S4j corner library, the point's temperature and the point's VDD.

**Cell level.** Each instance is evaluated at each of the 16 levels:
1. Threshold-verify programming at the point.
2. Uniform drift to 1 year, with a_hat = a.
3. Compensation at the cell's node.

From this:
- The per-level rms is taken over unclipped instances with |e| <= 15 LSB.
- e_sys is the maximum over the two branch types of the rms over the encoded levels (W14: 0-14; W15: 0-15). It is the counterpart of the model's e14 / e_cell.
- 95 % intervals come from 2000 bootstrap replicates of the instances.

**Forest level.** 5 datasets x 3 splits x 20 device seeds (the E5.4 set).
- W14 encoding: a constraint at theta = 1 is digital. An upper bound becomes a wildcard; a row with a lower bound there never matches.
- Two conditions at 1 year: uniform drift, and AIHWKit PCM noise with the replica a_hat.
- The forest rms of the unclipped analog bounds is compared with the occupancy-weighted model.
- The accuracy loss from bound violations is reported.

**Model.** The per-level values of both branches are recomputed at each point with the S4m evaluator (the S4j model at window shift 0). The shared-data-line residual is included at the remap node.

## Checks
- **R0n**: reproduction at tt27, in two parts.
  - The pools equal the stored S4e and S4g pools of the same hardware within the S4 R0 tolerances.
  - The unclipped statistics of the stored cells S4g Ustar5g_r005 and S4e Mstare_r020 at 1 year (both nodes) equal the stored system output.
- **R1n**: the nominal switching points of the pools equal the model's within 1e-6 V, and a(1 y) equals the E4 factor.
- **R2n**: the recomputed model values equal the stored S4mc / S4md / S4j values within 1e-9.
- **N5**: the W14 encoding gives the predictions of the quantized tree traversal for every forest, and all inputs lie in [0, 1].

## Criteria
All comparisons use the tolerance |model - system| <= max(0.15 system, 0.02 LSB), the S4j J1 tolerance.

- **D1**: the system value of every cell-node, point and branch meets the tolerance against the model value.
  - Pass: MODEL_HOLDS_AT_WORST_POINTS.
  - Otherwise: MODEL_FAILS_AT_<n>_OF_<m>.
- **D2**: e_sys of every cell-node at every point is at most the smallest limit of its roles.
  - Pass: SELECTIONS_HOLD_IN_SYSTEM.
  - Otherwise: SELECTIONS_EXCEED_LIMIT_<list>, with e_sys / limit and its bootstrap interval.
  - A cell-node that exceeds its limit leaves the ratio of its groups unconfirmed at that point. S4n does not re-select.
- **D3**: the forest rms (uniform drift) meets the tolerance against the occupancy-weighted model for every cell-node, point and type.
  - Pass: FOREST_AGREES_WITH_MODEL.
  - Otherwise: FOREST_DIFFERS_<n>_OF_<m>.
- **D4**: wherever stored Monte Carlo records exist, the clipped share of the pools at the top level does not differ from the stored share at the two-sided 1 % level (two-proportion z test), for both branches.
  - Pass: CLIPPING_CONSISTENT_WITH_MC.
  - Otherwise: CLIPPING_INCONSISTENT_<list>.
- **Gate**: decisions only if R0n, R1n, R2n and N5 pass.

## Known before the freeze
**Earlier results.**
- The S4md and S4me results and the model profiles of the selected cells (config `known_before`).
- S4j J1.
- The S4 to S4g system results.

**Pre-freeze program checks.** These runs are not results.
1. Pool builder: at tt27 with 40 instances it reproduced the first 41 instances of the stored S4g k24 INV_Sn8 and S4e k2 INV_S pools.
   - L6T exactly.
   - UINV switching points within 4e-12 V (inverter netlists of different length).
   - Nominal switching points equal to the model.
2. Forest statistics: on the stored S4e instrument (k2 INV_S 0.42/2, tt) they reproduced the stored S4e system output of Mstare_r020, for both nodes and all 300 forests.
   - Counts and level histograms equal.
   - rms within 2.2e-16 relative.
3. Timing run on the same stored S4e pools (tt, 2000 instances), for the 0.3 LSB M (D 0.2 V, remap, W14):
   - The cell-level e_sys was 0.150 LSB; the model e14 at tt27 is 0.149.
   - For 30 forests: accuracy loss -0.16 pp (uniform drift) and 2.0 pp (PCM noise).
   - Runtime about 0.1 s per forest.
   - These values were seen before the freeze.

**Smoke run.** One W14 and one W15 cell, 20 instances, 2 points per cell, 2 forests. It checks the code, and its folder is kept with the suffix _smoke.

## Limitations stated in advance
- **Isothermal.** Programming and read at the same point, no PCM temperature dependence and no aging. Non-isothermal operation is S4p.
- **Points.** Only tt27 and the worst error and clipping points of each cell-node are covered, not all 25 points.
- **Sampling.** There is one pool of 2000 instances per point; the bootstrap standard error of e_sys is about 1.5 %. D2 uses the point estimate; the interval is reported.
- **PCM nonlinearity.** It is not modelled in the system. The selected remap-node cells are unaffected, and the selected supply-node cell is a linear-read selection.
- **Accuracy.** No match-line crosstalk, sense amplifier or DAC quantization. The accuracy loss comes from bound violations only.
- **Tolerance.** The 15 % / 0.02 LSB tolerance is wider than the margin of several cells to their limits; D2 tests the limit directly.

## Record (after the freeze)

### Run
- Program checks before the freeze (no files written to results): the pool builder at tt27 with 40 instances, the forest statistics on the stored S4e instrument and a timing run (see "Known before the freeze").
- Freeze 16:22:02 (config 1fe58f1c..., code 4ad67138..., protocol 6c0f9287...).
- Smoke run results/S4n_20261202_1622_smoke (16:22:10-16:22:40): 2 cell-nodes, 4 pools of 20 instances, 2 forests; all phases ran, R0n (first 21 instances), R1n, R2n and N5 pass; the decisions of a 20-instance smoke run are not interpreted.
- Main run results/S4n_20261202_1624: init 16:24:53; build 16:24:59-17:38:35 (4416 s, two processes; 20 pools of 2000 instances, 343-529 s each, one of 1062 s while the S4o and S4p smoke runs shared the processors); system 17:38:45-17:43:46 (25 jobs: 23 cell-node-points and the two stored-cell reproductions, 300 forests each); decide 17:43:48.
- The 140 hashes of run_info_init equal those of the build, system and decide phases and of the smoke run; no hashed file changed. The run folder holds 80 MB (20 pools of about 4 MB).

### Corrections
- R0n: decision.json gives the rms of the stored cells as equal "within 2.2e-16 relative" (computed as |a/b - 1|); the exact relative difference is 3.2e-16 (2 ulp, upper branch of Ustar5g_r005 at the remap node). The check passes either way.
- The pool builder caps the coarse window of the divider curves at the point's VDD, whereas E4 caps it at 1.8 V; at the 1.98 V points the window reaches 1.98 V. The data lines used lie at 0.49-1.06 V, so no value changes, but the docstring "same compression as E4" is not exact there.
- N5 passes on all 15 forests, but only the three digits forests contain constraints at theta = 1 (374, of which 181 lower bounds), so only they test the W14 handling.
- R1n compares the a(1 y) of the pools with the same function of E4; that part is not an independent test.

### Decisions
- Checks: R0n (both tt27 pools equal the stored S4e k2 INV_S and S4g k24 INV_Sn8 pools, difference 0 in v_sp, coarse grid, nominal curve and dln; the unclipped statistics of S4g Ustar5g_r005 and S4e Mstare_r020 at 1 year reproduced for both nodes with equal counts and level histograms, rms within 2 ulp), R1n (nominal switching points within 1.6e-12 V of the model; a(1 y) equal), R2n (recomputed model values equal the stored ones, difference 0 over 199 values) and N5 (15 forests, 0 differences, inputs in [0, 1]) pass.
- D1 MODEL_HOLDS_AT_WORST_POINTS: 46 of 46 (8 cell-nodes, 23 cell-node-points, 2 branch types); model / system 0.978-1.029 (lower branch 0.996-1.029, mean 1.012; upper branch 0.978-1.012, mean 0.998); at most 0.19 of the tolerance used; largest per-level deviation 6.0 % (level 14 of the W14 k10 baseline at ff85_v198).
- D2 SELECTIONS_HOLD_IN_SYSTEM (point estimates, as defined in the plan): 23 of 23; e_sys / limit at most 0.987 (W14 nonlinear 0.2 LSB baseline k20 at sf27_v198, bootstrap 95 % 0.966-1.016; 0.979 at tt27, 0.957-1.008), 0.971 (W14 linear 0.2 LSB co-design k1 at sf85, 0.940-1.002), 0.953 (W15 baseline at sf27_v198, 0.933-0.983), 0.951 (W15 co-design at sf85, 0.929-0.983).
- D3 FOREST_AGREES_WITH_MODEL: 46 of 46; occupancy-weighted model / forest rms 0.977-1.025; 351,933-360,760 unclipped analog bounds per comparison, no extreme bound, at most 0.06 % of the analog bounds clipped.
- D4 CLIPPING_CONSISTENT_WITH_MC: 16 of 16 comparisons at the 8 cell-points with stored records (smallest p = 0.27); e.g. W15 baseline at ff85_v198, upper branch, level 15: pool 5.10 % of 2000, stored 4.84 % of 8000.
- Reported: with AIHWKit PCM noise at 1 year 1.42-1.45 LSB rms (rms without |e| > 15 LSB), P(|e| > 1 LSB) 0.44-0.46; accuracy loss from bound violations 2.35-2.89 pp (uniform drift alone -0.32 to -0.05 pp).

### Audit (two independent reviews, each finding checked)
- Reproduction: review B recomputed D1-D4, R0n, R2n and N5 from the stored files with its own code, writing its numbers down before opening decision.json and tables.md: 0 disagreements. Review A reproduced all 23 e_sys values and bootstrap intervals with its own orchestration of the row-model primitives (difference 0) and with an independent interpolation and inversion path (at most 1.4e-10 LSB per instance), the forest statistics from the cell-level error matrices, the stored accuracy rows (difference 0) and all 16 D4 p-values. Pool builder, corner library, temperature and VDD of every SPICE call, cell-level physics (map of the nominal lower divider, V_SL,nom = V_sp,nom + D, g_max, a_hat = a, node settings), W14 masks and digital thresholds, bootstrap and decision rules agree with E4, the config and the protocol.
- D2 is a pass on point estimates. At three cell-points the bootstrap interval contains the limit (k20 at sf27_v198 and tt27, k1 at sf85), so these margins are not resolved at 2000 instances; all points use the same instances, so the intervals are correlated. For the co-design k1 at sf85 the margin is smaller in the system (0.971) than in the model (0.957), because its upper branch is 1.4 % above the model.
- The system statistic excludes clipped instances, the model counts all instances. Evaluating the clipped instances as if unclipped raises e_sys / limit by at most 0.012 (k10 at ff85_v198: 0.864 to 0.875; k20 at sf27_v198: 0.987 to 0.991; W15 k24 at sf27_v198: 0.953 to 0.959; k1 at sf85 unchanged; checked with my own script). This explains most of the model's excess at the top level (k10 upper branch, level 14, ff85_v198: model / system 1.060 to 0.999). No decision changes.
- Model bias by branch and family (B): the model is high for the lower branch (mean +1.2 %; U cells +0.6 to +2.9 %, M cells -0.4 to +1.4 %), high for the upper branch of the U cells (0 to +1.2 %) and low for the upper branch of every M cell (-0.3 to -2.2 %, largest at ffm40). The earlier wording "unbiased for the upper branch" is replaced accordingly.
- D3 is not independent of D1: the forest bounds draw from the same 2000 instances, so the forest rms equals the occupancy-weighted cell-level rms. All hardware cells and points use the same E4 draws; the 46 D1 and 23 D2 comparisons are correlated confirmations.
- The draws of the stored Monte Carlo records are independent of the pools (S4mc seeds [20261201, ...] against the E4 stream [20261017, 5]; checked on the first six instances at ffm40, whose switching points differ). Three exact equalities of the top-level counts (78 / 78, 57 / 57, 35 / 35) are therefore coincidences.
- Clipping near the limit (B): the pools exceed 5 % at the top level for the two baselines at ff85_v198 (W14 k10 upper branch 5.30 %, 106 of 2000, Wilson 4.40-6.37 %; W15 k24 5.10 %, 4.22-6.15 %); pooled with the stored records (10,000 instances) 4.95 % (4.54-5.39 %) and 4.89 % (4.48-5.33 %). The two co-design cells without stored records stay below the co-design band: k2 0.42/2 at sf85 3.90 % (model 3.86 %), k4 INV_Sx2 at ffm40 3.20 % (model 3.12 %). For the U cells the pools' clipping is at or below the model at every point (A).
- Coverage of the checks (A): R0n exercises only the W15 uniform-drift forest path at tt27, not the cell-level statistics, the bootstrap, the W14 mask, the PCM-noise path or the accuracy; R2n compares scalar values from the same evaluator. The reproductions of both reviews cover these paths.
- Silent-failure paths that did not fire (A): Python max ignores a NaN in second position, a NaN p-value would count as consistent, and D4 has no coverage assertion. All 46 branch values are finite, and the 16 D4 comparisons cover every stored record at the S4n points; the co-design cells k2 0.42/2 and k4 INV_Sx2 have no stored records.
- program_targets gives G = 0 without the clipping flag to an instance with V_sp >= V_SL,nom, whereas mc_clip counts it as clipped; this needs a deviation of D (more than 7 sigma) and did not occur.
- The PCM-noise condition uses the E4 read-noise draws, not those of E5.4, so its values are not numerically comparable with stored E5.4 outputs.
- Accuracy (A and B, checked with my own script): under uniform drift the mean loss is -0.32 to -0.05 pp (a small gain), but single datasets lose up to 1.37 pp (digits) and 0.43 pp (breast_cancer) and single forests up to 4.07 pp. The W14 cells lose more on digits than the W15 cells because of the encoding, not the cells: with the same cell and errors (W15 baseline at tt27), W15 handling gives -0.31 pp and W14 handling -0.10 pp, all of the difference in digits (+0.10 against +1.19 pp), the only dataset with level-15 bounds. Analog errors on level-15 bounds reopen, for inputs at 1.0, branches that the 4-bit quantization had cut, which moves those predictions toward the unquantized forest. Losses are therefore not comparable between the encodings.
- Points (B): the worst points are those of the model. Nine unsimulated points of the k20 baseline have model ratios 0.974-0.993 (sf27 and sf27_v162 0.993, ff27 0.990) and three of the W15 baseline 0.956-0.959; their system values were not simulated. S4n does not test minimality or the area ratios.
- Statement checks (B): the other statements of the draft (checks, D1, D3, D4, PCM-noise rms, the reading for the paper) were confirmed with the deciding numbers.

### Reading
- At tt27 and at the worst error and clipping points of all eight S4md / S4me cell-nodes, the forest system confirms the design model including the shared-data-line residual: 46 of 46 within the J1 tolerance, model / system 0.978-1.029.
- Every selected cell meets its limit at these points as a point estimate (largest 0.987); three cell-points are within the sampling uncertainty of 2000 instances.
- The pools' top-level clipping agrees with the Monte Carlo sign-off (16 of 16); the two near-limit baseline decisions remain near the limit (pooled 4.95 % and 4.89 %).
- With PCM noise all cells are at 1.42-1.45 LSB after one year, as the tt cells of S4 to S4g.
- For the paper: the eight cells selected over 25 points with the Monte Carlo clipping sign-off, built as 2000-instance pools at tt and at their worst points and evaluated in the forest systems, matched the design model with the residual within 3 % (46 of 46), met their limits (largest 0.987, three cell-points within the sampling uncertainty), and their top-level clipping agreed with the Monte Carlo records (16 of 16).
