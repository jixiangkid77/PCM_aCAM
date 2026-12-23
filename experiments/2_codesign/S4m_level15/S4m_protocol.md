# S4m protocol: sizing for the highest threshold level that carries information

Frozen before the first phase. The plan is `experiments/S4m_config.json` and the code is `experiments/S4m_level15.py` (it reuses the S4l evaluator at shift 0, i.e. the S4j cost model, spaces with D <= 0.3 V, guards, rules and 25 PVT points at the E4 window).

## Why
Thresholds are quantized as theta_j = j / 15 including theta_15 = 1, and test inputs are clipped to [0, 1] (`src/pcm_acam/trees.py`). A level-15 upper bound (x <= 1) is always true and a level-15 lower bound (x > 1) never true, already in the ideal 4-bit CAM. A compiler can therefore leave level-15 upper bounds as wildcards and drop rows with a level-15 lower bound without changing the ideal function. Every selection since S4b was sized by the clipping probability at level 15 (margin ln(25/22.5) = 0.105). With level 15 not programmed (W14), the highest programmed level is 14 (21.17 uS, margin 0.166). This is a real and free remedy of the clipping constraint for both designs, unlike the S4k trim (ideal) and the S4l window shift (cost not modelled). The point was raised by a manuscript review.

## Rules (W14)
- Design error e14: max over the two branches of the rms of the per-level law error over levels 0-14 (upper branch with the shared-data-line residual at the input remap).
- Programmability c14: max over the two branches of the clipping probability at level 14; limit 0.05.
- Energy and area unchanged (level 15 holds about 1 % of the bounds).
- tt: U e14 <= 1.10 guard r*, M e14 <= guard r*, M with E' <= E'(U*), smallest area, ties by E'.
- 25 points: the S4j main worst-case rules with (e14, c14) at every point, E' cap and ties by the maximum over the points; linear PCM and the nonlinear supply-node correction (V0_ref 1 V, beta 0) restricted to levels 0-14.

## Checks
- R1m_a: the tt space reproduces the S4l shift-0 space (e_cell, c15, energy, area, nonlinear e_cell within 1e-12, all rows), and e_cell recomputed from the per-level errors equals the cost-model e_cell.
- R1m_b: every row evaluated at a PVT point reproduces the S4j space row of that point where it exists.
- R1m_c: the tt selection with (e_cell, c15, 0.05) equals the S4l shift-0 selection at 0.1/0.2/0.3 LSB.

## Criteria
- M1 (tt), M2 (25 points, linear), M3 (25 points, nonlinear): at 0.2 and 0.3 LSB, area ratio M/U <= 0.80 with E'(M) <= E'(U). Decisions TT_ADVANTAGE_W14_<targets> / PVT_ADVANTAGE_W14_<targets> / NL_ADVANTAGE_W14_<targets> (or _NONE).
- Reported: 0.1 LSB; binding constraint and worst points; tt selections for clipping limits 0.01/0.05/0.10 with (e_cell, c15) and (e14, c14); level-15 occupancy.
- Decisions only if R1m_a, R1m_b and R1m_c pass.

## Known before the freeze
- Level-15 occupancy (S4g hist_all): about 1 % of the bounds of each branch.
- Program check (three rows of the tt space, not selected cells; values compared with S4l only for consistency): e_cell and c15 equal the S4l space; for these rows c14 was about 5-10 times smaller than c15 (0.061 -> 0.0056, 0.104 -> 0.012, 0.416 -> 0.342) and e14 3-6 % below e_cell. No selection with W14 was computed.
- S4l: the window shift (level-15 margin up to 0.198) raised the 25-point ratio to 0.806; S4k: an ideal trim for the baseline only gave 1.05 / 1.47.

## Limitations stated in advance
- As S4j/S4l: design model, isothermal, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation.
- The wildcard bypass and the removal of dead rows are assumed free; energy keeps level 15.
- Only the E4 encoding theta_j = j / 15 with level 15 removed; other encodings (e.g. (j + 1/2) / 16) are not evaluated.

## Record (after the freeze)

### Run
- Freeze: config, code and protocol before init 04:37:26 (results/S4m_20261130_0437). tt 04:37:27-05:08:04 (6706 rows); pvt linear 05:08:15-05:22:10 and pvt nonlinear 05:08:15-06:20:10 in two parallel processes; decide 06:20:16-06:20:58. The same 22 hashes in all five phases.
- Program check before the freeze: three tt rows evaluated in a scratch session (values listed above); nothing written to results.

### Corrections
- Known before: the upper-branch total of the S4g occupancy is 356000, not 360820; the level-15 share is 1.084 % (decision.json). The lower-branch figure (3620 of 360800, 1.003 %) is correct.
- decision.json M1-M3 tuples are (target, ratio, energy_ok); the pass flag is in tt_selection.json and pvt_*.json.

### Decisions
- Checks: R1m_a (6706 rows, difference 0; e_cell from the per-level errors within 2.2e-16), R1m_b (651 linear and 2221 nonlinear PVT rows, difference 0), R1m_c (3 of 3) pass.
- M1 TT_ADVANTAGE_W14_0.2: 0.751 / 0.795 / 0.843 at 0.1 / 0.2 / 0.3 LSB (U 15.22 / 11.38 / 11.38 um2, M 11.43 / 9.05 / 9.59 um2).
- M2 PVT_ADVANTAGE_W14_0.2_0.3: 1.491 / 0.705 / 0.732 (U 16.02 / 13.10 / 13.10, M 23.89 / 9.23 / 9.59 um2).
- M3 NL_ADVANTAGE_W14_0.2_0.3: 0.564 / 0.761 / 0.732 (U at 0.1 LSB dac_remap k 144, 57.32 um2; at 0.2 LSB dac_remap k 20 D 0.2 V, 16.26 um2; M 32.31 / 12.38 / 9.59 um2).
- Reported tt sensitivity (area ratios 0.1 / 0.2 / 0.3 LSB): c15 rule with clip limit 0.01: 0.490 / 0.528 / 0.443; 0.05: 0.672 / 0.548 / 0.680 (= S4l); 0.10: 0.736 / 0.689 / 0.731. W14 with 0.01: 0.736 / 0.599 / 0.637; 0.05: 0.751 / 0.795 / 0.843; 0.10: 0.751 / 0.938 / 0.627.

### Audit (two independent reviews, each finding checked)
- Both reproduce every selection and decision; plan conformance, hashes and the lazy PVT evaluation are correct (the tt pre-filter is necessary because tt27 is one of the 25 points). The wildcard / dead-row argument holds for both branches; level 0 is not degenerate.
- M1 at 0.2 LSB rests on an energy tie: M (dac_remap, k 16, INV_M, 9.047 um2) 2850.235 fJ against the cap 2850.598 fJ (margin 0.36 fJ); the next M row (9.141 um2) gives 0.8035. The frozen energy still averages over 16 levels (uniform, so level 15 carries 1/16 of the cells, not 1 %); with the energy over levels 0-14 (SPICE recomputation by audit A) U falls to 2700.85 fJ and every M row below 0.8 A(U) exceeds the cap, so M1 at 0.2 would fail. The plan's reason for keeping level 15 in the energy (occupancy 1 %) confused workload occupancy with the uniform-input energy model.
- M1 at 0.3 LSB is set by the U tie-break: two U rows of 11.377 um2 (dac_remap 1106.5 fJ, supply 2850.6 fJ); the lower-energy one sets the M cap; with the other the ratio would be 0.695.
- Binding constraints: U is clipping-bound at tt and over the 25 points (error-only U 8.64 / 7.47 um2 at tt); M is energy-cap-bound at tt (uncapped 5.46 / 4.13 um2) and partly over the 25 points (nonlinear 0.2 LSB uncapped ratio <= 0.568; linear 0.3 LSB <= 0.705). The plan's reported "binding constraint" field was not written by the code.
- The tt verdict depends non-monotonically on the clip limit (above), through the node switch of U and the energy cap.
- c14 and e14 at the PVT points are not regression-checked (R1m_b compares e_cell, c15, energy and area); from the S4j spaces the error side is certifiable for most selected rows but not for linear M at 0.2 LSB and nonlinear U at 0.2 LSB; clipping cannot be certified from earlier data (all selected rows have c15 0.07-0.165). Minimality over the 25 points was not recomputed independently (stopped after one hour).
- The margin interpretation is partial: with a linear read the W14 ratios lie between the S4l fixed-shift ratios of neighbouring margin, but the nonlinear 0.2 LSB ratio (0.761) lies outside the S4l nonlinear range (0.597-0.692), and W14 also removes the level-15 error (e14 up to 24 % below e_cell). The data support: the top-level margin sets the clipping-bound baseline; the co-design sits near a 9.2-9.6 um2 floor set by error or the energy cap.
- Minor: hashes() does not cover the E4/E3b/P0/S4g/S4h configs, the model libraries and the S4j/S4l reference files (R1m_a/b reproduce their values); R1m_b would not detect a feasibility mismatch; the guards were calibrated on 16 levels.

### Reading
- With level 15 not programmed (functionally exact for this encoding; bypass and row removal assumed free), the 25-point advantage at 0.2/0.3 LSB holds at 0.70-0.76 (0.60 with level 15 programmed); at tt it is not robust (energy tie at 0.2 LSB, tie-break at 0.3 LSB); at 0.1 LSB the baseline wins with a linear read.
