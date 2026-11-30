# S4c protocol: co-design with the shared-data-line offset in the programmability model

Frozen before the design phase. Plan: `experiments/S4c_config.json`; code: `experiments/S4c_cell_system.py` (it imports the S4b cost model, system jobs and bootstrap from `experiments/S4b_cell_system.py` and the S4 instrument builder and checks, all unchanged).

## Why
S4b gave CONFIRMED_TIGHT (area M/U 0.30 at 0.1 LSB and 0.70 at 0.2 LSB at no more energy). An independent audit found that its programmability model leaves out the shared-data-line offset of the upper branch. E4 programs both bounds at the target voltage of the lower nominal curve. The upper divider sits at V_DS = V_Y* instead of V_sw, so its programmed conductance is higher by I_up,0(V_t) / (G D). As measured, the 0.2 LSB cell M_r020 clips 9.7 % of its top-level upper bounds, against the 5 % limit it was selected under.

A post hoc model with the offset matched the measured upper-branch clipping of all 11 S4b cells. With it:
- the 0.1 LSB selection is unchanged (M_r010);
- the 0.2 and 0.3 LSB selections become cells with a longer upper divider than the lower one. These cells have not been evaluated in the system.

That post hoc model was written after seeing the S4b counts, so its agreement with them is not a test. S4c freezes it, evaluates the new cells, and tests the model on them.

## Design phase
- The S4b cell space and U sweep are used as stored: error, residual, area, E' and lower-branch clipping.
- Two quantities are computed here:
  - the upper-branch clipping with the offset term;
  - a residual-aware B4 error, i.e. the S4b proxy, with the residual added in quadrature to the upper branch for the input remap.
- U follows the S4b rule, so the U cells are the S4b U cells. Their corrected clipping is reported, together with the smallest U that meets the limit.
- M: the smallest area that meets the error target, corrected top-level clipping <= 5 % for both branches, and E' <= E'(U). N and B4 follow the same rule with their own error.
- A design equal to an S4b cell reuses the S4b results. Only new designs get instruments and system runs.
- Checks before use:
  - R1c: reproduction of the post hoc clipping and selections, and of the S4b B4 error.
  - C_clip_c: agreement with the S4b counts (66 comparisons; >= 90 % overall and >= 90 % at level 15). This is a consistency check only.

## Instruments and system
- As S4b: 2000 instances per (pull-down, inverter) group, the E4 draws, and checks C1-C4 and C6.
- R0c: pools of geometries also built in S4b must be identical to the stored S4b pools.
- System: E5.4 as 300 single-seed units with the same unit order as S4b, plus per-level counts under uniform drift.
- Bootstrap: as S4b, using the same weights for S4b and S4c cells.

## Criteria
- R1c, R0c, R2, units, C_clip_c, instrument checks, E5 C5.
- K1: the laws hold in the system for the new cells (as S4b).
- K2: M(0.1) and M(0.2) stay within 1.10 r* on all bounds, under uniform drift at 1 y.
- K3 at 0.1 and 0.2 LSB: area ratio <= 0.80, E'(M) <= E'(U), and with PCM noise the upper end of the 95 % interval of rms(M) - rms(U) <= 0.02 LSB.
- K4: the residual-aware B4 is worse than M at 0.1 or 0.2 LSB, and never meets the target with >= 10 % less area.
- K5: at the top level of both branches, the measured clipped share of M(0.1) and M(0.2) is consistent with <= 5 %, i.e. the Wilson 95 % lower bound is <= 0.05. M_r010's counts were known before this plan: lower branch 184 of 3620 (5.08 %), upper branch 4.66 %.
- K6: the independent test of the corrected model, on the new cells, at levels 13-15 of both branches. Pass requires >= 90 % of the comparisons within max(3 pp, 25 %), and every level-15 comparison of an M cell within that tolerance.
- Decision:
  - CONFIRMED if everything passes. The area gain at 0.1 and 0.2 LSB then holds with measured programmability.
  - CONFIRMED_0.1 if the checks pass and every 0.1 LSB criterion passes, but K1, K6 or a 0.2 LSB criterion fails.
  - Otherwise NOT CONFIRMED.
- 0.3 LSB is report only: the post hoc selection gives an area ratio of 1.02.

## Limitations stated in advance
- tt corner, 27 °C only.
- Bound errors only: no match-line crosstalk or accuracy.
- Replica mismatch and DAC quantization are excluded.
- Static energy only, with inputs uniform on [0, 1].
- Area is a footprint proxy.
- The offset model covers the input map from the lower nominal curve that E4 uses. Another map choice (for example a map from the mean of both curves) would change both the offset and the residual; it is not explored here.

## Record (added after the run; nothing above was changed)

### Runs
- Design phase: `results/S4c_20261126_1703` (2026-11-26 17:03-17:10 JST); config sha256 319ca92e..., protocol 90664444..., code 8a029d8a...; cells.json ed8428d9.... R1c passed (differences 0), C_clip_c 66 of 66. New cells: Mc_r020, Nc_r020, B4c_r020, Mc_r030; reused from S4b: M_r010 (M, N and B4 at 0.1 LSB), U_r010, U_r020, U_r030.
- Smoke runs (40 instances; iris and wine, one split, two device seeds; program check only): `instrument_smoke/`, `system_smoke/`. The decide phase was tried on a scratch copy outside the repository, with the smoke accumulators tiled to the 300 S4b units so that the bootstrap code ran; its values were not interpreted.
- Instrument phase 17:13-17:34 (groups k16_INV_S and k8_INV_S, 2000 instances); R0c passed for both groups (k8_INV_S 39 arrays, k16_INV_S 69 arrays, differences 0).
- System phase: the first run (started 17:34) was stopped by the time limit of the background job after two of four cells (Mc_r020, B4c_r020), before checks.json and the curves of all cells were written. Its folder was moved out of results/ unchanged and the phase was run again 17:43-17:57 with the same code. The two cells finished in both runs are identical: e54_curves.csv and per_unit.npz byte for byte (Mc_r020 also unclipped.json); B4c_r020 unclipped.json differs in one rms value in the 17th significant digit (summation order of the parallel level jobs).
- Decide phase 17:57.

### Changes before any result
- After the smoke runs and before the full instrument phase: the decide phase divided by the number of top-level bounds, which can be zero in a smoke run (ZeroDivisionError on the scratch copy). K5 now reports NaN and fails when that number is zero. Only phase_decide changed; the design phase (code 8a029d8a...) was not rerun. The instrument, system and decide phases ran with code 8994880d....

### Outcome
- Passed: R1c, R0c, R2, units, C_clip_c, instrument checks, E5 C5, K1 (16 of 16 rows on the new cells), K5 (M_r010 5.08 % / 4.66 %, Wilson lower bounds 4.41 % / 4.04 %; Mc_r020 0 / 0; Mc_r030 4.06 % / 0) and K6 (24 of 24, all level-15 rows).
- Failed: K2 at 0.2 LSB (Mc_r020 upper bound 0.231 LSB on all bounds, above 0.22; law prediction 0.209, +10.8 %); K3 at 0.2 LSB (area 0.77 and E' 719 against 721 fJ pass, but with PCM noise the upper bound is 2.021 LSB against 1.450 for U_r020); K4 at 0.1 LSB (the residual-aware B4 selects M_r010 itself). K4 as a whole passes (B4c_r020 misses at 0.2 LSB: 0.380 LSB).
- Decision: NOT CONFIRMED. CONFIRMED_0.1 is also not reached, because K4 at 0.1 LSB fails: with the programmability limit and the energy cap, a designer who does not model re-exposure (but knows the residual) selects the same cell.

### Findings of an independent audit of the code and outputs (after the run)
- The decision and every reported number were reproduced (selections, C_clip_c, K1-K6, bootstrap bounds with an independent resampler to 1e-4 LSB). No error that changes a verdict.
- The new cells have an upper divider weaker than the lower one, so the upper PCM is programmed at about 0.53-0.59 of the target conductance (off = -0.52 to -0.64; checked by programming the stored pools as E4 does: the median ratio equals exp(off) to three decimals). Clipping disappears, but the cost model charges nothing for the lower conductance window. With PCM noise the upper-bound rms is 0.95 LSB at t0 and 2.02 LSB at 1 y (U_r020: 0.66 and 1.45), also at the ideal node, so this is not a re-exposure effect. At 0.2 and 0.3 LSB no cell with equal dividers, and none with off > -0.1, meets error, clipping limit and energy cap: the mixed geometry is forced by the constraints.
- The upper-branch law is taken at the offset-free point (current G D). At the real operating current, G D exp(off), the random error of the mixed cells is 35-60 % larger per level (Mc_r020 level 15: 0.192 against 0.143 LSB; with a map from the upper nominal curve the instrument gives 0.146, i.e. the law is right for an offset-free map). With the instrument values the design error of Mc_r020 is about 0.224 LSB, not 0.194, so it would not have met its guard. This is why K2 fails at 0.2 LSB. K1 absorbs it: the four chosen-node upper rows of the new cells are +6 % to +11 %, all of the same sign, against within 1 % for the equal-divider S4b cells. The B4 proxy and the resistive part of E' use the same offset-free point (E' of these cells is overestimated, which is conservative for M).
- At 0.1 LSB the selection is decided by the clipping limit and the energy cap: 117 cells meet the error target, 28 also meet the clipping limit, 6 also meet the cap; M_r010 is the smallest of the M set, of the N set and of the B4 set, and at every target the M feasible set is a subset of the B4 set. M_r010 has 0.073 LSB predicted error against 0.100, and 4.65 % / 4.69 % predicted clipping against 5 %.
- The cap comes from U cells that clip 8.7 %, 12.9 % and 18.3 % of their top-level upper bounds; no U up to k = 256 meets the limit. Without the cap the selections change (post hoc: 11.8 um2 at 0.1 LSB, 7.2 um2 at 0.2 LSB).
- K6 is a weak test of the offset term near the limit: its informative rows are the lower branch (unchanged model); the upper rows compare about 0 with 0. It shows that the S4b model is wrong on these cells (4.6-12.6 % predicted at level 15, 0 measured) and that the correction has the right sign and size.
- The Wilson bound treats the 3620 / 3860 top-level bounds as independent, but they are drawn from one pool of 2000 instances over repeated forests; the interval is too narrow.
- Tolerances differ between criteria (K1 15 %, K2 10 %, guard 1.0 for the input remap), so a cell selected at 97 % of its target can pass K1 and fail K2.
- The code hash changed between the design phase (8a029d8a...) and the later phases (8994880d...); the change is the K5 guard described above (decide phase only). The earlier file version is not stored, so this cannot be checked from the repository; cells.json is unchanged across phases.
- Latent hazard without effect here: the top-level clipping is max(lower, upper); a NaN upper value would let a cell pass. cell_space_c.csv has no NaN values.

### Post hoc analyses (not part of the decision)
- `experiments/S4c_posthoc_noise_offset.py` -> `results/S4c_posthoc_noise_20261126_1800`: for the cells with different dividers the upper-bound rms with PCM noise, relative to equal-divider cells, follows (programmed conductance scale)^-0.64 (t0 and 1 y ideal; 7 mixed cells); the slope ratio of the two nominal curves (1.00-1.15) does not explain it. The PCM programming and read noise do not scale in proportion to G, so a lower programmed conductance gives a larger input-referred error. In the PCM model used (src/pcm_acam/pcm_model.py, from AIHWKit) the programming sigma is a quadratic in G/g_max with a constant term (0.26 uS at G = 0), and the relative read-noise sigma scales as (G/g_max)^-0.65; the fitted exponent -0.64 matches the read-noise exponent.
- `experiments/S4c_posthoc_predictor_accuracy.py` -> `results/S4c_posthoc_predictor_20261126_1805`: design-time prediction against the system (all bounds, unif, 1 y). Equal-divider cells except the calibration cell P1: laws within 4.6 % (mean +1.3 %); static-mismatch proxy calibrated on P1 -61 % on average (max 62 %); proxy with residual -48 % on average. Mixed cells: laws -16 % to +18 %.
- Figures: `experiments/S4c_figures.py` -> `figures/S4c_noise_offset` (presentation only).

### Correction (added 2026-11-26 after the S4d audit)
- The statements above that no U up to k = 256 meets the 5 % clipping limit hold for D = 0.2 V, the D of the S4b/S4c U rule. With D = 0.3 V, U with INV_S meets the limit (25.3 um2 at 0.2 LSB, 64.7 um2 at 0.1 LSB; results/S4d_20261126_1844/ustar_space.csv).
