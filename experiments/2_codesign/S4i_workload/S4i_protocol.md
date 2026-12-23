# S4i protocol: occupancy-weighted sign-off per workload and across workloads

Frozen before the design phase. The plan is `experiments/S4i_config.json` and the code is `experiments/S4i_workload.py`. The space, cost model and selection rules are those of S4g (D <= 0.3 V, tt, 27 C; the model class of S4h at tt, 27 C, which reproduced the S4g space exactly in S4h). The instrument and system phases of `experiments/S4g_cell_system.py` are run unchanged on the new cells.

## Why
S4g: the re-exposure laws weighted by the threshold-level occupancy reproduce the system error within about 1 % and allow a 22 % smaller cell at 0.05 LSB (Mw*). Both S4g audits: the occupancy came from the same pooled workload (five datasets) that the system evaluates. In an aCAM tree accelerator the thresholds are fixed when the forest is trained, before the cells are programmed, so the deployed workload's occupancy is available at programming time; the cell itself is designed earlier. Three questions follow.
1. **Per-workload accuracy:** are the weighted laws accurate for each dataset separately (not only pooled)?
2. **Own-workload sign-off:** does a cell signed off with a dataset's own occupancy meet the target on that dataset?
3. **Transfer:** does a sign-off made with the pooled occupancy of the other four datasets meet the target on the held-out one?

## Data
- Per-dataset occupancy h_all_d: histogram of the 16 threshold levels of all bounds of the dataset over its 3 splits and 20 device seeds, per bound type. The five histograms sum exactly to the S4g hist_all (checked before the freeze, repeated as R1i (a)).
- Per-dataset system error of a cell: rms over all bounds of the dataset's 60 units (condition unif, 1 y, at the cell's node) from the stored per-unit accumulators (`per_unit.npz` of S4b-S4g and of this run); the worse of the two bound types. Pooled over the five datasets this equals the stored system value (R1i (d)).

## Designers (S4g rules, D <= 0.3 V)
- M*: uniform weighting over levels (S4g M*).
- Mw_own_d: occupancy h_all_d.
- Mw_loo_d: pooled occupancy of the four other datasets.
- Rule: design error <= guard r*, top-level clipping <= 0.05, E' <= E'(U*(r*)), smallest area, ties by E'. Selections equal to a cell of S4b-S4g reuse its system data; the others are new cells, simulated with the S4g instrument and system phases.

## Checks
- R1i: (a) histograms sum to hist_all; (b) the space reproduces the S4g space (e_cell and e_w within 1e-9 LSB) and the per-level arrays reproduce e_cell; (c) U*, M* and Mw* (pooled occupancy) reproduce the S4g selections; (d) per-unit accumulators pooled over datasets reproduce the stored system values within 1e-12 relative.
- R0g, instrument checks, E5 C5, units (S4g phases); K1 on the new cells (chosen node within 15 % or 0.02 LSB, as S4g).

## Criteria
- **K14 (per-workload accuracy):** for every equal-divider cell of S4b-S4g and S4i (anchors excluded) and every dataset, the worse-type system error on the dataset is within 10 % of the worse-type weighted law error with that dataset's occupancy. Decision PER_WORKLOAD_ACCURACY_HOLDS or _FAILS.
- **K15 (own-workload sign-off):** every Mw_own_d(r*) meets 1.10 r* on dataset d. Decision PER_WORKLOAD_SIGNOFF_HOLDS or _FAILS (failing pairs listed).
- **K13 (transfer):** every Mw_loo_d(r*) meets 1.10 r* on dataset d. Decision WEIGHTED_SIGNOFF_TRANSFERS or WEIGHTED_SIGNOFF_DOES_NOT_TRANSFER (failing pairs listed).
- Reported: M*, the pooled Mw* and U* per dataset against 1.10 r*; areas Mw_own_d / M* and Mw_loo_d / M*.
- Decisions are reported only if all checks pass.

## Known before the freeze
- Per-dataset occupancy (computed to check the sum): digits has 2.0-3.7 % of its thresholds at each of the top levels 12-15 (both types); the other four datasets have at most 2.4 % at level 12, at most 1.4 % at level 13 and at most 0.5 % at levels 14-15. The top levels carry the largest shared-data-line residual, so a sign-off without digits under-weights them; a K13 failure on held-out digits at tight targets is likely.
- Per-dataset system errors of the S4b-S4g cells are stored. One was looked at before the freeze: Mstarwg_r005 (S4g Mw*, 0.05 LSB) measures 0.047 / 0.042 / 0.035 / 0.060 / 0.044 LSB on iris / wine / breast_cancer / digits / synthetic, i.e. 1.19 r* on digits. No other per-dataset value and no S4i selection was computed before the freeze.

## Limitations stated in advance
- Five workloads only; leave-one-out over five is a small sample of workloads, and four of the five have almost no top-level thresholds.
- As S4g: tt, 27 C; linear PCM; bound errors only; replica mismatch and DAC quantization not modelled; static energy; footprint area.

## Record

### Runs
- Plan frozen 14:24-14:26 JST: config 5f306c783cbd..., code 598307cbf26d..., protocol 7e617007da69...
- `results/S4i_20261128_1426`: design 14:26-14:58 (R1i (a)-(c) passed; 6706 rows equal S4g with zero difference); smoke instrument and system 14:59 (program check); instrument 14:59-15:23 (3 groups; R0g k8_INV_Sn4 against S4f, 24 arrays, difference 0); system 15:23-15:33; decide 15:33. All hashes identical across phases; cells.json has one hash in every phase.
- New cells (3): Mwowi_r005 (remap, D 0.15 V, pd 8, INV_Sn4, 0.84/8 um, 28.65 um2; own wine, own synthetic, leave-one-out digits), Mw_loo_breast_canceri_r005 (remap, D 0.15 V, pd 8, INV_Sn12, 0.84/8 um, 32.80 um2) and Mwoir_r010 (supply, D 0.3 V, pd 16, INV_Sn8, 0.42/1 um, 15.78 um2). Naming deviation: the code handles only one-word dataset names, so the leave-one-out breast_cancer cell is not named Mwlbc_r005 as planned, and a cell shared by several roles keeps the name of the first role; the selection mapping in cells.json is correct.

### Outcome
- Checks: R1i (a)-(d) (d: 6.7e-16), R0g, instrument checks, E5 C5, units, K1 on the new cells (largest 1.2 %) pass.
- **K14: PER_WORKLOAD_ACCURACY_FAILS.** 143 of 145 (cell, dataset) pairs within 10 %. The two outside are S4b uniform cells on digits: U_r010 +13.7 % and U_r030 +12.1 % (system above law); the next is U_r020 +9.6 %. Without the S4b U cells the largest deviation is 5.8 % (M_r010, digits); on the 11 cells used in K15 and K13 it is 2.5 %. Median +0.55 %; system above law in 70 % of the pairs.
- **K15: PER_WORKLOAD_SIGNOFF_HOLDS.** 20 of 20 (dataset, target) pairs <= 1.10 r*; the largest is 1.006 r* (breast_cancer, 0.05 LSB, Bprimeg_r010). Area against M*: 0.41-0.78 at 0.05 LSB; 1.00 at 0.2 and 0.3 LSB (0.998 for two); larger than M* at 0.1 LSB on iris (1.34) and synthetic (1.37).
- **K13: WEIGHTED_SIGNOFF_DOES_NOT_TRANSFER.** Held-out digits at 0.05 LSB (Mwowi_r005, 1.338 r*; predicted in the protocol) and held-out synthetic at 0.3 LSB (Bstarf_r030, 1.190 r*; not predicted). 18 of 20 pass.
- Reported: M* meets 1.10 r* on every dataset (0.41-1.04 r*; above r* at 0.1 LSB on iris 1.026 and synthetic 1.040). The pooled Mw*(0.05) (Mstarwg_r005) measures 1.193 r* on digits (known before the freeze).

### Findings of two independent audits (code and physics; recomputation and interpretation), after the run
- Both reproduced the occupancies, every per-dataset system error (all 29 cells), every prediction (to 2.2e-16), K14, K15, K13 and the decisions, and checked all 52 stored selections against their rules. No error that changes a number or a verdict.
- **The K14 failure comes from clipped bounds.** The system metric (all non-extreme bounds, condition unif) includes clipped bounds at their real errors, while the per-level law describes unclipped bounds only and is weighted with the occupancy of all bounds. K1 (same decide phase, as S4g) compares like with like (unclipped rms against the law weighted with the unclipped histogram); K14 does not. The S4b U cells clip the most at levels 14-15 (pooled UINV clipped fraction 1.05e-3 and 2.85e-3; e54 rms 0.0864 / 0.2567 against unclipped rms 0.0825 / 0.2446 LSB, checked), and digits holds 97-100 % of the thresholds at levels 14-15. With the clipped excess apportioned by occupancy, every pair is within about 2.3 %. As frozen, the decision stands; it reads "the unclipped laws are accurate per workload to about 2 %; the per-level laws omit the clipping term, which matters for cells that clip about 0.1 % or more on a workload with many top-level thresholds".
- **The synthetic K13 failure is an occupancy shift, not unused levels.** Synthetic has 70 % of its L6T bounds at levels 7-9 (mean level 7.8); the pool without synthetic is dominated by digits (34 % at levels 0-2). Bstarf_r030 has a steeply rising per-level error; the pool rates it 0.953 r*, the law with synthetic's own occupancy 1.191 r* (checked), the system 1.190 r*. The laws are right; the smallest-area rule picks the cell that is cheapest where the design pool is dense. It is chosen over M* (Mstare_r030) by 0.2 % in area (11.92 against 11.94 um2). The protocol's mechanism ("levels the design workloads did not use") explains the digits failure only; the general statement is "a shift of the threshold distribution in either direction".
- **Few pairs test transfer.** Digits and synthetic hold about 84 % of all bounds; leaving out iris, wine or breast_cancer changes the pool by 4-8 %, so those leave-one-out sign-offs are nearly in-sample. At 0.1 and 0.2 LSB every leave-one-out selection is M*; only 15 of 40 K15/K13 rows test a cell other than M*. Of the four informative transfer pairs (digits and synthetic at 0.05 and 0.3 LSB), two fail.
- **K15 is in-sample by construction:** the sign-off occupancy is that of the same 60 units on which the cell is judged, so K15 tests the K14 accuracy plus the guard, not a sign-off for an unseen forest. A split-level bootstrap gives a per-dataset rms SE of up to 3-4 % from the forest (0.2-1.2 % from the devices); held-out splits per dataset would be the deployment-relevant test. A per-split check kept every own sign-off at or below 1.011 r*.
- **The area saving of the own sign-off appears only at 0.05 LSB**, where M* is over-designed (0.50-0.56 r* on every dataset, its size set by clipping and the grid; S4f Record). The largest saving (0.41, breast_cancer) uses Bprimeg_r010 at 1.006 r*, inside the 10 % tolerance only. At 0.1 LSB the own sign-off corrects M*, which is above r* on iris and synthetic.
- **M* is not a workload-independent bound.** It met 1.10 r* on these five workloads at tt, but its law error for a workload concentrated at the top level would be 1.23 r* (M*(0.1); checked) and 1.23 r* for M*(0.05); for U* 1.59 r* at 0.1 LSB and 1.22 r* at 0.3 LSB. Mstare_r020 and Mstare_r030 stay below r* for any occupancy (0.70 and 0.82 r*). A workload-agnostic sign-off would use the largest per-level error or a stated bound on the occupancy. S4h showed M* is also not robust over PVT.
- Minor: the 10 % tolerance hides results above r* (synthetic 0.05 LSB 1.070, iris 0.1 LSB 1.026, synthetic 0.1 LSB 1.040 pass K13/K15 above r*); selections are not independent across rows (four of five 0.05 LSB leave-one-out cells are reused); R1i (c) matches area and error rather than the design; the design and decide hashes do not cover S4_cell_system.py and the S4b/S4c code (the instrument and system phases do; all unchanged); all units share one device pool per cell, so the leave-one-out tests transfer of occupancy only; per-dataset rms weights every threshold equally and is not an accuracy-loss metric.

### Post hoc
- Figures: `experiments/S4i_figures.py` -> `figures/S4i_workload` (presentation only): (a) occupancy per dataset; (b) per-dataset system error against the law with the dataset's occupancy (145 pairs); (c) M*, own and leave-one-out sign-offs on each dataset at 0.05 and 0.3 LSB.
