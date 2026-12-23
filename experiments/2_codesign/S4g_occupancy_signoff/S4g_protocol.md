# S4g protocol: recalibrated proxy, occupancy-weighted laws, and the D range

Frozen before the design phase. The plan is `experiments/S4g_config.json` and the code is `experiments/S4g_cell_system.py`. The code is a copy of `experiments/S4f_cell_system.py` with the changes listed below; through it, the S4c, S4b and S4 code is used unchanged.

## Why
S4f ended ATTRIBUTION_NOT_CONFIRMED and left three open points:
1. **Proxy calibration.** The P1-calibrated static proxy under-predicted the system error 1.5-2.6 x. But P1 lies far from the design region, and a designer who recalibrated near the design region was not tested.
2. **Sign-off metric.** The law-based sign-off averages the per-level error uniformly over the 16 threshold levels and is 2-15 % conservative. Weighted by the measured level histogram, the laws agree with the system within 1.6 %. The threshold-level occupancy is a property of the workload: it is identical in all 26 system runs of S4b-S4f. A designer can therefore weight the laws by it before any cell is built.
3. **D range.** Four of five selected cells use D = 0.3 V, the top of the grid. No system result exists for D > 0.3 V.

## Designers
- **U\*, M\*, B\*:** as S4f, D in {0.15, 0.2, 0.3} V. These must reproduce the S4f selections and reuse their cells.
- **B′ (recalibrated proxy).** The S4f proxy designer, after simulating its own S4f selection B*(r*):
  - multiplies the static part of its proxy (k_b4, both nodes and both bound types) by one factor s(r*) per target;
  - s(r*) is chosen so that the proxy at the B*(r*) cell equals that cell's S4f system error;
  - the shared-data-line residual is not rescaled;
  - it then selects again under the M* rules (same space, guard, clipping limit and energy cap).
- **Mw\* (occupancy-weighted laws).** As M*, but the design error weights the per-level law by the workload's threshold-level occupancy instead of uniformly. The occupancy is the `hist_all` histogram stored in the config, normalised per bound type.
- **U5\*, M5\*:** as U* and M* with D in {0.15, 0.2, 0.3, 0.4, 0.5} V. Supply headroom and bound feasibility are checked by the S4 model.

## Exploration before the freeze
A design-model exploration (`experiments/S4g_explore_design.py` -> `results/S4g_explore_20261127_0054`, 00:54-01:27 JST) computed B′, U5* and M5*. It did not compute Mw*; Mw* is frozen without any look at its selections. No instrument or system result was computed.

The K11 and D-range criteria below were drafted at 00:56 JST, while the exploration was still running and before any selection was seen. K12 and designer Mw* were added after the exploration, as a response to the sign-off finding of S4f, not to any S4g number.

**B′ (D <= 0.3 V):**

| Target (LSB) | s | Calibration cell (S4f system) | B′ selection | Law error / target | Area / M* |
|---|---|---|---|---|---|
| 0.05 | 2.03 | Mstar_r010 (0.0953) | new: remap, D 0.3, pd 2, INV_Sn8, 0.84/4 um, 20.49 um2 | 1.07 | 0.52 |
| 0.1 | 2.26 | Mstare_r020 (0.1088) | new: remap, D 0.3, pd 2, INV_S, 0.84/4 um, 16.19 um2 | 0.62 | 1.37 |
| 0.2 | 2.64 | Bstarf_r020 (0.2643) | = M* (Mstare_r020) | 0.55 | 1.00 |
| 0.3 | 2.51 | Bstarf_r030 (0.3206) | = M* (Mstare_r030) | 0.56 | 1.00 |

**D range (D <= 0.5 V):**

| Target (LSB) | M5* / U5* area |
|---|---|
| 0.05 | 1.11 (U5* 21.25 um2 at D 0.5 V, supply node; M5* 23.53 um2 at D 0.5 V) |
| 0.1 | 0.58 |
| 0.2 | 0.58 |
| 0.3 | 0.63 |

At 0.1 and 0.2 LSB, U5* is 13.10 um2 at D 0.5 V on the supply node and M5* is 7.66 um2 (INV_M, D 0.4 V).

## Known before the freeze
- **K11 is decided by numbers known before the run.** At 0.1 LSB, B′ needs 1.37 x the area of M*(0.1) = Mstar_r010, and Mstar_r010 measures 0.095 LSB in the system (S4d). The over-design clause of K11 is therefore met before the run, unless a check fails. The run adds the system errors of the two new B′ cells.
- **B′(0.05).** Its law error is 0.0533 LSB. Given sys/law of 0.85-0.98 in S4f, it may meet 1.10 x 0.05 LSB at about half the area of M*(0.05). If it does, the uniform-level law sign-off over-designs at 0.05 LSB. Mw* tests whether weighting removes this.
- **D range.** M5*/U5* is 1.11 at 0.05 LSB, so K3 is expected to fail there (area ratio > 0.80). The other targets are expected to pass if K2 and K5 hold.
- **Mw\*.** Expected to have e_w below e_cell for most cells, since every S4f sys/law ratio is below 1. Its selections were not looked at.

## Changes against S4f
- The space rows store the proxy components (`el`, `eu`, `res_p`) and `e_w`. The M* and U* spaces span D up to 0.5 V; the S4f designers use the D <= 0.3 V subset.
- New designers B′, Mw*, U5* and M5*. New cells are named with a "g" (for example `Bprimeg_r005`). Reuse covers S4b-S4f.
- R1g replaces R1f:
  - (a) the S4d R1d checks;
  - (b) the S4f selections of U*, M* and B* at all four targets;
  - (c) the exploration: B′ areas and s; U5* and M5* areas;
  - (d) the per-level arrays, weighted uniformly, reproduce e_cell for every row within 1e-9 LSB. This was checked by hand on five rows before the freeze; the largest difference was 6e-17.
- R0g also compares with the S4f instruments.
- The decide phase:
  - writes `bprime.csv` and `weighted.csv`;
  - adds K11 and K12;
  - evaluates K2, K5 and K3 for the pair (M5*, U5*).

## Criteria
- **Checks:** R1g, R0g, R2, units, instrument checks, E5 C5, K1 and K7 (all as S4f).
- **K11 (recalibrated proxy).** Counted only at targets where the B′ cell is new. K11 passes if, at one or more counted targets, either:
  - **(a) under-design:** the B′ system error (worse type, unif, 1 y, at its node) exceeds 1.10 r*; or
  - **(b) over-design:** the B′ area exceeds 1.10 x the area of M*(r*), while M*(r*) meets 1.10 r* in the system.
- **Decision on B′:** PROXY_INSUFFICIENT if the checks and K11 pass; PROXY_SUFFICIENT_AFTER_RECALIBRATION if the checks pass and K11 fails.
- **K12 (weighted sign-off).** Counted only at targets where the Mw* cell is new. Every counted cell must have a system error within 10 % of e_w and at most 1.10 r*. K12 fails if no target is counted.
- **Decision on Mw\*:** WEIGHTED_SIGNOFF_HOLDS or WEIGHTED_SIGNOFF_NOT_CONFIRMED.
- **D range:** K2, K5 and K3 per target as S4e, for the pair (M5*, U5*). The decision is D_RANGE_<targets that pass>, or D_RANGE_NONE.

## Limitations stated in advance
- **PCM read voltage.** The PCM statistics (programming noise, drift, read noise) come from devices read at 0.3 V (Joshi et al., Nat. Commun. 2020, Methods). At D = 0.4-0.5 V they are extrapolated. Read disturb and the PCM read nonlinearity are not modelled. E3a showed that a nonlinear PCM degrades the supply node, and U5* uses the supply node at D 0.5 V. Results for D > 0.3 V are therefore model sensitivity, not a design claim.
- **Occupancy.** The occupancy histogram is the workload of this study (E5.4 forests on five datasets). Another workload changes e_w.
- **B′ calibration.** B′ is calibrated at one cell per target with one factor for both nodes. Other recalibration rules (several cells, per node) are not tested.
- As S4f: tt corner, 27 °C only; bound errors only; replica mismatch and DAC quantization not modelled; static energy, with the capacitive term counting divider gates only; area is a footprint proxy.

## Record

### Runs
- Exploration (design model only, before this plan): `experiments/S4g_explore_design.py` -> `results/S4g_explore_20261127_0054`, 00:54 to 01:27 JST; first selection logged 01:27:10.
- Criteria draft written 00:56:17 JST, before any exploration output, and not edited afterwards. Its content: B′ as above; K11 (a) under-design, (b) over-design, counted only where the B′ cell is new or its system value comes from S4g; decision PROXY_INSUFFICIENT / PROXY_SUFFICIENT_AFTER_RECALIBRATION; U5*, M5* with the S4e rules, K2, K5, K3 per target, decision D_RANGE_<targets>; every value outside the 0.3 V read voltage of the PCM model labelled as extrapolation. K12 and Mw* were added between 01:27 and the freeze.
- Plan frozen 01:30 JST: config ea422d3e43da..., code c39086a79c17..., protocol 23c0110bad0b...
- `results/S4g_20261127_0130`: design 01:30:40 to 02:03:33 (R1g passed; R1g (d) largest difference 2.2e-16 LSB over 10,675 rows), smoke runs (instrument and system) 02:03 to 02:06, instrument 02:06:55 to 03:02:40 (7 groups), system 03:02:41 to 03:33:21, decide 03:33:23 to 03:33:33. The decide phase was tested on a scratch copy of the smoke output with the unit axis tiled to 300 rows (program check only). No change to config, code or protocol between the freeze and the decision; all 39 hashed files are identical across the six run_info files, and cells.json has one hash in every phase.

### Outcome
- Passed: R1g, R0g, R2, units, instrument checks, E5 C5, K1 (36 of 36, largest 3.35 % at a non-chosen supply row), K7 (54 of 54).
- New cells (9): Mstarwg_r005, Bprimeg_r005, Bprimeg_r010, Ustar5g_r005, Ustar5g_r010, Ustar5g_r030, Mstar5g_r005, Mstar5g_r010, Mstar5g_r030. Reused (8): Mstarf_r005, Bstarf_r020, Bstarf_r030 (S4f), Mstar_r010 (S4d), Ustare_r010, Ustare_r030, Mstare_r020, Mstare_r030 (S4e).
- B′: system 0.0512 LSB at 0.05 (1.024 r*, 0.52 x the area of M*) and 0.0541 LSB at 0.1 (0.54 r*, 1.37 x the area of M*); B′ equals M* at 0.2 and 0.3 LSB. K11: no under-design; over-design at 0.1 LSB. Decision: **PROXY_INSUFFICIENT**.
- Mw*: new only at 0.05 LSB, Mstarwg_r005 (remap, D 0.15 V, pd 8, INV_Sn8, 0.84/8 um, 30.84 um2, 658 fJ): system 0.04976 LSB against e_w 0.04919 (1.012) and against the uniform-level design error 0.0817 (0.61); 0.78 x the area of M*(0.05). At 0.1-0.3 LSB Mw* equals M*; sys/e_w 1.010-1.013 in all four rows. K12 passes. Decision: **WEIGHTED_SIGNOFF_HOLDS**.
- D range (D > 0.3 V extrapolated): M5*/U5* area 1.107 / 0.585 / 0.585 / 0.631 at 0.05 / 0.1 / 0.2 / 0.3 LSB; K2 and K5 pass at every target, K3 fails at 0.05 LSB only. Decision: **D_RANGE_0.1_0.2_0.3**.

### Findings of two independent audits (code and physics; recomputation and interpretation), after the run
- Both reproduced every selection, the factors s (also in closed form), the reuse mapping, K1, K7, K11, K12, K2, K5 (Wilson bounds from the counts) and K3 (independent bootstrap, agreement within 3e-5), and the three decisions. No error that changes a number or a verdict.
- **Supply-node PCM voltage.** At the supply node the PCM sees D / a, not D (`src/pcm_acam/pcm_iv.py`, supply linear rule; a(1 y) = 0.497). The supply-node U5* cells at D 0.5 V (Ustar5g_r005, Ustar5g_r010) put about 1.0 V on the PCM after one year, 3.3 x the 0.3 V read voltage of the PCM statistics; the S4e U* cell Ustare_r010 (supply, D 0.3 V) already reaches about 0.6 V. The limitation stated above understates this. With a linear PCM these U cells are optimistic (E3a: the supply node degrades under a nonlinear PCM), so the M/U area advantage at 0.1 and 0.2 LSB is conservative in this respect, while the K3 failure at 0.05 LSB (U5* on the supply node at D 0.5 V) may be an artefact of the model. No stored output carried the extrapolation label required by the criteria draft; the figure below does.
- **K11 was fixed by numbers known before the run and is knife-edge.** It passes only through the 0.1 LSB over-design. B′ rejects Mstar_r010 at a recalibrated proxy of 0.1061 LSB against 0.100; over-design needs s > 2.130 and s is 2.260. Between 11.79 and 16.19 um2 lie 1,186 rows, 1,016 rejected by the clipping limit and 170 by the proxy, so the size of the jump is set by the grid and the clipping limit. With the 0.05 LSB factor (2.03), B′(0.1) would be an 11.72 um2 cell that was not simulated. At 0.05 LSB the recalibrated proxy was the best designer: 20.49 um2 at 1.024 r*, against 39.41 um2 for M* (0.55 r*) and 30.84 um2 for Mw* (0.995 r*); it meets the specification only through the 1.10 tolerance. At its own selections the recalibrated proxy is within about 15 % of the system (sys/proxy 1.08 and 0.87). The data support "a one-factor recalibration at the earlier selection changes the selection against the law-based one by 0.52-1.37 x in area", not "the proxy cannot be calibrated".
- **Global factor.** The exploration also computed B′ with one factor for all targets (s = 2.348, summary.json `bprime_global`): B′(0.05) is then M* (39.41 um2) and B′(0.1) is 16.19 um2. The protocol did not mention this variant. K11 would be the same; the 0.05 LSB result depends on the per-target rule.
- **K12 rests on one cell and is close to circular.** The occupancy is the hist_all of the same units and forests that the system run evaluates, and the system metric is the rms over all bounds, i.e. the occupancy-weighted rms of the per-level errors; K1 already tests this. The only new evidence is Mstarwg_r005. Its uniform-level error is high because of the deterministic shared-data-line residual at the top levels (0.113 / 0.152 / 0.199 LSB at levels 13-15, up to 4 x r*), on about 5 % of the bounds (levels 12-15). If those levels were 1.5 / 2 / 3 x as frequent, e_w would be about 1.07 / 1.15 / 1.28 r*. e_w is low by 1.0-1.3 % in all four Mw* rows, i.e. slightly optimistic. The occupancy is a property of the workload; for another workload the sign-off has to be redone.
- **Granularity at 0.05 LSB (post hoc, design model):** with e_w and the strict target, the smallest cells are 30.84 and 32.80 um2, then 39.41 um2. With e_w and the 1.10 tolerance the smallest cell would be 16.19 um2, the hardware of Bprimeg_r010 (remap node), which measures 0.0541 LSB (1.08 x 0.05). Not a verdict.
- **D range.** 0.1 and 0.2 LSB use the same (M5*, U5*) pair, so the evidence is two independent pairs. Against D <= 0.3 V the ratio falls at 0.1 (0.672 -> 0.585) and 0.3 LSB (0.680 -> 0.631) and rises at 0.2 LSB (0.548 -> 0.585). The exploration at D <= 0.4 V gives 0.503 / 0.521 / 0.601 and 1.366 at 0.05 LSB, so the ratio is not monotone in the D limit; only D <= 0.5 V was run in the system. The energy E′ rises 2.3-2.7 x for both designs (M5*(0.1) 3153 fJ against 1158 fJ for M*(0.1)); an iso-energy comparison is missing. Equal specification is not equal accuracy: at 0.1 LSB M5* measures 0.078 / 0.081 LSB against 0.057 / 0.071 for U5*.
- **K5 point estimate above 5 %, not flagged:** Mstar5g_r010, L6T level 15, 187 / 3620 = 5.17 % (design 4.93 %, Wilson 4.49-5.94 %); passes only through the Wilson lower bound, as at Mstare_r030 in S4e and S4f.
- Minor: Bprimeg_r005 and Bprimeg_r010 share the lower branch, so their L6T K1/K7 rows are duplicates; Ustar5g_r010 and Ustar5g_r030 are the same hardware at two nodes; the K3 noise clause does not discriminate (all cells 1.43-1.45 LSB); code differences against S4f not listed above are reporting only (attribution.csv, K9 and K10 removed, `design_values` moved, a predictions.csv column renamed, `counts` keys changed, `laws_new_cells` added); run_info_decide.json has no end time; the five-row check before the freeze left no file.

### Post hoc
- Figures: `experiments/S4g_figures.py` -> `figures/S4g_signoff` (presentation only): (a) uniform-level and occupancy-weighted laws against the system for the 17 selected cells; (b) area of U*, M*, Mw* and B′ per target for D <= 0.3 V with system / target; (c) M*/U* (D <= 0.3 V) and M5*/U5* (D <= 0.5 V, extrapolated).
