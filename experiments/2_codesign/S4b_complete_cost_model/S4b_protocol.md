# S4b protocol: cell-level co-design with a completed cost model

Frozen before the design phase. Plan: `experiments/S4b_config.json`; code: `experiments/S4b_cell_system.py` (it imports the S4 cost model, instrument builder and checks from `experiments/S4_cell_system.py` unchanged).

## Why
S4 confirmed the re-exposure laws in the forest system (K1), but its cost model missed two terms, and its payoff numbers do not hold:
1. The upper-branch inverter conducts statically from 1.8 V while its input sits between the rails. The co-design chose the minimum-size inverter INV_M (up to 6.6 uA against 0.45 uA for INV_S), so the selected cells use 3-5 times the energy of uniform upsizing.
2. Threshold verify programs G = I_div / (D - delta). With D = 0.15 V and the minimum pull-down, a quarter of the top-level bounds exceed g_max = 25 uS and are clipped; on all bounds the 0.2 LSB design reached 0.229 / 0.234 LSB.

A post hoc selection with both terms (pull-down offset only in the clipping term) gave area ratios M/U of 0.24, 0.56 and 1.04 at 0.1, 0.2 and 0.3 LSB at equal energy. S4b freezes the completed model and tests it in the system.

## Design phase
- Cost model: S4 error, area and energy, plus
  - inverter static energy per search, from one ngspice DC run per (inverter, pull-down, upper divider, D, node): 16 upper branches at their 1 y conductances with an unloaded inverter each, inputs uniform on [0, 1], data-line voltage set by a probe divider at V_Y*;
  - programmability: the probability that the top threshold level is clipped, from the pull-down offset (sigma_delta or sigma_delta_Y) and the divider current mismatch (s_p, lambda) of each branch; limit 5 % for both branches.
- U on a finer grid up to k = 256 (no programmability limit; its clipping is reported). M: smallest area meeting the target, the clipping limit and E' <= E'(U). N: M without the residual. B4: as M with a static-mismatch proxy calibrated once on P1 from its S4 system values. Anchors P1, P3. A design selected twice is evaluated once.
- Checks before use: R1 (the model without the added terms reproduces the S4 cell space, U sweep and selections) and C_clip (the clipping model against the per-level clipping S4 measured: 36 comparisons, >= 80 % within max(3 pp, 25 %)).

## Instruments and system
- As S4: 2000 instances per (pull-down, inverter) group with the E4 draws; checks C1-C4, C6; R0 for P1/P3.
- E5.4 unchanged, run as 300 single-seed units (5 datasets x 3 splits x 20 seeds) so that the accumulators of each unit are stored; per-level counts of all and clipped bounds under uniform drift.
- Paired stratified bootstrap (2000 replicates, seeds resampled within each dataset and split, same draws for every cell).

## Criteria
- R0, R0b, R1, R2, C_clip, instrument checks, E5 C5.
- K1: laws in the system on unclipped bounds (as S4; tolerance 15 % of the prediction or 0.02 LSB).
- K2: every M meets 1.10 r* on all bounds (uniform drift, 1 y) for both types.
- K3 per target: A(M) <= 0.80 A(U), E'(M) <= E'(U), and with PCM noise the 95 % upper bound of rms(M) - rms(U) at 1 y <= 0.02 LSB for both types.
- K4: B4 is worse than M at one target or more, and never meets the target with >= 10 % less area.
- CONFIRMED if all pass. CONFIRMED_TIGHT if everything passes except K3 at 0.3 LSB, where the S4 post hoc selection expected no area gain: the gain is then claimed for 0.1 and 0.2 LSB only. Otherwise NOT CONFIRMED.

## Limitations stated in advance
- tt, 27 C; bound errors only (no match-line crosstalk or accuracy); replica mismatch and DAC quantization excluded; static energy only, with inputs uniform on [0, 1]; area is a footprint proxy.
- U beyond k = 32 relies on laws not yet checked in the system before this run; the system run checks them (K1 covers every U cell).

## Record (added after the run; nothing above was changed)

### Runs
- Design phase: `results/S4b_20261126_1430` (2026-11-26 14:30-14:43 JST); config sha256 9aef8228..., protocol 859a6b3c..., code cfc4a681...; cells.json 4aee7e50...; 18002 of 19440 cells feasible; R1 passed (max relative difference 0), C_clip passed (30 of 36).
- Smoke runs (40 instances; iris and wine, one split, two device seeds; program check only): `instrument_smoke/`, `system_smoke/` in the same folder. The decide phase was tried on a scratch copy of the smoke outputs outside the repository; its smoke values were not interpreted.
- Full run: instrument phase 14:47-15:47 JST (7 groups, 2000 instances each), system phase 15:47-16:24 (11 cells, 300 single-seed units each), decide phase 16:24. Same code hash for every phase.

### Changes before any result
- None after the freeze. Two speed changes were made while writing the code, before the freeze and before the design phase: the clipping quadrature uses scipy.special.ndtr instead of a per-element normal CDF, and the inverter DC sweep uses 5 mV steps instead of 2 mV.

### Outcome
- R0, R0b (424 rows, no count mismatch, 1e-15), R1, R2 (11 cells, at most 1.5e-6 LSB), C_clip, the instrument checks, E5 C5, K1 (43 of 44, 97.7 %; every M row passes; the one failure is N_r020 upper bound at the supply node, +15.0 %), K2 and K4 pass. K3 passes at 0.1 LSB (area 0.30, E' 772 against 831 fJ) and 0.2 LSB (area 0.70, 713 against 721 fJ) and fails at 0.3 LSB (area 1.04).
- Decision: CONFIRMED_TIGHT. The area gain is claimed for 0.1 and 0.2 LSB only, subject to the programmability finding below.

### Deviations and gaps found in an independent audit of the code and outputs (after the run)
- Programmability model, upper branch (a gap in the plan, not a code deviation): E4 programs both bounds at the target voltage of the lower nominal curve, and the upper divider sits at V_DS = V_Y* rather than V_sw, so its nominal current at that voltage is not G D. The frozen model leaves out this shared-data-line offset, ln(I_up,0(M0(theta)) / (G D)), which is +0.007 to +0.036 for cells with equal lower and upper dividers and about -0.6 to -1.1 for the mixed-geometry cells N_r020, B4_r020 and B4_r030. As measured, M_r020 (the M for 0.2 and 0.3 LSB) clips 9.7 % of its top-level upper bounds, against the 5 % limit it was selected under; M_r010 clips 4.7 % (upper) and 5.1 % (lower, within sampling error of 5 %). U cells clip more (8.7-18.3 %). No criterion tests measured clipping; top-level bounds are about 1 % of all bounds, so K2 changes only in the third decimal.
- C_clip is weak: 13 of its 36 comparisons are trivial (both values below 3 %), and the S4 lower-bound estimate of the measured share hides under-prediction. On the direct S4b counts the upper branch passes 25 of 33 comparisons at levels 13-15 and 3 of 11 at level 15.
- The noise clause of K3 does not discriminate: with PCM noise every cell is at 1.43-1.45 LSB at 1 y, and B4_r010 (which misses its target) and P3 would also pass it. K3 is decided by area and energy.
- K4 passes, but B4_r020 and B4_r030 miss mainly because of the shared-data-line residual (0.84 LSB), which the proxy ignores; a B4 restricted to equal dividers selects M_r020 at 0.2 and 0.3 LSB. Only 0.1 LSB (B4_r010 0.148 / 0.153 LSB against 0.11) shows a re-exposure effect.
- Energy cap at 0.2 LSB: the cell equal to B4_r010 (0.42/2, pull-down x8) is excluded by 0.09 % of the cap (721.52 against 720.90 fJ); the inverter energy carries a numerical jitter of about 0.2 fJ. With it, the area ratio would be 0.61 at 0.2 LSB and 0.91 at 0.3 LSB; no verdict changes.
- The bootstrap bound uses the 97.5th percentile (a two-sided 95 % interval) where the plan says a 95 % upper bound; conservative, no effect.
- The no-solution fallback lifts the energy cap only when U is missing, not when M is missing (not triggered). The decide phase writes no hashes (the file hash is unchanged). The inverter-energy probe uses the upper divider at V_Y*, which is exact for equal dividers and approximate for mixed ones (only N and B4 energies).

### Post hoc analyses (not part of the decision)
- `experiments/S4b_posthoc_clip_offset.py` -> `results/S4b_posthoc_clipoff_20261126_1634`: the programmability model with the offset term. It matches the measured upper-branch clipping in 33 of 33 comparisons (levels 13-15, C_clip tolerance; frozen model 25 of 33), 11 of 11 at level 15 (frozen 3 of 11). With it: at 0.1 LSB the selection is unchanged (M_r010, area 0.30); at 0.2 LSB M becomes lower 0.42/2, upper 0.42/4, pull-down x16, D 0.2 V, INV_S (14.21 um2, area 0.77, law error 0.194 LSB, 719 fJ); at 0.3 LSB lower 0.42/2, upper 0.42/4, pull-down x8, D 0.15 V (12.54 um2, area 1.02, 566 fJ). No U up to k = 256 meets the 5 % limit (its upper-branch offset grows with sigma_delta_Y fixed by INV_S). Design-time only; the new 0.2 and 0.3 LSB cells have not been evaluated in the system.
- Figures: `experiments/S4b_figures.py` -> `figures/S4b_area_error`, `S4b_clipping`, `S4b_laws_system` (presentation only).
