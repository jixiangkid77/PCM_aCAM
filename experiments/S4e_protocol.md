# S4e protocol: co-design against the fairest programmable baseline, at equal specification

Frozen before the design phase. Plan: `experiments/S4e_config.json`. Code: `experiments/S4e_cell_system.py`, a copy of `experiments/S4d_cell_system.py` with the changes listed below. It imports the S4c cost model and, through it, the S4b and S4 code, all unchanged.

## Why
S4d confirmed an area gain of the equal-divider co-design M* over a programmable uniform-upsizing baseline U*. The ratios were 0.35 at 0.1 LSB and 0.66 at 0.2 LSB; 0.3 LSB selected the same cells as 0.2 LSB.

An audit found the baseline weaker than necessary in two ways:
- **Inverter scaling.** U* enlarged both inverter devices, although the inverter nMOS sets almost all of sigma_delta_Y (10.8 of 10.9 mV).
- **Accuracy at 0.1 LSB.** U* was more accurate than M* at 0.1 LSB.

A post hoc design-phase analysis fixed both points (variant C) and gave ratios of 0.67, 0.55 and 0.68. S4e freezes variant C and evaluates its new cells in the system.

## Changes against S4d
- **Inverters.** INV_Sn<m> is added, with only the nMOS scaled by sqrt(m) and m in {2, 4, 8, 12}.
  - U* may use INV_S, INV_Sx<m> or INV_Sn<m>.
  - M* may use the same inverters and also INV_M.
- **U\* error limit.** It is relaxed to 1.10 guard r*, which is the system criterion K2 (equal specification). M* keeps the frozen limit guard r*.
- **Reuse.** S4d cells are reused as well; new cells are named with an "e" (Ustare_r010, ...).
- **Code fix.** P0_codesign_probe.py is now in the hashes.
- **R1e.** The checks are:
  - (a) the S4d R1d checks;
  - (b) the S4d selections are reproduced when the S4d rules are applied to the S4d inverters;
  - (c) the post hoc variant C selections are reproduced.
- **R0e** compares new groups with S4b, S4c and S4d groups. It is reported as not applicable if no group is shared.
- **Decide.** Targets with the same (M*, U*) pair are listed as not independent.

## Instruments, system, bootstrap
As S4d.

## Criteria
As S4d, applied per target:
- K2: system error <= 1.10 r* for both M* and U*.
- K5: the Wilson lower bound of the measured top-level clipping <= 5 % for both. Point estimates above 5 % are flagged.
- K3: area ratio <= 0.80, E'(M*) <= E'(U*), and noise non-inferiority.

Global checks, K1 and K7 apply to the whole run. A target is confirmed when the global checks, K1 and K7 pass and K2, K5 and K3 pass at that target. The run is labelled CONFIRMED_<targets>, or NOT CONFIRMED.

## Limitations stated in advance
- Process and temperature: tt, 27 °C only.
- Error scope: bound errors only. There is no match-line crosstalk or accuracy model.
- Excluded effects: replica mismatch and DAC quantization.
- Energy: static energy only, with inputs uniform on [0, 1]. The capacitive term counts divider gates only.
- Area: a footprint proxy.
- Inverter scaling: m <= 12.
- Comparability: the K3 noise clause cannot discriminate between cells (all are at about 1.43-1.45 LSB with PCM noise). U* and M* may use different nodes; energy differences across nodes are a node effect.

## Record (added after the run; nothing above was changed)

### Runs
- Design phase: `results/S4e_20261126_2055` (2026-11-26 20:55-21:29 JST); config sha256 c00e9c80..., protocol 73e72ce4..., code dcf329a2...; cells.json 83df845c.... The same hashes were recorded by every later phase. R1e passed: (a) differences 0, (b) all six S4d selections, (c) all three variant C selections.
- New cells: Ustare_r010 (U* at 0.1 and 0.2 LSB, supply node), Ustare_r030 (the same device at the input remap node, U* at 0.3 LSB), Mstare_r020, Mstare_r030; reused: Mstar_r010 (S4d).
- Smoke runs (40 instances; program check only): `instrument_smoke/`, `system_smoke/`; the decide phase was tried on a scratch copy outside the repository with tiled accumulators; values not interpreted.
- Instrument phase 21:31-22:00 (groups k20_INV_Sn4, k2_INV_S, k8_INV_Sn2; R0e: k2_INV_S equal to S4d, 24 arrays, difference 0); system phase 22:00-22:15; decide phase 22:15.

### Changes before any result
- None.

### Outcome
- Passed: R1e, R0e, R2, units, instrument checks, E5 C5, K1 (16 of 16, largest 1.9 %), K7 (24 of 24); per target K2, K5 and K3.
- Area ratios M*/U*: 0.672 (0.1 LSB), 0.548 (0.2 LSB), 0.680 (0.3 LSB); U* 17.56 um2 in all three; M* 11.79 / 9.63 / 11.94 um2.
- Decision: CONFIRMED_0.1_0.2_0.3.

### Findings of two independent audits (code and physics; recomputation and interpretation), after the run
- Both reproduced the decision and all numbers (selections, areas by hand, K1, K2, K5, K7, bootstrap with independent resamplers); no error that changes a verdict.
- One baseline: the U* hardware is the same at every target (k 20, INV_Sn4, D 0.3 V), at the supply node for 0.1 and 0.2 LSB and at the input remap node for 0.3 LSB (bitwise identical system accumulators). The not-independent report compares cell ids and therefore lists nothing.
- Both designs are sized by the programmability limit, not by the error target. With the error limit alone U would be 16.02 / 9.65 / 7.47 um2 and M 7.66 / 5.46 / 4.13 um2; with clipping 17.56 um2 (U, every target) and 11.79 / 9.63 / 8.85 um2 (M). U* has predicted top-level clipping 0.0498 (measured 0.0472).
- Equal specification is not equal accuracy: U* measures 0.074 / 0.084 LSB, M* 0.093 / 0.095 (0.1 LSB) and 0.106 / 0.109 (0.2 LSB); at 0.3 LSB M* is more accurate (0.150 / 0.156 against 0.191 / 0.199).
- 0.2 LSB: the U* device at the input remap node has a design error of 0.229 LSB, above the relaxed limit 0.22, so U* moves to the supply node and the energy cap rises to 2806 fJ. In the system the same device at the input remap node measures 0.199 LSB at 1094 fJ; against that baseline Mstare_r020 (1145 fJ) would fail the energy clause and the ratio would be 0.68. The step from 0.66 (S4d) to 0.55 comes from the looser energy cap.
- 0.3 LSB: the energy cap decides M*: the smallest cell meeting error and clipping (8.85 um2, ratio 0.50) is excluded at 1123.7 against 1093.9 fJ (+2.7 %). The capacitive energy term counts divider gates only; charging the pull-down and inverter gates as well would favour M* (estimate: ratio about 0.56). The energy clause of K3 cannot fail by construction (same model as the cap) and at 0.1 / 0.2 LSB is a node effect.
- K5: Mstare_r030 upper branch measures 213 of 3860 = 5.52 % at level 15 (model 4.95 %); it passes only through the Wilson lower bound (4.84 %). The plan required point estimates above 5 % to be flagged; decision.json does not flag it (the code reports the share only). Upper Wilson bounds: U* 5.43 %, Mstare_r020 lower branch 5.23 %. The Wilson interval treats bounds as independent although they share device instances.
- Four of five selected cells use D = 0.3 V, the top of the D grid; supply headroom would allow more. The ratios hold for D <= 0.3 V.
- The relaxed U* limit is nominal at the supply node (1.10 x 0.91 = 1.001 r*). The design error is about 15 % conservative for the supply-node U* (0.098 against 0.084).
- The attribution of the gain to modelling re-exposure is not tested in S4d/S4e (S4c: a re-exposure-unaware, residual-aware designer chose the same cell at 0.1 LSB). The gain comes from design freedom (equal dividers with free W/L, pull-down independent of the dividers) under the same full cost model on both sides.
- Minor: u_slack is written in the code (value as planned); the docstring of the inverter section still names INV_Sx only; S4c_config.json and S4d_protocol.md are no longer hashed (not used on the S4e path); reused S4d outputs are not hashed (modification times before the S4e design start); the protocol calls adding P0_codesign_probe.py to the hashes a code fix, it is a config entry.

### Post hoc
- Figures: `experiments/S4e_figures.py` -> `figures/S4e_area_split` (presentation only; the area difference is mainly the pull-down, which uniform upsizing ties to the dividers).
