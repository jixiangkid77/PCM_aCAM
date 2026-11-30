# S4d protocol: co-design against a programmable uniform-upsizing baseline

Frozen before the design phase. Plan: `experiments/S4d_config.json`; code: `experiments/S4d_cell_system.py`. The code imports the S4c cost model from `experiments/S4c_cell_system.py`, which uses the S4b and S4 code. All of it is used unchanged.

## Why
S4c showed that cells with different lower and upper dividers avoid clipping only by programming the upper PCM at a lower conductance. This raises the input-referred PCM noise. Equal dividers are therefore required.

S4c also showed that the S4b/S4c baseline U is not programmable: at the top level it clips 8.7-18.3 % of the bounds, and no U up to k = 256 meets 5 %. The reason is that its inverter keeps sigma_delta_Y fixed whatever k is. Every M so far was capped at the energy of this unprogrammable baseline.

S4d builds the smallest programmable uniform design and compares the co-design with it.

## Design phase
- **Cost model.** As S4c: error, area and E' as in S4b, and programmability with the shared-data-line offset.
- **Inverters.** Scaled copies of INV_S are added: INV_Sx2, INV_Sx4, INV_Sx8 and INV_Sx12. Both devices are scaled by sqrt(m) in W and L. m = 12 is the largest scale within the nMOS model bins.
- **U\*** is uniform upsizing of the dividers and pull-down (k from 1 to 256), with the inverter scale, D and node left free. For each target, U\* is the smallest-area design that:
  - meets the error target;
  - keeps top-level clipping at <= 5 % in both branches.
- **M\*** uses equal dividers only: 18 geometries, all pull-downs, D values, inverters (including the scaled ones) and both nodes. For each target, M\* is the smallest-area design that:
  - meets the error target;
  - keeps top-level clipping at <= 5 % in both branches;
  - has E' <= E'(U\*).
- **Inverter energy.** The inverter static energy (one ngspice run per cell) is computed only for the cells a selection has to compare.
- **Reuse.** A design equal to an S4b or S4c cell reuses its system results.
- **Check R1d.** With INV_S and INV_M, the model must reproduce:
  - the S4b U sweep;
  - the S4c corrected clipping;
  - 30 equal-divider S4c rows (seeded), within 1e-9.

## Instruments and system
- Instruments and checks are as in S4c. R0d checks pools of geometries that were already built in S4b or S4c.
- The system run is as in S4b/S4c. One change: the per-level results of the parallel level jobs are sorted before they are summed, so that the sums do not depend on job order. In S4c the job order changed one value in its 17th digit.
- Bootstrap as in S4c, with the same weights for S4b, S4c and S4d cells.

## Criteria (per target unless stated)
- **Checks (whole run):** R1d, R0d, R2, units, instrument checks, E5 C5.
- **K1 (whole run):** the laws hold on the new cells.
- **K7 (whole run):** the corrected programmability model holds on the new cells.
- **K2:** M\* and U\* both meet 1.10 r\* on all bounds (uniform drift, 1 y, both types).
- **K5:** M\* and U\* both pass the Wilson 95 % lower bound of the measured top-level clipping, <= 0.05, in both branches.
- **K3:** A(M\*) <= 0.80 A(U\*), E'(M\*) <= E'(U\*), and with PCM noise the upper end of the 95 % interval of rms(M\*) - rms(U\*) is <= 0.02 LSB.
- **Decision:** a target is confirmed if the checks, K1 and K7 pass and K2, K5 and K3 pass at that target. The run is labelled CONFIRMED_<targets>, or NOT CONFIRMED if no target is confirmed.

## Limitations stated in advance
- Corner and temperature: tt, 27 °C only.
- Scope of the error: bound errors only, with no match-line crosstalk or accuracy effects.
- Excluded: replica mismatch and DAC quantization.
- Energy: static energy only, with inputs uniform on [0, 1].
- Area: a footprint proxy.
- Inverter scaling: limited to m <= 12.
- Re-exposure-aware versus re-exposure-unaware selection is not tested here. S4c showed that the constraints decide the selection at 0.1 LSB. The static proxy is reported against the system for the new cells.

## Record (added after the run; nothing above was changed)

### Runs
- Design phase: `results/S4d_20261126_1844` (2026-11-26 18:44-19:04 JST); config sha256 34f58b83..., protocol b1a85638..., code 42e21763...; cells.json 02c41e2b.... The same hashes were recorded by every later phase. R1d passed. New cells: Ustar_r010, Mstar_r010, Ustar_r020, Mstar_r020; no reuse.
- Smoke runs (40 instances; iris and wine, one split, two device seeds; program check only): `instrument_smoke/`, `system_smoke/`. The decide phase was tried on a scratch copy outside the repository with the smoke accumulators tiled to the 300 S4b units; its values were not interpreted.
- Instrument phase 19:06-19:37 (groups k20_INV_Sx8, k2_INV_S, k28_INV_Sx2, k8_INV_Sx2; 2000 instances); system phase 19:37-19:50; decide phase 19:50.

### Changes before any result
- None.

### Outcome
- Passed: R1d, R0d, R2, units, instrument checks, E5 C5, K1 (16 of 16, largest difference 1.9 %), K7 (24 of 24). Per target K2, K5 and K3 pass.
- 0.1 LSB: M* 11.79 um2, 1158 fJ against U* 33.86 um2, 2746 fJ (area 0.35). 0.2 LSB: M* 14.16 um2, 695 fJ against U* 21.41 um2, 1084 fJ (area 0.66). 0.3 LSB: the same two cells as 0.2 LSB.
- Decision: CONFIRMED_0.1_0.2_0.3.

### Findings of an independent audit of the code and outputs (after the run)
- The decision and every number were reproduced (selections, K1, K2, K3 with an independent bootstrap, K5, K7). No error that changes a verdict.
- Baseline inverter scaling: sigma_delta_Y of INV_S is 10.9 mV, of which the inverter nMOS gives 10.8 mV, the pMOS 1.0 mV and the pull-down 0.3 mV (INV_Sx8: 3.78 / 0.36 / 0.05 mV). The frozen rule scales both inverter devices; in U*(0.1) the inverter is 23.2 of 33.9 um2 and the pMOS alone 17.2 um2, which does not reduce the offset. The frozen baseline therefore overstates the gain (post hoc below).
- The 0.1 LSB comparison is not at equal accuracy: U* measures 0.074 / 0.057 LSB, M* 0.093 / 0.095 LSB (unif, 1 y, all bounds); U* was selected with the 0.91 supply guard and a design error of 0.088.
- 0.3 LSB is not independent: both selections equal those at 0.2 LSB; U* is set by the clipping limit (smallest programmable U at every target), not by the error target.
- At 0.2 and 0.3 LSB the M* choice is set by the energy cap: smaller cells that meet error and clipping are excluded by 1.7 % (0.2 LSB, nearest 1102.8 fJ against 1084.3 fJ) and 0.13 % (0.3 LSB, 1085.7 fJ).
- K5 at 0.2 / 0.3 LSB is marginal: M* upper branch 196 of 3860 = 5.08 % at level 15 (Wilson lower bound 4.43 %; model 4.72 %).
- The noise clause of K3 does not discriminate (all cells 1.430-1.450 LSB with PCM noise).
- R1d does not compare the corrected upper clipping of the U-sweep rows (no stored reference exists); the 30 S4c rows cover it. R0d has no group in common with S4b or S4c and passes on an empty set. K7 rows at levels 13-14 compare about 0 with 0; the eight level-15 rows are informative (absolute differences up to 0.006).
- The config text "switching point unchanged" is not exact: V_Y* is 0.571 V for INV_S and 0.517 V for INV_Sx8 (simulated consistently; no effect on numbers). The "why" statement that no U meets 5 % holds for D = 0.2 V only: with D = 0.3 V, U with INV_S is programmable (25.3 um2 at 0.2 LSB, 64.7 um2 at 0.1 LSB).
- hashes() does not include experiments/P0_codesign_probe.py (footprint, pd_size, T_SENSE). The capacitive energy term counts the divider gates only.
- U*(0.1) uses the supply node and M*(0.1) the input remap; the energy difference (2746 against 1158 fJ) is mainly a node effect.

### Post hoc analyses (not part of the decision)
- `experiments/S4d_posthoc_baseline_variants.py` -> `results/S4d_posthoc_baseline_20261126_1958`: the selections repeated (design phase only) with inverters INV_Sn<m> (nMOS scaled by sqrt(m), pMOS kept) added to both spaces. Variant A (frozen rule) reproduces the S4d selections. Variant B (nMOS scaling): area ratios 0.60 / 0.55 / 0.68 at 0.1 / 0.2 / 0.3 LSB. Variant C (B with the U* error limit relaxed to 1.10 guard r*): 0.67 / 0.55 / 0.68. The new cells of B and C have not been evaluated in the system.
- Figures: `experiments/S4d_figures.py` -> `figures/S4d_area_split` (presentation only).
