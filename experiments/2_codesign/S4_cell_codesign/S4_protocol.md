# S4 protocol: cell-level co-design and system-level evaluation

Frozen before the design phase. Plan: `experiments/S4_config.json`; code: `experiments/S4_cell_system.py`.

## Why
P0-P0d designed one branch at a time. Two things change at the level of the 6T2M cell:

1. One data line drives both dividers. The input remap therefore uses one map, taken from the lower branch's nominal curve, for both bounds. An upper bound whose divider curve has a different shape (another V_DS, another geometry) keeps a systematic residual after the remap. E4 already reported it (P1 0.103, P3 0.225 LSB maximum with INV_S). Before freezing this plan I recomputed it from nominal curves; my calculation reproduces the E4 values (0.10258 and 0.22533 LSB), and with the small inverter INV_M that P0b part B chose for the upper branch it reaches 0.2-0.7 LSB rms for some geometries. A per-branch design is therefore not a cell design.
2. The cell has one node, one D and, in the E4 cell, one pull-down size for both branches.

And a design method only matters if it survives the system: forest thresholds, clipping at g_max, AIHWKit programming, drift and read noise, the replica estimate of the drift factor.

## Part A: cell-level co-design (design phase)
- Space: node x D (0.15/0.2/0.3 V) x pull-down size (x1-x16, both sides) x inverter (INV_S, INV_M) x lower divider (18) x upper divider (18) = 19440 cells, tt, 27 C, E4 library.
- Cost model: P0 laws for the lower branch, E3b laws for the upper branch, plus the shared-data-line residual for the upper bound with the input remap (in quadrature). Guards from P0d (remap 1.00, supply 0.91). Area: six transistors; energy: static energy of both branches after one year plus the data line.
- Designs for r* = 0.1, 0.2, 0.3 LSB: U (uniform upsizing of the E4 cell: dividers and pull-downs scaled together, INV_S, D 0.2 V), M (co-design, energy <= U), N (the same co-design without the residual term, ablation), and the E4 cells P1 and P3 as anchors.

## Part B: instruments
- E4 build_instrument (unchanged; 2000 instances, E4 draws) once per circuit group (pull-down size, inverter); cells take their lower pool from the lower geometry and their upper pool from the upper geometry.
- Checks per geometry and cell: E4 C1, C2, C3, C6; C4 against the design-phase sigma predictions (15 %).
- R0: the rebuilt P1 and P3 pools must equal the stored E4 instrument.

## Part C: system
- E5.4 (unchanged code) for every cell: 5 datasets x 3 splits x 20 seeds, conditions all and unif, nodes none/remap/supply/ideal, 13 times; E5 check C5.
- Added: under uniform drift, the rms over the bounds that were not clipped at programming, the clipped fraction and the threshold-level histogram.
- R0b: P1 and P3 must reproduce the stored E5.4 curves.

## Criteria
- R1: the lower-branch predictions reproduce P0. R2: the residual of the design phase equals the E4 C2 residual of every cell within 0.002 LSB.
- K1 (laws in the system): unclipped bounds, uniform drift, 1 y: system rms within max(15 %, 0.02 LSB) of the prediction weighted with the cell's own threshold histogram, for >= 90 % of the comparisons (all cells, both types, both nodes) and for every M cell at its node.
- K2 (targets in the system): every M(r*) <= 1.10 r* for both types.
- K3 (payoff): A(M) <= 0.80 A(U), E(M) <= E(U), and with PCM noise (1 y) M within 0.02 LSB of U or better for both types.
- CONFIRMED if R0, R0b, R1, R2, the instrument checks, E5 C5, K1, K2 and K3 pass; otherwise the failures are reported and the claims restricted.
- Report only: N versus M; array intervals at 1.25/1.5/1.75 LSB versus cell area; clipped fractions; P1 and P3.

## Limitations stated in advance
- Bound errors only: no match-line crosstalk or accuracy (E4 arms); tt, 27 C only; compensation-circuit errors (replica mismatch, DAC quantization) not included; settling not included.

## Record (added after the run; nothing above was changed)

### Runs
- Design phase: `results/S4_20261125_2338` (2026-11-25 23:38-23:41 JST); config sha256 51fe5d26..., protocol 7ab1fd74..., code c58c4599...; cells.json 8d3d51dc...; 18002 of 19440 cells feasible; R1 passed.
- Smoke runs (40 instances; iris and wine, one split, one device seed; program check only): `instrument_smoke/`, `system_smoke/` in the same folder.
- Full run: instrument phase 2026-11-26 00:30-01:05 JST (groups k1_INV_M, k1_INV_S, k32_INV_S, k12_INV_S; 2000 instances each), system phase 01:05-01:34 (7 cells), decide phase 01:34. Code sha256 015d4048... for these three phases.

### Changes before any instrument or system result
1. Instrument phase: the pull-down sensitivity table of the design phase has string keys ("1", "2.0", ...); my lookup used "1.0" and stopped with KeyError in the first smoke run. The lookup now converts the keys to numbers. Only the C4 reference sigma depends on it.
2. System phase: E5 is loaded with importlib; the worker processes could not unpickle E5.job_e54 (PicklingError in the smoke run). The module is now registered in sys.modules before it is executed. No computation changed.
3. Environment: two ngspice processes in parallel ran about 14 times slower than one (113 s versus 7.9 s for the same job) because their OpenMP threads spin while waiting on the two cores; the first smoke run hit its time limit. All later runs set OMP_WAIT_POLICY=PASSIVE (10.7 s). This only changes how idle threads wait; R0 shows that the rebuilt P1 and P3 pools equal the stored E4 instrument exactly.
4. A rerun of the design phase with the final code (015d4048...) reproduced cells.json, cell_space.csv, u_sweep.csv and config_used.json byte for byte. The rerun folder was moved out of results/.

### Outcome
- R0, R0b, R1, R2, the instrument checks (C1-C4, C6), E5 C5, K1 and K2 pass. K3 passes at 0.2 and 0.3 LSB and fails at 0.1 LSB: U has no solution up to k = 64 (input remap 0.138 LSB at k = 64; supply 0.289 LSB, limited by the fixed INV_S), so the no_solution rule applies.
- Decision: NOT CONFIRMED. The claims are restricted to what passed.

### Deviations and gaps found in an independent audit of the code and outputs (after the run)
- K1 tolerance: the code uses max(15 % of the system value, 0.02 LSB); the plan says 15 % of the prediction. Both give 28 of 28 passes.
- When U has no solution (0.1 LSB), the code sets no energy cap for M (the plan does not cover this case). M_r010 therefore uses 1247 fJ, about twice any U cell.
- M_r030 is the same cell as M_r020, so K1 has 24 distinct comparisons and the 0.3 LSB results are not independent evidence. At 0.3 LSB the energy cap, not the error target, decides the selection.
- K2 is evaluated on the bounds that were not clipped at programming, as frozen. On all bounds M_r020 reaches 0.229 / 0.234 LSB (lower / upper, uniform drift, 1 y), above 1.10 x 0.2 LSB; the error is present from programming on (0.160 / 0.152 LSB at t0). With D = 0.15 V and the minimum pull-down, 25 % of the top-level bounds are clipped.
- The energy model (taken from P0) does not include the static current of the upper-branch inverter. Measured afterwards (post hoc, below): INV_M draws up to 6.6 uA from 1.8 V, INV_S up to 0.45 uA.
- The module docstring says the decide phase writes tables.md; it writes intervals.csv and K1_rows.csv instead. The code was left unchanged.

### Post hoc analyses (not part of the decision)
- `experiments/S4_posthoc_quadrature.py` -> `results/S4_posthoc_quad_20261126_0142`: PCM-noise floor (ideal node) and re-exposed error combine in quadrature within 1.1 % for the M and U cells; the rms rises 0.061-0.064 LSB per e-fold of time near 1-3 y, so 0.01 LSB moves the 1.5 LSB interval by about 17 %. The first run stopped at a KeyError (the t0 rows are stored under node "t0") before writing any output; the empty folder was removed.
- `experiments/S4_posthoc_u_extension.py` -> `results/S4_posthoc_uext_20261126_0145`: the same cost model reaches 0.1 LSB with U only at k = 192 (69.4 um^2, 766 fJ); k = 64 reproduces u_sweep.csv exactly.
- `experiments/S4_posthoc_inverter_current.py` -> `results/S4_posthoc_inv_20261126_0152`: inverter supply current versus input voltage (nominal, tt, 27 C).
- `experiments/S4_posthoc_corrected_cost.py` -> `results/S4_posthoc_cost_20261126_0155`: the selection with the inverter current and a programmability limit (top-level clipping <= 5 %): area M/U 0.24 (0.1 LSB, against the extrapolated U), 0.56 (0.2 LSB), 1.04 (0.3 LSB) at equal energy. Design-time only; none of these cells has been evaluated in the system.
- Figures: `experiments/S4_figures.py` -> `figures/S4_interval_area`, `S4_rms_time`, `S4_laws_system` (presentation only).
