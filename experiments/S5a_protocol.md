# S5a protocol: post-layout settling, search time, energy per search, match-line load and leakage weight of the final cells

Frozen before the smoke run. Plan: `experiments/S5a_config.json`; code: `experiments/S5a_postlayout_ppa.py` and `experiments/S5_pex.py`. Inputs, read only:
- S4x (run `results/S4x_20261208_1920`): the final C and G groups (selections signed off over the drift range) and the layouts of the cells S4v added;
- S4s (run `results/S4s_20261206_0117`): the S4me / S4md (one temperature) groups and the layouts of all other cells.

## Why
- The selections use a DC cost model (error, clipping, static energy, area) with no delay term.
- A reader can ask whether the co-design buys its area advantage with search delay or search energy.
- S5a measures both designs of every distinct (U, M) pair of the representative groups from the drawn layouts with extracted parasitics:
  - at tt 27 C, at the slow end (ss, read at -40 C, 1.62 V) and at the fast end (ff, read at 85 C, 1.98 V), programmed at 27 C at the condition's corner and supply;
  - at both ends of the drift range (a = 1 and a(1y)).

## Design
- Pairs: the distinct (U, M) pairs of the C and G groups (S4x) and of S4me / S4md (S4s) at 0.2 and 0.3 LSB: 19 pairs, 32 cells.
- Extraction (`S5_pex.py`):
  - magic, style ngspice(orig), all coupling and substrate capacitances (no threshold);
  - source and drain areas and perimeters from the diffusion of each net, shared by width;
  - body of every nMOS at VNB, of every pMOS at VPB;
  - no wire resistance (check R5a bounds it).
- Setting per (cell, condition, a):
  - programming at P by nominal threshold verify (S4q, E6);
  - at R the PCM conductance is a G (linear, 0.5 fF electrode capacitance at its divider node);
  - supplies V_sp,nom(R) + D (input remap) or + D / a (supply node); input map of the nominal lower divider at R.
- Settling (E6 definition):
  - both bounds at the same level, 16 levels;
  - the data line steps from M(x_prev) to M(theta), x_prev = 0 and 1;
  - settling time = last exit of the decision node (X lower, Z upper) from the band of its DC values at theta +- 0.01 LSB.
  - Transient: step 10 ps, maximum step 0.1 ns, stop 1.2 us; a job with an unsettled case is run once more to 6 us.
- Match line: 16 extracted cells and 50 fF.
  - Precharge charge: line ramped 0 -> VDD in 10 ns with every pull-down off; per cell (Q / VDD - C_SA) / 16.
  - Sense time t_s: cell under test at V_sw(R), the other pull-downs off, from VDD to VDD / 2.
  - Two passes: over 20 us, then over 1.5 times the first result, each in 4000 steps.
- Leakage weight:
  - the largest DC match-line current of a matched cell one LSB inside both bounds (lower at j, upper at j + 2, input j + 1, j = 0..13);
  - divided by 100 nA W/L of its lower pull-down.
- Energy per search:
  - static power (mean over 16 x 16 DC points) times the search time (largest settling time plus t_s);
  - plus the data-line charge times VDD;
  - plus C_ML,cell VDD^2.
- Run: one worker. Two ngspice processes in parallel ran each transient about 15 times slower than one alone (dev run). Planned segments (`--budget-min`) are available if needed; each start is recorded.

## Known before the freeze
- Program checks: the code was run on the smoke pair p00 at tt27, in a scratch folder outside the repository, three times as the settings were fixed.
- First run (maximum step 50 ps, stop 2 us, match line in 0.2 ns steps over 20 us):
  - R1a-R3a passed;
  - M (c03) settles in 221 / 381 ns (a = 1 / a(1y)), U (c29) in 374 / 525 ns;
  - t_s 370.2 / 400.3 ns; C_ML per cell 3.295 / 3.961 fF.
- Changes before the freeze:
  - maximum step 0.1 ns (the settling times of c03 at a(1y) changed by at most 0.014 ns);
  - stop 1.2 us (rerun 6 us);
  - the two-pass sense time (same t_s);
  - one worker;
  - the references (V_sw, V_sw,up, V_Y*, divider curves) from the extracted nominal cell instead of merged devices, because fingered devices fall into other model bins (S5d dev: 33 mV in V_Y* of x03; c03 11 mV); merged values are reported;
  - R2a extended to the upper branch where P = R and a = 1;
  - the I-V floor of the map curves raised to 1 nA (hot leakage made the 1 pA floor fail at 85 C in S5d dev).
- Final dev run (same pair and condition, final code): R1a-R3a passed.
  - M (c03): settling 251 / 426 ns, t_s 370.2 ns, energy per search 1.74 / 1.25 pJ.
  - U (c29): settling 374 / 525 ns, t_s 400.3 ns, energy per search 2.14 / 1.45 pJ.
  - Leakage weights 0.797-0.798 and 0.795.
  - R5a: largest wire resistance 322 ohm (c03) and 450 ohm (c29); R_max C_max is 3e-4 of the shortest settling time.
  - Static energy dominates the energy per search (above 99 %).
- The leakage of a matched cell one LSB inside its bounds is about 0.8 of the switching current at high levels (D Delta G / G sets the divider swing per LSB). The planned crosstalk criterion (all other 15 cells leaking during t_s) is therefore replaced by the leakage weight, the quantity of the row model the forest system already uses; the weights of c03 and c29 at tt were 0.797 and 0.795.
- In the dev run the lower node X settled late (up to 391 ns) because the upper output Z couples into it while Z moves (intra-cell coupling).

## Checks
- **R1a**: every extracted device equals the drawn device (width, length and finger count; 1 nm).
- **R2a**: at theta the lower decision node equals V_sw(R) within 0.001 LSB.
- **R3a**: every transient case settled; the lower decision node at the stop time equals its DC value within 0.001 LSB.
- **R4a** (independent check, `experiments/S5a_independent/s5a_independent_check.py`, written from this protocol and the plan without reading `S5a_postlayout_ppa.py`): a fixed sample of jobs re-simulated with its own netlists from the stored subcircuits. Settling within 3 % (or 0.5 ns); static power and leakage within 1 %; t_s and C_ML within 1 %.
- **R5a** (reported, not gating): wire resistances of the cells with the largest and the smallest layout area. Reported: largest value, R_max C_max against the shortest positive settling time, and the smallest PCM resistance.

Decisions only if R1a-R3a pass; final only if R4a passes.

## Criteria (per pair, the largest M/U ratio over the three conditions and both drift ends)
- **Q1a**: SETTLE_M_LE_U_<n>/<N>, settling time (largest over levels, x_prev and both branches).
- **Q2a**: SEARCH_TIME_M_LE_U_<n>/<N>, settling time plus t_s.
- **Q3a**: ENERGY_M_LE_U_<n>/<N>, energy per search.
- **Q4a**: ML_LOAD_M_LE_U_<n>/<N>, match-line capacitance per cell.
- **Q5a**: LEAK_WEIGHT_M_WITHIN_5PCT_OF_U_<n>/<N>. The margin is set because the weight depends on D, the level spacing and the pull-down's subthreshold slope rather than on the sizes.
- **Reported**:
  - all ratios with their range;
  - per cell: absolute settling (both branches), t_s, search time, the energy components, C_ML, leakage and weight;
  - the extracted node capacitances.

## Not modelled
- Wire resistance in the simulations (bounded by R5a).
- The PCM device beyond a linear conductance and 0.5 fF.
- The data-line driver and its wire (the load is reported as a charge).
- Array periphery (S5c) and PCM read noise.
- Mismatch (S5d).

## Record (after the freeze)

### Run
- Frozen at commit 40141a0.
- Smoke run `results/S5a_20261209_0020_smoke`: R1a-R3a pass, the same values as the final dev run.
- Main run `results/S5a_20261209_0021` (00:21-01:31 JST, one worker): 19 pairs, 32 cells, 192 cell jobs, 96 match-line jobs.
  - 61 jobs needed the 6 us rerun.
  - The run's log records progress only, so the S5b predictions could be written before the values were read.
- First decide: R3a failed. 10 jobs (U cells c30, c41, c43, c54, c55 at ss -40 C, both drift ends) still had upper-branch cases outside the band at 6 us (last deviation 0.010-0.013 LSB, still approaching).
- Amendment 1 (`experiments/S5a_amendment_1.json`, commit 5841cb6):
  - those jobs were run once more to 60 us (maximum step 5 ns);
  - the new records supply only the cases that were unsettled;
  - plan and criteria unchanged.
- Seen before the amendment: the gate, the unsettled list and the pair ratios.

### Checks
- R1a passes: extracted devices equal the drawn devices (largest deviation 2e-13 nm).
- R2a passes:
  - lower node at theta within 4.9e-5 LSB of V_sw(R);
  - upper node within 4.1e-4 LSB where P = R and a = 1 (32 jobs);
  - elsewhere the nominal upper bound carries the two-point residual of the map, at most 0.24 LSB (reported).
- R3a passes after amendment 1: every case settled; at the stop time the lower node is within 3.9e-4 LSB of its DC value and the upper within 0.011 LSB.
- R4a passes (`independent_check.json`). The check was written without reading the experiment code and run on the main run including amendment 1.
  - Sample: pair p00 (c29, c03) at the three conditions and both drift ends, with their match lines; 846 values compared, none failed.
  - Largest deviations: settling 0.27 of the tolerance (lower branch, per case), 0.4 % at the maxima; static power and leakage 1e-5 relative; t_s and C_ML 9e-6 relative.
- R5a (reported): largest wire resistance 406 ohm (c43, largest cell) and 282 ohm (c11, smallest). R_max C_max is 0.2 % of the shortest settling time; the smallest PCM resistance is 44 kohm.

### Decisions
- Q1a: SETTLE_M_LE_U_15/19.
- Q2a: SEARCH_TIME_M_LE_U_14/19.
- Q3a: ENERGY_M_LE_U_15/19.
- Q4a: ML_LOAD_M_LE_U_16/19.
- Q5a: LEAK_WEIGHT_M_WITHIN_5PCT_OF_U_6/19.

### Reported
- Worst M/U ratio per pair over conditions and drift ends:
  - settling 0.22-1.22;
  - search time 0.44-1.27;
  - energy per search 0.47-1.25;
  - C_ML per cell 0.45-1.11;
  - leakage weight 1.01-2.00.
- Pairs where the co-design is worse:
  - settling: p00 1.09, p04 1.22, p05 1.05, p08 1.05;
  - search time: p00 1.01, p04 1.09, p05 1.04, p11 1.25, p12 1.27;
  - energy: p00 1.01, p05 1.05, p11 1.23, p12 1.25;
  - C_ML: p05 1.02, p06 1.11, p11 1.05.
  - In p11 and p12 the baseline uses the supply node and the co-design the input remap. The pull-downs have the same W/L (2.8), so the same switching current at V_DS = VDD. The co-design's is minimum length (0.42/0.15 um against 1.33/0.475 and 1.455/0.52). Its sense time is 1.41-1.54 times longer. Interpretation, not separately tested: the short device loses more current as the match line falls.
- Absolute values:

| condition | settling (ns) | t_s (ns) | energy per search (pJ) | leakage weight |
|---|---|---|---|---|
| tt 27 C | 111-1669 | 337-479 | 0.97-9.89 | 0.40-0.81 |
| ss, read at -40 C | 1119-15843 | 307-450 | 2.58-61.6 | 0.34-0.77 |
| ff, read at 85 C | 81-1049 | 365-572 | 1.76-7.18 | 0.46-0.94 |

- C_ML per cell 2.49-5.95 fF. Static energy is at least 98.7 % of the energy per search.
- The microsecond settling at ss -40 C is set by the inverter output Z (the upper pull-down gate) of every cell. S5b finds its pole at tau 1-3 us for the slowest baselines.
- Leakage weight: with the supply node the divider swing per LSB grows as D / a, so supply-node baselines leak less than input-remap co-designs (1.6-2.0 in p11-p18). Among input-remap pairs the ratio is 1.01-1.28.
- Cell-level against merged-device references: V_sw equal (single-finger pull-downs), V_Y* up to 28 mV apart (fingered inverters).

### Limitations
- As in the protocol.
- Settling of the nominal cell only (mismatch in S5d).
- Both bounds at the same level.
- The periphery's delay and energy are not included.

### Later note (2026-12-11)
- "Final cells" in this step are the S4v/S4x selections and the S4md/S4me cells (19 pairs). S5e and S5f replaced most of them: 5 of the 19 pairs (p07, p09, p13, p14, p15) are S5f pairs.
- The labels Q1a-Q5a therefore describe those 19 pairs. In S5e and S5f the delay condition is part of the selection.
- The co-design is slower or costs more per search than its baseline in 6 of the 19 pairs: p00, p04, p05, p08, p11 and p12 (settling 4, search time 5, energy 4).
