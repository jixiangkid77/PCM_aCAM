# S4f protocol: does modelling re-exposed mismatch change the cell a designer signs off?

Frozen before the design phase. The plan is `experiments/S4f_config.json` and the code is `experiments/S4f_cell_system.py`. The code is a copy of `experiments/S4e_cell_system.py` with the changes listed below; through it, the S4c, S4b and S4 code is used unchanged.

## Why
S4e confirmed that the equal-divider co-design M* needs about two thirds of the area of the smallest programmable uniform-upsizing cell U*. Two points remained open. First, both designs are sized by the programmability limit. Second, nothing tested whether modelling re-exposed mismatch is what makes the difference.

Before this plan I ran an exploration on the design model only (`experiments/S4f_explore_design.py` -> `results/S4f_explore_20261126_2231`). No instrument or system result was computed. It extended D to 0.5 V and the targets to 0.05 LSB, and added designer B*:
- B* signs off with the static-mismatch proxy, calibrated once on P1 and including the shared-data-line residual.
- B* works under the same programmability limit and energy cap as M*.

In the S4e space (D <= 0.3 V), B* selects cells whose law-predicted error exceeds the target by these factors:

| Target | Law-predicted error / target |
|---|---|
| 0.05 LSB | 1.95 |
| 0.1 LSB | 1.11 |
| 0.2 LSB | 1.35 |
| 0.3 LSB | 1.13 |

The plan below was written after seeing this exploration. Its conditions (the S4e space and the four targets) were chosen to keep the S4e space unchanged; they were not chosen for the size of the effect.

## Known before the freeze
- System results already exist for two B* cells:
  - B*(0.05) is Mstar_r010: 0.093 / 0.095 LSB.
  - B*(0.1) is Mstare_r020: 0.106 / 0.109 LSB.
- System results also exist for M* at 0.1-0.3 LSB and for U*.
- New cells: B*(0.2), B*(0.3) and M*(0.05). K10 uses only these new cells.
- Prediction from the laws, stated here before the run:
  - B*(0.2) about 0.27 LSB, which would miss 0.22.
  - B*(0.3) about 0.34 LSB, which would miss 0.30 and is borderline against 0.33.
  - M*(0.05) about 0.033 LSB, which would meet 0.055.

## Changes against S4e
- B* is added: same space as M*, residual-aware proxy error, same clipping limit and energy cap.
- The 0.05 LSB target is added. No U* is expected there, so no energy cap is applied at 0.05 LSB.
- Reuse covers the S4e cells. New cells are named with an "f" (for example Bstarf_r020).
- R1f replaces R1e. It reproduces:
  - the S4d R1d checks;
  - the S4e selections at 0.1-0.3 LSB;
  - the exploration with D <= 0.3 V.
- The decide phase adds K9 and K10 and makes the attribution the decision.

## Criteria
- **Checks:** R1f, R0f, R2, units, the instrument checks, E5 C5, K1 and K7 (all as S4e).
- **K9 (sign-off accuracy).** Applies to every selected M* and B* cell, at all four targets, whether reused or new.
  - The system error must lie within 15 % of the law-based design error.
  - For every B* cell, the system error must be at least 1.30 times the proxy-based design error.
- **K10 (consequence, new cells).**
  - B*(0.2) must miss 1.10 × 0.2 LSB in the system.
  - M*(0.05) must meet 1.10 × 0.05 LSB.
  - B*(0.3) against 0.3 LSB is reported only.
- **M\* versus U\*:** K2, K5 and K3 per target, as in S4e; reported only.
- **Decision:** ATTRIBUTION_CONFIRMED if the checks, K9 and K10 pass; otherwise ATTRIBUTION_NOT_CONFIRMED.

## Limitations stated in advance
- Process and temperature: tt corner, 27 °C only.
- Metric: bound errors only, with no match-line effects or inference accuracy.
- Not modelled: replica mismatch and DAC quantization.
- Energy: static energy only; the capacitive term counts divider gates only. The exploration reports the variant with all gate capacitances.
- Area: a footprint proxy.
- Proxy calibration: B*'s proxy is calibrated on one cell (P1). A different calibration cell would move B*'s selections. That re-exposure and static mismatch scale differently across sizes is the reason such a proxy cannot hold everywhere, and is what this experiment tests.
- D range: the D range 0.4-0.5 V is reported from the exploration only (design model).

## Record

### Runs
- Exploration (design model only, before this plan): `experiments/S4f_explore_design.py` -> `results/S4f_explore_20261126_2231`, 22:31 to 23:05 JST; first selection logged 23:05.
- Plan frozen 23:08 JST: config 27885cbcba79..., code b913be0485e9..., protocol 5b797f05a9c7...
- `results/S4f_20261126_2308`: design 23:08 to 23:43 (R1f passed), smoke runs (instrument and system) 23:43 to 23:45, instrument 23:45 to 00:14, system 00:14 to 00:25, decide 00:25. The decide phase was tested on a scratch copy before the full run. No change to config, code or protocol between the freeze and the decision; all hashed files are identical across the six run_info files.

### Outcome
- Passed: R1f, R0f (three instruments, 24 arrays each, identical to S4b/S4d/S4e), R2, units, instrument checks, E5 C5, K1 (12 of 12, largest 1.6 %), K7 (18 of 18).
- K9, law clause: failed at Mstarf_r005, M*(0.05): system 0.0276 LSB against the law-based design error 0.0327 LSB (0.846, outside 0.85-1.15). The other seven rows lie at 0.92-0.98.
- K9, proxy clause: passed; system / proxy 2.01-2.60 for every B* cell.
- K10: passed. B*(0.2) = Bstarf_r020 measures 0.264 LSB (> 0.22); M*(0.05) = Mstarf_r005 measures 0.0276 LSB (<= 0.055). B*(0.3) = Bstarf_r030 measures 0.321 LSB (reported only; meets 1.10 x 0.3).
- M* against U* at 0.1-0.3 LSB: K2, K5, K3 pass (as S4e; ratios 0.672 / 0.548 / 0.680). No U* exists at 0.05 LSB.
- Decision: ATTRIBUTION_NOT_CONFIRMED.

### Known before the freeze but not listed above
- The S4c post hoc found the residual-aware proxy about 48 % low on average (system about 1.9 x proxy), so the K9 proxy clause was close to certain to pass.
- The S4e Record found the design error about 15 % conservative for the supply-node U*, so the symmetric 15 % window of the K9 law clause was tight.

### Findings of two independent audits (code and physics; recomputation and interpretation), after the run
- Both reproduced the decision and all numbers (selections, reuse mapping, K1, K2, K5, K7, K9, K10, the bootstrap with independent resamplers); no error that changes a verdict. Bootstrap 95 % interval of sys/law for Mstarf_r005: about 0.844-0.848, so the K9 failure is not sampling noise.
- The K9 failure sits in the sign-off metric, not in the laws: the design error averages the per-level error uniformly over the 16 levels, while the system has few thresholds at the top levels where the shared-data-line residual is largest. Weighted by the measured level histogram (the K1 prediction), the laws agree with the system within 1.6 % for every selected cell (Mstarf_r005: 0.0273 against 0.0276). Every sys/law ratio is below 1; the uniform-level sign-off is conservative by 2-15 %.
- B* depends on its calibration cell. k_b4 is fixed on P1 (0.42/0.15 um, k 1, D 0.2 V, top clipping 0.40), far from the selected cells (k 2-8, D 0.2-0.3 V, clipping <= 0.05). Across the six distinct selected cells, sys/proxy spans 1.17-2.60; the best single rescaling still leaves about +-49 %, against about +-8 % for the uniform-level laws. A designer who recalibrated at a cell near the design region (for example Mstar_r010, x 2.02) would select differently at 0.2 LSB; this was not tested. The agreement at Mstarf_r005 (1.17) comes from the residual, which proxy and laws share (about 85 % of the proxy there).
- For the new B* cells the proxy does not bind: Bstarf_r020 is the smallest cell in the whole space that meets the clipping limit, and Bstarf_r030 is the smallest that meets clipping and the energy cap (1093.9 fJ). A designer without an error model would select the same two cells. K10 shows that the proxy fails to reject them, not that its size scaling steers toward a wrong geometry. The proxy binds only at 0.05 and 0.1 LSB (pre-freeze cells; at 0.1 LSB the 8.849 um2 cell is rejected at 0.1015 against 0.100).
- K10 is robust to the 0.2 LSB energy cap: under the 1093.9 fJ cap B*(0.2) would be Bstarf_r030 (0.321 LSB), which also misses 0.22.
- Against the 1.10 x r* system criterion used for M* and U*, B* meets the target at 0.1 LSB (1.088 / 1.10) and 0.3 LSB (0.321 / 0.33) and misses at 0.05 LSB (1.91 x, pre-freeze cell) and 0.2 LSB (1.32 x, new cell). Area of M* against B*: 3.34 x (0.05), 1.22 x (0.1), 1.09 x (0.2), 1.002 x (0.3).
- M*(0.05) sits at the corner of the space: every cell meeting 0.05 LSB and the clipping limit uses the largest divider (1.68/8.0 um) and D 0.3 V; the residual is about 60 % of its design error.
- Dependence on the space (exploration, design model only): with D up to 0.4 V B* equals M* at 0.1-0.3 LSB; with D up to 0.5 V B* differs only at 0.05 and 0.2 LSB; with the gate-capacitance energy B* equals M* at 0.3 LSB. With D up to 0.4 or 0.5 V a U* exists at 0.05 LSB and is smaller than M* (M*/U* 1.37 / 1.11). The attribution effect at 0.1-0.3 LSB exists only for D <= 0.3 V.
- K7 has little power here (absolute tolerance 0.03 against probabilities <= 0.04; relative differences up to 6.5 x at level 14 pass). K5 at Mstare_r030 (upper branch 5.52 %) passes only through the Wilson lower bound and is still not flagged, as in S4e.
- Minor: the column proxy_lsb means the static proxy without the residual in predictions.csv and the residual-aware proxy in attribution.csv; e_proxy is not stored in the space files, so B* can be re-audited only through the exploration; selection gains a non-target key design_values; K9 rows are not independent (8 rows, 6 cells, 3 new); not_independent compares (M*, U*) pairs only; K10 both_new is computed but not gated; the final design log line still says R1e; adding the residual on top of k_b4 (calibrated on P1's system rms, which contains P1's residual) counts P1's residual twice (+0.3 % at P1).

### Post hoc
- Figures: `experiments/S4f_figures.py` -> `figures/S4f_attribution` (presentation only): (a) uniform-level laws, level-weighted laws and P1 proxy against the system for the six selected cells; (b) system error / target of M* and B* per target.
