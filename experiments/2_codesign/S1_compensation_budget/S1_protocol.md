# S1 protocol: the errors of the drift compensation itself in the cell error budget

Frozen before the first phase. The plan is `experiments/S1_config.json` and the code is `experiments/S1_budget.py`. Cost model, spaces (D <= 0.3 V), guards, rules and the 25 PVT points are those of S4j/S4l at the E4 window (shift 0).

## Why
The S4-S4l sign-off contains only the transistor part of the bound error (e_cell). The replica estimate of the drift factor and the resolution of the data-line and supply-line DACs were measured in E5 for the anchors P1 and P3 and are listed as not modelled in every S4 protocol. A design method must state the whole budget, and the comparison of the two designs must hold with it. The data-line DAC term depends on the slope of the cell's input map, i.e. on the divider and pull-down sizing and on D, so it is not common to both designs; the replica and supply-DAC terms depend only on the window, the node and D.

## Terms (definitions; first-order, both nodes)
- Gain: a relative error g of the applied drift factor moves a bound programmed at G_l to G_l / (1 + g): de_l = 15 (1/(1+g) - 1) G_l / dg.
- Replica: q(N) = rms(a_inf / a_hat - 1) over arrays for N replicas at the window centre (E4 estimator, AIHWKit model, 1 y); e_rep = 15 q(N) rms_l(sqrt(E[(G_l(t)/a_inf)^2])) / dg. It is common to all bounds of an array and is added in quadrature as an rms over arrays.
- Data-line DAC: rounding a bound's switching voltage to a grid of step Delta moves it uniformly within +-Delta/2, a threshold shift Delta_V / M'(theta_l) in x; e_DL = 15 Delta / sqrt(12) rms_l(1 / M'(theta_l)). M is the cell's 1-y input map from the nominal lower-divider curve (current a(1y) G(x) D at the input-remap node, G(x) D at the supply node). Full-scale grid Delta = 1.8 V / (2^b - 1); span-trimmed grid Delta = (M(1) - M(0)) / (2^b - 1).
- Supply-line DAC (supply node only): worst-case rounding of V_SL = V_sp + D / a_hat by +-Delta/2 scales every bound current by 1 + gamma, gamma = Delta a / (2D): e_SL = 15 gamma rms_l(g_l / dg).
- Total: e_tot = sqrt(e_cell^2 + e_rep^2 + e_DL^2 + e_SL^2).

## Design rule with the budget
U: e_cell <= guard x sqrt((1.10 r*)^2 - e_add^2); M: e_cell <= guard x sqrt(r*^2 - e_add^2); e_add = sqrt(e_rep^2 + e_DL^2 + e_SL^2) of the row (at the point); clipping, energy cap and ties as S4j. Reference setting: 1024 replicas, span-trimmed 8-bit data-line DAC, 10-bit supply-line DAC (1.8 V). Sensitivity at tt: 256 and 4096 replicas, full-scale 8- and 10-bit data-line DAC, 8-bit supply DAC.

## Checks
- R1s (laws against E5, 6T2M, P1 and P3 with the S4b anchor geometries, 1 y, occupancy-weighted levels as the E5 bounds): gain (variant c, unif, both nodes, 8 gains), replica (q(N) and a_hat deviation against variant d; added rms, condition all), data-line DAC (unif, both nodes, full and span grids, 6-12 bits), supply DAC (unif, +-half, 6-12 bits). Entries with an E5 value between 0.01 and 0.5 LSB must agree within 15 %.
- R2s: with all terms 0 the tt selections equal the S4l shift-0 selections and the PVT selections at 0.2/0.3 LSB equal the S4j main selections.

## Criteria
- B0: R1s passes for all four terms: COMPENSATION_LAWS_HOLD, else COMPENSATION_LAWS_FAIL_<terms>.
- B1 (tt, reference setting): at 0.2 and 0.3 LSB A(M) <= 0.80 A(U) and E'(M) <= E'(U): BUDGET_TT_ADVANTAGE_<targets> / NONE.
- B2 (25 PVT points, linear PCM, reference setting): the same: BUDGET_PVT_ADVANTAGE_<targets> / NONE.
- Reported: term breakdown of every selection; 0.1 LSB at tt; the sensitivity settings; the smallest full-scale DL DAC resolution of each selection with e_DL <= 0.25 r*; q(N). B1/B2 only if B0 and R2s pass.

## Known before the freeze
- E5 (run of record, reported 2026-10-24): gain limits 1.08-1.17 % for 0.1 LSB added; a_hat rms deviation at 1 y 3.47 / 1.66 / 0.92 / 0.42 % for N = 16 / 64 / 256 / 1024; smallest N for 0.1 LSB added 256; smallest DL DAC 10 (P1) / 8 (P3) bits full scale and 6 bits span-trimmed; supply DAC 8 bits. Three single E5 rows were seen while reading the file formats (config, known_before).
- Program check before the freeze (one non-anchor row, divider 0.84/1 um, pull-down 4x, D 0.3 V, at tt, and a small replica sample of 200 arrays): the functions run and give finite terms (replica about 0.045 LSB at N = 1024; span-trimmed 8-bit DL about 0.02 LSB; full-scale 8-bit DL about 0.18-0.24 LSB for that row). No anchor term, no E5 comparison and no selection with the budget was computed.

## Limitations stated in advance
- As S4j/S4l: isothermal, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation at PVT points.
- Only the resolution of the DACs; no DAC nonlinearity, offset, area or energy; no circuit of the replica read-out; staleness between replica updates not included (E5 update rule).
- The replica term uses the AIHWKit model at the E4 window centre; the PCM model is not temperature dependent, so the term is the same at every PVT point.

## Record (after the freeze)

### Run
- Freeze: code and config 22:15:14, protocol 22:15:51; init 22:15:55 (results/S1_20261129_2215).
- laws 22:16:01-22:16:12; tt and pvt in two parallel processes from 22:16:13 (tt ended 22:16:47, pvt 22:41:17); decide 22:41:19. The same 37 hashes in every phase.

### Corrections
- Config known_before says the analytic terms "have not been evaluated on any cell before the freeze"; the protocol's program check evaluated them on one non-anchor row (divider 0.84/1 um, pull-down 4x, D 0.3 V) without any comparison with E5 and without any selection. The protocol statement is the accurate one.

### Decisions
- B0 COMPENSATION_LAWS_FAIL_replica. Gain 64/64 within 15 % (ratios 0.983-1.010), data-line DAC 69/69 (0.926-1.038), supply-line DAC 40/40 (0.983-1.009), a_hat deviation 4/4 (0.947-1.046); replica added rms 31/32: all eight N = 256 entries at 0.845-0.870, one of them (P3 L6T supply) outside 15 %; N = 16 / 64 / 1024 at 0.97-1.06.
- R2s passes (tt at 0.1 / 0.2 / 0.3 LSB, PVT at 0.2 / 0.3 LSB).
- B1, B2 GATE_FAILED. The computed rows, reported only: tt 0.548 / 0.680 (selections identical to the zero setting), 25 points 0.601 / 0.601 (identical to S4j main), energy condition met.
- Reported: tt 0.1 LSB 0.672 -> 0.762 (U 17.56 -> 21.25 um2, M 11.79 -> 16.19 um2). Reference terms at tt: replica 0.046-0.053 LSB (supply rows include e_SL 0.015), span-trimmed DL 0.019-0.023 LSB. Data-line spans at tt: U 0.11-0.13 V, M 0.14-0.28 V; smallest full-scale DL resolution for e_DL <= 0.25 r* at 0.2 LSB: U 11 bits, M 10-11 bits. Sensitivity at tt: 256 replicas: no U at 0.1, 0.548 / 0.680; 4096: 0.820 / 0.548 / 0.680; full-scale 8-bit DL: no U at 0.1 and 0.2, 0.548 at 0.3; full-scale 10-bit DL: 0.513 / 0.548 / 0.680; 8-bit supply DAC: 0.602 / 0.548 / 0.680. q(N) = 0.0345 / 0.0173 / 0.0087 / 0.0043 / 0.0022 for N = 16 / 64 / 256 / 1024 / 4096.

### Audit (two independent reviews, each finding checked)
- No finding changes a verdict; both reproduce the decisions; B reproduces q(N) within 1.3 % and one entry of each term against E5 within about 1 %.
- The B0 failure is a property of the check: the 32 replica entries are 4 comparisons (one a_hat draw per array serves P1, P3, both types and both nodes); E5 weights arrays by their bound counts (effective about 164 arrays), and its realized replica factor at N = 256 is about 1.14 times the large-sample value. The 15 % tolerance did not allow for this.
- At 0.2 and 0.3 LSB the budget does not bind at tt (margins 42-98 %); the selections are set by clipping, the area grid and the energy cap. The only tight case is M over the 25 points at 0.2 LSB (e_cell / budget 0.974 at sf85).
- The replica error and the worst-case supply-DAC error are common to an array; the sign-off budgets them as an rms over arrays (a 3-sigma array at N = 1024 is shifted by about 0.14 LSB).
- The data-line DAC term is nearly design-neutral with a span-trimmed grid and favours the equal-divider design with a full-scale grid (larger span); span trimming hides a finer absolute step for U (0.51 against 1.10 mV); DAC offset and nonlinearity are not modelled.
- Minor: e_SL evaluated at 1 y only (twice as large right after programming; the worst-case rule is sqrt 3 above uniform rounding); the span-trimmed DL is re-trimmed at every PVT point; no full-scale DL bits and no worst-point breakdown for the PVT selections; R2s PVT compares with S4l shift 0 (equal to S4j main); replica staleness not included (1 % gain error 0.087-0.089 LSB).

### Post hoc (after the decisions; not part of the plan)
- `experiments/S1_posthoc_e5replica.py` -> `results/S1_posthoc_e5replica_20261129_2242`: the E5 replica draws regenerated from the E5 streams (a_hat deviation identical to e52_ahat.csv at every N); the same law with the realized factors of each array, weighted by its own bound counts (S4k occupancy_splits.json), reproduces all 32 E5 entries within 0.984-1.012.
- `experiments/S1_posthoc_pvt_sens.py` -> `results/S1_posthoc_pvt_sens_20261129_2250`: 25-point selections with 256 and 4096 replicas. 256: 0.2 LSB M changes to dac_remap D 0.2 V, pull-down 8x, INV_Sn2, 0.84/2 um (14.15 um2), ratio 0.645; 0.3 LSB 0.601. 4096: 0.601 / 0.601. U unchanged (21.92 um2) in every case; energy condition met.
- `experiments/S1_figures.py` -> `figures/S1_compensation_budget` (presentation only).

### Reading
- The four first-order terms describe the E5 measurements; the frozen check failed on the sampling of the E5 reference, not on the laws.
- With the replica estimate and both DACs in the budget, the 0.2/0.3 LSB selections at tt and over the 25 points are unchanged at the reference setting and change only for M over the 25 points at 0.2 LSB with 256 replicas (ratio 0.645). These are post hoc readings, since the gate failed.
- A full-scale data-line DAC needs 1-2 more bits for the uniformly upsized cell than for the equal-divider cell, because the divider sizing sets the span of the input map.

### Later note (2026-12-11)
- The statement that the budget does not bind at 0.2 and 0.3 LSB (margins 42-98 %), and that the selections are unchanged at the reference setting, holds for the cells of this step (S4j/S4l selections, tt and 25 isothermal points).
- It does not hold for the cross-temperature selections signed off over the drift range: S5e post hoc 2 finds at least 39 of 144 S5e cell records over this budget, and S5f repeats the selections with the budget in the sign-off.
- S5f uses the terms of this step although gate B0 failed; the Audit and the post hoc above give the reason for that failure (sampling of the E5 reference).
- S5g counts two supply-line DACs per array (E6: one adjustable supply per branch type). The term e_SL of this step is the error of one bound, which sees the DAC of its own branch type, so the number of DACs does not change it.
