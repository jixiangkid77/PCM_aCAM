# S4l protocol: a real clipping remedy for both designs (shifted conductance window)

Frozen before the first phase. The plan is `experiments/S4l_config.json` and the code is `experiments/S4l_window.py`. Cost model, spaces (D <= 0.3 V), guards, rules and the 25 PVT points are those of S4j.

## Why
S4k K19: with an ideal, free clipping remedy for the baseline, the area advantage of the equal-divider co-design at 0.2/0.3 LSB disappears; it is a programmability advantage. A real remedy has a cost. The simplest one places the programmed window [g_lo, g_hi] = [2.5, 22.5] uS lower by s, which raises the headroom below G_MAX = 25 uS (ln(G_MAX/g_hi) 0.105 -> 0.198 at s = 2 uS) while the window width (20 uS per 15 LSB) stays the same. It is offered to both designs as a design parameter.

## Design
- Shifts s in {0, 0.5, 1.0, 1.5, 2.0} uS. In the model the window enters through g_lo and g_hi only; transistor data (pull-down, V_Y*, divider curves) are shared between shifts at a point.
- Input-map grid: the existence check of the lower bound uses the P0 grid x in [-0.12, 1.6], whose lowest conductance at s = 0 is 0.1 uS. With a shift the grid below level 0 is cut where the conductance would fall below 0.1 uS (the same floor); otherwise every row fails because the grid would require negative conductances. (Found in the program check before the freeze.)
- tt: the S4h/S4j tt rules per shift and with the shift as a parameter for both families.
- PVT: the S4j main worst-case rules over the 25 points with the shift as a parameter for both families; rows are evaluated in order of area, only if they meet the rule at tt (a necessary condition), point by point with hard points first, until they fail. Linear PCM and the S4j nonlinear correction at V0_ref = 1 V, beta = 0.
- PCM-noise floor per shift: AIHWKit model (programming noise, drift spread, read noise; replica a_hat at the window centre), ideal node, 1 y, without transistor terms (the sign-off metric, condition unif, does not contain it).

## Checks
- R1l: (a) the shift-0 tt space equals the S4j tt27 space; (b) every shift-0 row evaluated at a PVT point equals the S4j space row; (c) the shift-0 PVT selections equal the S4j main selections.
- R2l: the sampled programming noise equals the AIHWKit sigma at 2.5, 12.5, 22.5 uS within 1 %.

## Criteria
- L1 (tt): with the shift as a parameter for both, A(M*) <= 0.80 A(U*) and E'(M*) <= E'(U*) at 0.2 and 0.3 LSB. TT_ADVANTAGE_WITH_WINDOW_<targets> / NONE.
- L2 (PVT, linear PCM): the same for M_wc, U_wc over the 25 points. ADVANTAGE_SURVIVES_WINDOW_REMEDY / ADVANTAGE_FAILS_WITH_WINDOW_REMEDY.
- L3 (PVT, nonlinear PCM V0_ref 1 V): as L2. NL_ADVANTAGE_SURVIVES_WINDOW_REMEDY / NL_ADVANTAGE_FAILS_WITH_WINDOW_REMEDY.
- Reported: 0.1 LSB; the shift and binding constraint of each design; per-shift selections; the PCM-noise floor per shift. Decisions only if R1l and R2l pass.

## Known before the freeze
- S4k K19 (ideal remedy): 1.051 / 1.466 (linear), 0.911 / 1.348 (V0_ref 1 V) at 0.2 / 0.3 LSB. No shifted window was evaluated for any decision before the freeze.
- Program check before the freeze (four rows of the S4j space at tt27 and ff85_v198, shifts 0 and 1 uS): shift-0 rows equal the S4j rows exactly (also after evaluating the shifted rows first, so the shared caches stay clean); with the uncut input grid all shifted rows were infeasible (cause above), with the cut grid they are finite. AIHWKit sigma at 2.5 / 22.5 uS: 0.448 / 1.082 uS. No selection, no PCM floor and no PVT row of a shifted window was computed otherwise.

## Limitations stated in advance
- As S4j: isothermal program/read, no PCM temperature dependence, static energy, footprint area, no forest-system evaluation at PVT points or with a shifted window.
- The PCM floor is computed without the cell and only reported.

## Record (after the freeze)

### Run
- Freeze: config and code 18:32:30, protocol 18:33:22; init 18:33:24 (results/S4l_20261129_1833).
- tt spaces in two processes: shifts 0, 0.5, 1 (18:33:32-18:48:59) and 1.5, 2 (18:33:32-18:48:29); each process built the shift-0 transistor caches first (about 14 min), the other shifts took about 35 s each. 6706 rows per shift, every row feasible at every shift.
- PCM floor 18:48:30 (started after the second tt process; it overlapped the last 30 s of the first, it does not read the tt spaces). The floor phase writes no run_info.
- pvt 18:49:09-20:45:29 in one process (6980 s); decide 20:45:30-20:46:30. The same 22 hashes in init, the five tt files, pvt and decide.

### Deviations
- The PCM floor used 20000 draws per level (S4l_window.py, phase floor), not the 200000 of the config. An independent re-implementation with 200000 draws (audit B) agrees within 1.05 % per level (rms 1.5967 / 1.5199 / 1.4404 against 1.5996 / 1.5221 / 1.4409 LSB at shifts 0 / 1 / 2 uS).
- The replica estimate is taken at the window centre (code and protocol); the config says 12.5 uS, which is the centre only at shift 0.
- "Known before the freeze" omitted the S4k trim_both variant (both clipping constraints removed): 0.906 / 1.030 (linear) and 0.674 / 0.806 (V0_ref 1 V) at 0.2 / 0.3 LSB. It was known before the freeze.
- The pvt phase does not report the binding constraint of each design (criteria.reported) or the selections per shift; both were added post hoc (below).
- hashes() does not cover P0_config.json, E3b_config.json, S4g_config.json, E3b_upper_branch.py, E4_forest_system.py and the sky130 subset; their file times are before the run (latest 11-27).

### Decisions (R1l a: 6706 rows, max diff 0; R1l b: 2312 point rows, max diff 0; R1l c: pass; R2l: 0.9994 / 1.0002 / 1.0017)
- L1 TT_ADVANTAGE_WITH_WINDOW_NONE: with the shift as a parameter, 0.947 (0.2 LSB; U 9.648, M 9.141 um2, both supply node) and 0.819 (0.3 LSB; M 7.906 um2). Per shift (tt): 0.2 LSB 0.548 / 0.689 / 0.753 / 0.864 / 0.947, 0.3 LSB 0.680 / 0.731 / 0.785 / 0.907 / 0.819 for shifts 0 / 0.5 / 1 / 1.5 / 2 uS. 0.1 LSB: 0.794.
- L2 ADVANTAGE_FAILS_WITH_WINDOW_REMEDY: 0.8055 at 0.2 and 0.3 LSB (U k10 INV_S 1.3282/0.4743, 11.462 um2; M remap k1 INV_S 0.84/1, 9.233 um2; E'_wc 1240.7 against 2596.2 / 1256.0 fJ). Window fixed: 0.601 / 0.601 (S4j). 0.1 LSB: 1.048.
- L3 NL_ADVANTAGE_FAILS_WITH_WINDOW_REMEDY: 0.672 (0.2 LSB, passes) and 0.8055 (0.3 LSB, the L2 pair). 0.1 LSB: 0.515.
- Every pooled selection (6 tt, 12 PVT) uses the largest shift, 2 uS (g_lo 0.5 uS).
- PCM floor (rms over 16 levels, 1 y, ideal node): 1.600 / 1.557 / 1.522 / 1.483 / 1.441 LSB for shifts 0 / 0.5 / 1 / 1.5 / 2 uS; the fall comes from the low levels (level 0: 0.77 -> 0.31 LSB; level 15: 2.32 -> 2.16 LSB).

### Audit (two independent reviews, each finding checked)
- No finding changes a number or a verdict; both reproduce every selection, ratio, check and decision that can be recomputed from the stored outputs.
- The shift has no cost in the model: area is independent of it, read energy falls (mean conductance 12.5 -> 10.5 uS), errors scale with the level conductance (supply-node e_cell x 0.873 at 2 uS) and top-level clipping falls (median x 0.12). The pooled selection is therefore the selection at the largest shift of the grid, and the decisions are decisions for g_lo = 0.5 uS.
- Costs of a low window that are not modelled, all of which would count against the shift: the lowest reliably programmable state (the AIHWKit model has g_min = 0; programming sigma about 0.30 uS at 0.5 uS), a level-dependent drift exponent in the cell model (it is in the floor only), PCM temperature dependence, settling and leakage at bound currents of tens of nA.
- L2 and L3 (0.3 LSB) are decided by the area grid: the ratio 0.8055 needs U >= 11.541 um2 to pass; the next larger U row of the shift-2 space is 11.645 um2 (0.793).
- At 0.3 LSB with V0_ref 1 V the pooled pair equals the S4k trim_both pair: a 2 uS shift reaches the ideal remedy for both designs in that case.
- R2l checks only the programming noise; the independent floor (B) covers drift and read noise as well.

### Post hoc (after the decisions; not part of the plan)
- `experiments/S4l_posthoc_pershift.py` -> `results/S4l_posthoc_pershift_20261129_2058` (four processes, shifts 0.5, 1, 1.5, 2 uS; 0.2 and 0.3 LSB; linear and V0_ref 1 V; the S4l pvt rules with the rows of one shift only, and the first point and constraint at which each smaller row fails). Shift 2 reproduces the pooled selections exactly.
- A(M_wc)/A(U_wc) over the 25 points, shifts 0 / 0.5 / 1 / 1.5 / 2 uS:
  - linear 0.2 LSB: 0.601 / 0.546 / 0.689 / 0.750 / 0.806;
  - linear and V0_ref 1 V, 0.3 LSB (identical selections): 0.601 / 0.625 / 0.731 / 0.750 / 0.806;
  - V0_ref 1 V, 0.2 LSB: 0.601 / 0.692 / 0.672 / 0.597 / 0.672.
  Every pair meets the energy condition. U_wc: 21.92 / 17.56 / 13.92 / 12.31 / 11.46 um2 (linear); M_wc: 13.18 / 9.59-12.28 / 9.59-10.39 / 9.23 / 9.23 um2.
- Binding constraints: every smaller U row tried fails on top-level clipping at ff85_v198 (a few on error at ff85_v198 at 0.5 uS); the smaller M rows fail on clipping or error at ff85_v198 (a few at sf85, sfm40) or on the energy cap E'_wc(U).
- `experiments/S4l_figures.py` -> `figures/S4l_window_remedy` (presentation only).

### Reading
- Under the frozen rule the area advantage of the equal-divider co-design does not reach 20 % once both designs may shift the window down to g_lo = 0.5 uS: 19.4 % over the 25 points at 0.2 and 0.3 LSB (linear), 33 % / 19.4 % with V0_ref 1 V, 5 % / 18 % at tt.
- For every fixed shift up to 1.5 uS (g_lo >= 1.0 uS) the 25-point ratio is at most 0.75 at 0.2 and 0.3 LSB, linear and nonlinear; the 0.80 limit is crossed only at the edge of the grid, where the model charges nothing for the low window.
- The baseline remains limited by top-level clipping at ff85_v198 at every shift; the advantage is a programmability advantage whose size is set by the lowest reliably programmable conductance, a device parameter that the model does not contain.
