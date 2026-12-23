# S4j protocol: extended PVT sign-off (skewed corners, VDD, energy at every point, joint nonlinearity, Monte Carlo)

Frozen before any space is computed. The plan is `experiments/S4j_config.json` and the code is `experiments/S4j_pvt_extended.py`; the model subset is built by `experiments/S4j_build_models.py`. The cost model, spaces (D <= 0.3 V), rules, guards and nonlinear correction are those of S4h; the code adds the supply voltage to the model and evaluates the nonlinear correction and the energy at every point.

## Why
The two S4h audits found four gaps:
1. Only the correlated corners ss/ff at nominal VDD were covered, while the inverter switching point (and with it the shared-data-line residual and the clipping offset) is most sensitive to the skewed corners sf/fs and to VDD.
2. Energy was computed at tt only, and the energy cap shaped the 0.2 and 0.3 LSB results.
3. PVT and PCM nonlinearity were evaluated separately, while the 0.1 LSB reversal under PVT relies on the supply node, which fails under nonlinearity.
4. The upper-branch laws were checked by Monte Carlo at tt, 27 C only.

## Points (25)
- 9 correlated corner-temperature points (tt, ss, ff x -40, 27, 85 C) at 1.8 V, as S4h.
- 6 skewed points (sf, fs x -40, 27, 85 C) at 1.8 V.
- 10 supply points: VDD 1.62 V and 1.98 V at tt/27 C, ff/85 C (the S4h worst point), ss/-40 C, sf/27 C and fs/27 C.
- At every point all transistors share the corner, temperature and VDD, and programming and read happen at that point (isothermal). The bound and supply-headroom limits are VDD - 0.05 V (1.75 V at nominal, as before); for VDD above 1.8 V the gate sweep runs to VDD.

## Models
`third_party/sky130_fd_pr_subset_skew`: nfet_01v8, nfet_01v8_lvt and pfet_01v8 at tt, ss, ff, sf and fs, built from the same SkyWater commit and mismatch patch as all earlier subsets. Before the freeze every file of the S4h subset was compared: all 26 shared files are byte-identical (check R0j repeats this).

## Designers
- tt designs U*, M* (S4g/S4h rules, energy at tt).
- Main worst-case designers U_wc, M_wc, Mw_wc: the S4h rules over the 25 points, with the energy cap and ties by the maximum over the 25 points of E' (the inverter energy simulated at each point with that point's V_Y*; the read energy at each point).
- Reported variants: energy at tt only (the S4h rule); U and M both signed off with the occupancy-weighted error (same metric).
- Joint: per nonlinearity grid point (V0_ref in {2, 1, 0.6} V x beta in {-0.5, 0, 0.5}), the main rules with the supply-node errors replaced by the nonlinear ones at every point.

## Monte Carlo
E3b procedure (divider, pull-down and inverter mismatched with the PDK mismatch model), extended to the lower branch with the pull-down switching voltage as the switching point, at the point's corner, temperature and VDD; 1000 instances; 1 y, at the cell's node; rms over instances and levels, compared with the law of the same branch (without the deterministic shared-data-line residual). Cells: every distinct U_wc and M_wc of the main variant, at tt/27 C and at each worst point of the cell.

## Checks
- R0j: the S4h model files are byte-identical in the new subset.
- R1j: the 9 correlated points at 1.8 V reproduce the S4h spaces exactly (rows; area, read energy, e_cell, e_w, clipping, switching points within 1e-12); the tt/27 C nonlinear columns reproduce S4h for the common grid points; the tt designs equal S4h.

## Criteria
- **J1 (laws at PVT):** every Monte Carlo comparison within max(15 %, 0.02 LSB), invalid pairs <= 1 %, nominal switching point equal to the design model within 1e-6 V. Decision LAWS_HOLD_AT_PVT or LAWS_FAIL_AT_PVT.
- **J2 (tt sign-off):** U*, M* within 1.10 guard r* and clipping <= 0.05 at all 25 points. Decision TT_SIGNOFF_ROBUST or TT_SIGNOFF_NOT_ROBUST.
- **J3 (payoff, main):** per target in {0.1, 0.2, 0.3} LSB, U_wc and M_wc exist, A(M_wc) <= 0.80 A(U_wc) and worst-case E'(M_wc) <= worst-case E'(U_wc). Decision EXT_PVT_ADVANTAGE_<targets> or EXT_PVT_ADVANTAGE_NONE.
- **J4 (joint):** the J3 condition at every grid point and target in {0.1, 0.2, 0.3} LSB. Decision JOINT_ADVANTAGE_HOLDS or JOINT_ADVANTAGE_FAILS.
- Reported: worst point of each design; the two variants; 0.05 LSB; Mw_wc; area cost against the tt designs and against the S4h worst case.
- Decisions are reported only if R0j and R1j pass.

## Known before the freeze
- S4h: over the 9 correlated points the 0.1 LSB ratio reversed (1.124, U_wc on the supply node) and 0.2/0.3 LSB passed (0.690/0.646 with the tt energy cap, 0.496/0.470 without a cap); the supply node fails under PCM nonlinearity at V0_ref <= 2 V at tt; the tt sign-off was not robust.
- A program check on a tiny sub-space (two U pull-downs, two inverters, one M pull-down, two divider geometries, D 0.3 V) was run at all 25 points with the decide phase before the freeze (`results/S4j_20261129_1020_smoke_b`; a first attempt, `results/S4j_20261129_1020_smoke`, stopped in the init phase on a hashing error of the code, which was fixed). In that tiny space no design exists, so the energy and Monte Carlo paths were checked separately on the S4d cell Mstar_r010 at tt/27 C, ff/85 C/1.98 V and sf/27 C/1.62 V: the inverter energy with the stored V_Y* equals the energy with the simulated V_Y* exactly (1157.7 fJ at tt/27 C, as stored in S4g), the nominal switching points of the Monte Carlo equal the design model exactly, and with 300 instances at tt/27 C the Monte Carlo agrees with the law within 2.7-4.2 % for both branches (20 instances: 28-37 %, small-sample). None of these numbers is used for any decision. No other result at a new point, no energy at a point other than tt and no joint selection was computed before the freeze.

## Limitations stated in advance
- Programming and read at different temperatures, and the PCM's own temperature dependence, are not modelled.
- VDD is varied together with temperature only at the five VDD points; local supply drop is not modelled.
- No system (forest) evaluation at the PVT points; Monte Carlo of the branches only.
- As S4h: guards are the tt biases; area is a footprint proxy; static energy with the capacitive term counting divider gates only; only the linear supply rule.

## Record (after the freeze)

### Run
- Run folder `results/S4j_20261129_1033`; init 10:33 (R0j 26/26 identical). The 25 spaces were computed in chunks by separate processes: A1 (tt27, ss27, ff27, sf27, fs27) and B1 (ff85, ssm40, ttm40, tt85, sfm40) in parallel, then A2 (ss85, ffm40, sf85, fsm40, fs85) and B2 (tt27_v162, tt27_v198, ff85_v162, ff85_v198, ssm40_v162) in parallel, 14-17 min per point.
- A3 (ssm40_v198, sf27_v162, sf27_v198, fs27_v162, fs27_v198) ran alone, at 30-34 min per point, and was stopped by the 2 h job limit at 15:07 during fs27_v162, after writing ssm40_v198, sf27_v162 and sf27_v198. A point's files are written only when the point is complete; no file of fs27_v162 existed. fs27_v162 and fs27_v198 were then computed from scratch by two processes (A4, B4, 15:07-15:22). All run_info files carry identical hashes.
- decide 15:22-15:31; mc 15:31-15:52 (16 Monte Carlo runs of 1000 instances). `mc.log` was created empty at 15:31 by a read-only log watcher (touch) before the phase wrote to it; the logger appends, and the file is identical to the console log.
- `S4j_figures.py` was written after the decisions.

### Decisions
- Checks: R0j pass; R1j pass (0 unmatched rows, maximum difference 0.0; nonlinear columns at tt27 equal S4h; tt designs equal S4h, checked by area in the code and by node, D, pull-down, inverter, divider and tt energy in the audit).
- J1: 16 of 16 Monte Carlo comparisons pass (largest deviation +4.9 %, M_wc(0.2/0.3) upper branch at sf85; no invalid pairs; nominal switching points within 1.6e-13 V) -> **LAWS_HOLD_AT_PVT**.
- J2: 71 failures of the tt designs over the 25 points (46 by clipping only, 11 by error only, 14 both; 45 at the 16 new points). Worst: M*(0.05) 8.15 x guard x target at ff85_v198; U*(0.1) 1.159 (clipping 8.6 %); M*(0.2) 1.464 at ff85_v198. U*(0.2/0.3) and M*(0.3) fail by clipping only; both already sit at the clipping limit at tt (0.0498, 0.0495) -> **TT_SIGNOFF_NOT_ROBUST**.
- J3 (main): 0.1 LSB U_wc supply node 22.70 um2, M_wc input remap 28.18 um2, ratio 1.242 (fail); 0.2 and 0.3 LSB U_wc remap 21.92 um2 (worst point sf27_v198), M_wc remap 13.18 um2 (worst point sf85), ratio 0.601, worst-case E' 1393.1 vs 1405.3 fJ -> **EXT_PVT_ADVANTAGE_0.2_0.3**. 0.05 LSB: no design. Variants: energy at tt 1.242 / 0.621 / 0.604; same weighted metric 0.780 / 0.601 / 0.601.
- J4: equal at all nine grid points: 0.1 LSB U remap D 0.15 V 64.28 um2, M remap D 0.15 V 49.39 um2, ratio 0.768; 0.2/0.3 LSB equal to J3 -> **JOINT_ADVANTAGE_HOLDS**.
- Area cost of worst-case sign-off (reported item; not written by the decide phase, computed from its outputs): against the tt designs U 1.29 / 1.25 / 1.25 and M 2.39 / 1.37 / 1.10 at 0.1 / 0.2 / 0.3 LSB; against the S4h 9-point worst case U 1.07 / 1.07 / 1.07 and M 1.18 / 0.93 / 1.00 (M is smaller than in S4h at 0.2 LSB because the energy cap changed from the tt energy to the maximum over the points).

### Corrections
- **Corner labels.** The SkyWater corner files named sf are fast nMOS / slow pMOS and those named fs slow nMOS / fast pMOS (nfet_01v8 sf: toxe_mult 0.948, vth0_diff_0 -0.109, as ff; single-device drive at 27 C, W/L 1/0.15 um, |V_GS| = |V_DS| = 1.8 V: nfet tt / sf / fs 501 / 584 / 419 uA, pfet 201 / 135 / 266 uA). The meanings written in `S4j_config.json` ("corner_meaning"), in `S4j_build_models.py` and in the lib header are reversed. The files are not changed; no code depends on the meaning, and both skewed corners were simulated at the same temperatures and supplies, so no number or decision changes. In all reports, sf means fast nMOS / slow pMOS and fs slow nMOS / fast pMOS. The worst point of M_wc (sf85) is therefore fast nMOS at 85 C, consistent with the ff85 degradation of the input remap found in S4h.
- **Known before the freeze, last sentence.** It should read: no result of the spaces at a new point, no energy of a space row at a point other than tt and no joint selection was computed before the freeze. The pre-freeze program checks did compute inverter energies of the S4d cell Mstar_r010 at ff85_v198 and sf27_v162, as stated in the same paragraph; that cell is not a selected design. These checks left no files.
- **Not listed under Known before the freeze.** The S4h audit had found that the energy cap shapes the 0.2/0.3 LSB results and that the S4h remap-only post hoc selection had no M_wc at 0.1 LSB under the tt energy cap.

### Audit (two independent reviews, each finding checked)
- No critical finding. The recomputation from the stored spaces reproduces every check, all 71 J2 failures, every selection and all decisions exactly.
- Binding constraints at 0.2/0.3 LSB: none of the U rows smaller than 21.92 um2 that meet the error target (107 at 0.2, 284 at 0.3 LSB) meets clipping <= 0.05 at ff85_v198, so U_wc is set by top-level clipping; M_wc is set by the energy cap: without the cap the smallest M is 10.97 / 10.95 um2 (ratios 0.500 / 0.499). The accuracy target binds neither design, which is why 0.2 and 0.3 LSB give the same pair.
- The energy clauses of J3 and J4 cannot fail when M exists (the cap is E'(U)); margins are 0.87 % (main, 0.2/0.3 LSB), 0.37 fJ (energy at tt, 0.2 LSB) and 0.9 fJ (same weighted metric, 0.1 LSB).
- J4 at 0.1 LSB is a remap-only selection: the nonlinear correction acts only on supply-node rows, and no supply-node U meets 0.1 LSB at any grid point. At 0.2/0.3 LSB J4 equals J3 by construction.
- Minor: the data-line sweep of the inverter energy is fixed at 0-1.8 V (`S4h_pvt_pcm.py`:145), which is not reached by any row at 1.98 V (bound <= 1.75 V); per-point energies are not stored; in the same-weighted-metric variant the reported e_max_over_target is the uniform metric; P0_codesign_probe.py, E4/E5 modules imported indirectly and the S4b run config are not hashed (all older than the freeze; R1j exact); J1 covers the main J3 cells only (not the J4, Mw or variant cells), and the lower-branch nominal check compares the same function.

### Post hoc (after the decisions; not part of the plan)
`experiments/S4j_posthoc.py` -> `results/S4j_posthoc_20261129_1604`; `experiments/S4j_posthoc_p3.py` -> `results/S4j_posthoc_p3_20261129_1630`.
- **P1, J4 with the energy at tt (the S4h rule):** at 0.1 LSB no M exists at any grid point (the J4 M has 723 fJ at tt against 694 fJ of U, and no feasible M is below); 0.2 / 0.3 LSB 0.621 / 0.604. The 0.1 LSB joint advantage holds only with the worst-case energy rule.
- **P2, eight unsimulated combinations** (sf, fs x -40, 85 C x 1.62, 1.98 V; 33 points in total): all 58 rows that could be selected were evaluated. At 0.2 and 0.3 LSB every selected design (main and joint) is unchanged over 33 points, with the same worst points (U sf27_v198 for error, M sf85_v198) and E' (1405.3 / 1393.1 fJ): ratio 0.601. At 0.1 LSB the main M_wc fails at sf85_v198 (0.1106 vs 0.100 LSB) and the joint U at fsm40_v198 (0.11014 vs 0.1100 LSB, 0.13 % over).
- **P3, 0.1 LSB over 33 points** (rows feasible at the 25 points evaluated in order of area): main U_wc unchanged (22.70 um2, supply), M becomes remap D 0.15 V 45.26 um2, ratio 1.994; joint U becomes remap D 0.15 V pd 160 INV_Sn12 66.24 um2, M unchanged 49.39 um2, ratio 0.746, E' 1085 vs 1129 fJ, at all nine grid points.

### Reading
- The firm result is at 0.2/0.3 LSB: with worst-case sign-off over 25 points (and over 33 points post hoc), with every nonlinear PCM of the grid, the equal-divider cell needs 0.60 of the area of the smallest uniform-upsizing cell (0.50 without the energy constraint), the baseline being limited by top-level clipping at fast corners, 85 C and 1.98 V. Its energy is not larger by construction of the rule, not as a finding.
- 0.1 LSB is not a robust claim: with a linear PCM the baseline wins through the supply node (1.24 over 25, 1.99 over 33 points); with a nonlinear PCM the co-design wins (0.77 / 0.75) only with the worst-case energy rule, and the margins are below 1 %.
- tt sign-off is not sufficient; most failures are clipping of cells that sit at the clipping limit at tt, so a clipping margin or trim at tt is an untested cheaper remedy.
- The laws hold at the worst points for the four main cells (<= 4.9 %); the residual, clipping, the nonlinear upper branch and the J4 cells are not covered by the Monte Carlo.
- Still needed: system (forest) evaluation at the deciding points; non-isothermal program/read and PCM temperature dependence; the replica supply rule and V0_ref above 2 V; a baseline with a clipping trim; layout area and dynamic energy; Monte Carlo of the J4 cells with a nonlinear PCM.
