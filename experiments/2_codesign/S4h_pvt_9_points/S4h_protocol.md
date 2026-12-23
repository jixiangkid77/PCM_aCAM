# S4h protocol: process corners, temperature and PCM nonlinearity (design model)

Frozen before any space is computed. The plan is `experiments/S4h_config.json` and the code is `experiments/S4h_pvt_pcm.py`. The cost model, the spaces (D <= 0.3 V) and the rules of U*, M* and Mw* are those of S4g; the code reuses the S4c/S4e model classes and overrides only the SPICE calls, which now take a model library and a temperature.

## Why
S4b-S4g designed and confirmed the cells at tt, 27 C, with a linear PCM. Two questions remain before the area result can be written as a design result.
1. **Process corners and temperature.** P0b covered the lower branch only, because the pMOS of the inverter was available at tt only. The headline compares cells with inverters.
2. **PCM read nonlinearity.** At the supply node the PCM is read at D / a after drift, i.e. about 0.6 V for D = 0.3 V after one year, while the PCM statistics come from 0.3 V reads. E3a showed that a nonlinear PCM degrades the supply node and leaves the input remap unchanged. The S4e baseline U* uses the supply node at 0.1 and 0.2 LSB.

## Models
- New subset `third_party/sky130_fd_pr_subset_pvt`: nfet_01v8, nfet_01v8_lvt and pfet_01v8 at tt, ss and ff, built with `pcm_acam.sky130_models` from the same SkyWater commit (f62031a1...) as all earlier subsets, same mismatch patch.
- ss and ff are the correlated slow-slow and fast-fast corners of all three devices.
- Before the freeze the shared files were compared with the earlier subsets: every file that also exists in `sky130_fd_pr_subset_e3b` or `sky130_fd_pr_subset_corners` is byte-identical, and `sky130_subset_tt.lib.spice` equals the E3b one. Check R0h repeats this in the run.

## Part A: PVT (9 points: tt, ss, ff x -40, 27, 85 C)
- Every row of the S4g space with D <= 0.3 V (U and M families, both nodes) is evaluated at every PVT point: design error (laws, residual), occupancy-weighted error, top-level clipping with the shared-data-line offset, feasibility (bounds and supply headroom). All SPICE runs of the cost model use the point's library and `.temp`.
- **tt designs over PVT (H1):** the S4g U*, M* (and Mw*, reported) at the four targets, evaluated at each point.
- **Worst-case designers:** U_wc, M_wc and Mw_wc are the S4g rules applied to the maximum over the 9 points of the design error and of the clipping, among cells feasible at all 9 points. The energy cap and ties use E' at tt, 27 C, as P0b; E' at the other points is not computed.
- The guards (remap 1.00, supply 0.91) are the tt biases of P0d at every point.

## Part B: PCM nonlinearity (tt, 27 C)
- E3a model: I(V) = A V0 sinh(V / V0), V0(G) = V0_ref (G / 12.5 uS)^beta, drift as a uniform factor, programming by threshold verify at the PCM voltage D. Grid of E3a: V0_ref in {2, 1, 0.6, 0.4, 0.3, 0.2, 0.15} V x beta in {-0.5, 0, 0.5}.
- Supply node with the linear rule V_SL(t) = V_sp + D / a, as the designed cells; the input remap is unaffected.
- Both branches use the E3a supply law (`predict_supply`) with their own divider curves and switching-point sigma (pull-down for the lower branch, V_Y* for the upper branch). The correction is added to the per-level mean square of the S4 law: e_nl^2 = e_lin^2 + LSB^2 [ms(V0) - ms(linear)], floored at 0, so the linear case is unchanged.
- U_nl, M_nl and Mw_nl: the S4g rules with the supply-node errors replaced, per grid point.

## Checks
- **R0h:** model files shared with the earlier subsets are byte-identical.
- **R1h:** (a) the tt, 27 C space of this run reproduces the S4g space (D <= 0.3 V) for e_cell, e_w, clipping (within 1e-9 LSB) and E' (within 1e-9 relative, rows where S4g computed it); (b) U*, M*, Mw* equal the S4g selections at the four targets.
- **R2h:** the nonlinear correction is exactly zero for a linear PCM, and `predict_supply` for a linear PCM equals the E3b upper-branch supply law per level within 1e-9 relative (40 supply rows).

## Criteria
- **H1 (tt sign-off over PVT):** U*(r*) and M*(r*) at the four targets keep the design error within 1.10 x guard x r* and the top-level clipping within 0.05 at all 9 points. Decision TT_SIGNOFF_ROBUST or TT_SIGNOFF_NOT_ROBUST.
- **H2 (payoff under worst-case design):** per target in {0.1, 0.2, 0.3} LSB, U_wc and M_wc exist, A(M_wc) <= 0.80 A(U_wc) and E'(M_wc) <= E'(U_wc) at tt, 27 C. Decision PVT_ADVANTAGE_<targets> or PVT_ADVANTAGE_NONE; 0.05 LSB reported.
- **H3 (payoff with a nonlinear PCM):** at every grid point and every target in {0.1, 0.2, 0.3} LSB, U_nl and M_nl exist, A(M_nl) <= 0.80 A(U_nl) and E'(M_nl) <= E'(U_nl). Decision NL_ADVANTAGE_HOLDS, else NL_ADVANTAGE_FAILS with the failing pairs.
- Reported: tt designs at every PVT point (error, weighted error, clipping); area cost A(X_wc)/A(X*); nonlinear error of the tt U* per grid point and the largest V0_ref at which a supply-node tt U* misses 1.10 r*; Mw_wc and Mw_nl against M_wc and M_nl.
- A decision is reported only if R0h, R1h and R2h pass.

## Known before the freeze
- P0b: remap errors of the lower branch grow at ff and high temperature, supply errors hardly change with PVT, and the tt co-design points missed r* at ff/85 C. H1 is therefore expected to fail.
- S4e Record: at 0.2 LSB the 0.55 area ratio relies on U* moving to the supply node, which relaxes the energy cap; with the same device at the remap node the ratio is about 0.68. If the nonlinearity pushes U* to the remap node, the cap of M* falls, so H3 is not decided in advance.
- No space at a point other than tt, 27 C and no nonlinear selection was computed before the freeze. A program check of the code on a tiny sub-space (two U pull-downs, two inverters, one M pull-down, two divider geometries, D 0.3 V) was run at all 9 points before the freeze (`results/S4h_20261128_1150_smoke`, 11:50-11:54 JST), with the decide phase. It checked that the code runs, that R0h (28 of 28 files) and R2h (8 rows, largest difference 6.7e-16) pass, that the 16 tt, 27 C rows equal the S4g rows exactly, that every row changes with the PVT point, and that E' at tt, 27 C reproduces three stored S4g values exactly. None of its numbers is used for any decision.

## Limitations stated in advance
- Design model only: no system (forest) evaluation and no Monte Carlo at the PVT points or with a nonlinear PCM. The laws were checked by Monte Carlo at the 9 PVT points on the lower branch (P0b, 52 of 54) and with a nonlinear PCM on the lower branch (E3a); the upper branch was checked by Monte Carlo at tt, 27 C only (E3b).
- PCM temperature dependence is not modelled: the PCM statistics are from room temperature; only the transistors see the PVT point.
- Energy at the PVT points is not computed; the cap uses tt, 27 C.
- The guards are the tt biases.
- Only the linear supply rule is evaluated (not the E3a replica rule).
- As S4g: bound errors only; replica mismatch and DAC quantization not modelled; static energy, capacitive term counting divider gates only; area is a footprint proxy; supply-node read voltages above 0.3 V remain extrapolations of the PCM statistics.

## Record

### Runs
- Model subset `third_party/sky130_fd_pr_subset_pvt` built at about 11:45 JST from a sparse checkout of the pinned SkyWater commit; a first build attempt stopped on a missing nfet_01v8_lvt file (sparse checkout incomplete) and was rebuilt in full; every shared file is byte-identical to the earlier subsets (R0h).
- Program check before the freeze: `results/S4h_20261128_1150_smoke` (as stated above).
- Plan frozen 11:54 JST: config 9abe08522b73..., code e5277399b0b5..., protocol 0d83545b380a...; `results/S4h_20261128_1154` initialised 11:54:48 (R0h 28/28).
- Spaces (two processes): tt27 11:54-12:16, ssm40 12:16-12:36, ss85 12:36-12:55; ttm40 11:55-12:14, tt85 12:14-12:33, ss27 12:33-12:52; then ffm40 12:55-13:17, ff27 13:17-13:50, ff85 12:55-13:14. A third process started at 12:52 for ffm40, ff27 and ff85 was stopped about 3 minutes later, before it wrote any file, and relaunched as two processes (ffm40 + ff27, and ff85) to use both cores. ff27 took 1952 s against 1100-1330 s for the other points; the cause is unknown (both processes shared the two cores at the time) and it does not affect the numbers.
- Decide 13:50-13:52. All hashes are identical across the 11 run_info files and equal the files on disk.

### Outcome
- Checks: R0h pass (28 of 28); R1h pass (all 6706 tt, 27 C rows equal S4g with zero difference in e_cell, e_w and clipping; E' equal on the 46 rows where S4g stored it; U*, M*, Mw* equal the S4g selections at the four targets); R2h pass (40 rows, largest 1.1e-15).
- Rows feasible at all 9 points: U 1566 of 1566, M 4836 of 5140.
- **H1: TT_SIGNOFF_NOT_ROBUST** (26 failures). M*(0.05) reaches 6.7 x the target at ff/85 C; M*(0.1) 1.32 x at ff/85 C and 1.15 x at tt/85 C; U*(0.1) 1.13 x at tt/85 C and ff/85 C with top-level clipping up to 7.6 %. 16 of the 26 failures are clipping only (all 8 at 0.3 LSB, 6 of 7 at 0.2 LSB).
- **H2: PVT_ADVANTAGE_0.2_0.3.** Worst case over the 9 points: 0.1 LSB, U_wc 21.25 um2 (supply, D 0.3 V, pd 24, INV_Sn8) and M_wc 23.89 um2 (remap, D 0.3 V, pd 2, INV_S, 1.68/4), ratio 1.124 (fails); 0.2 LSB, U_wc 20.50 um2 (remap) and M_wc 14.14 um2, ratio 0.690; 0.3 LSB, U_wc 20.50 um2 and M_wc 13.25 um2, ratio 0.646. No U_wc and no M_wc exists at 0.05 LSB. Area cost of worst-case sign-off U_wc/U* 1.21 / 1.17 / 1.17 and M_wc/M* 2.03 / 1.47 / 1.11 at 0.1 / 0.2 / 0.3 LSB.
- **H3: NL_ADVANTAGE_HOLDS.** Area ratios M_nl/U_nl over the 21 grid points: 0.374-0.389 at 0.1 LSB, 0.548-0.627 at 0.2, 0.680 at 0.3. The tt U*(0.1) (supply) misses 1.10 r* at every grid point (1.61-2.19 x at V0_ref = 2 V, more at smaller V0_ref); the tt U*(0.2) (supply) meets it at V0_ref = 2 V for every beta (0.86 / 0.81 / 1.095 x; the last is knife-edge, 0.996 of the limit) and misses at every V0_ref <= 1 V.

### Findings of two independent audits (code and physics; recomputation and interpretation), after the run
- Both reproduced every check, the 26 H1 failures, all worst-case and all 84 nonlinear selections, and the three decisions. Every SPICE call of the cost model uses the point's library and `.temp`; the stored lower-branch errors equal the P0b predictions at all 9 points within 3e-8 relative (4578 pairs). No error that changes a number or a verdict.
- **The 0.1 LSB reversal under PVT has a clear mechanism:** U_wc sits at the supply node, whose design error hardly moves with the transistor PVT point, while M_wc sits at the input remap, which degrades at ff/85 C. Without the energy cap the ratio stays 1.124. The supply node looks PVT-insensitive partly because the PCM is held at room temperature (see the limitations below), which favours U.
- **The energy cap shapes the 0.2 and 0.3 LSB numbers.** Without the cap the worst-case ratios would be 0.496 and 0.470 (recomputed). The cap is low because the U_wc tie at 20.50 um2 is broken toward the lowest E' (1096 fJ); a 10.18 um2 M cell is about 3 % over it. The cap only penalises M, so the H2 passes are conservative. M_wc/M* = 1.47 at 0.2 LSB is mostly the cap (about 1.06 without it).
- **H3 was largely determined by construction.** Remap rows do not change, M* is a remap cell at every target, and the nonlinearity never lowers a supply-row error (0 of 3353 rows at all 21 grid points), so M_nl changes only through the energy cap. For V0_ref <= 1 V the outcome equals a remap-only selection, which could have been read from the S4g space; only V0_ref = 2 V was open. At V0_ref = 2 V the miss of the tt U*(0.1) comes mainly from a deterministic over-compensation of about 1.1 % under the linear supply rule; the E3a replica rule, not evaluated here, removes that term. The 0.1 LSB ratio of about 0.39 is therefore a bound for an uncalibrated supply rule, not a robust gain. The largest V0_ref at which the tt U*(0.1) misses is the top of the grid, so the threshold is only known to be >= 2 V.
- **Correlated corners only.** ss and ff move nMOS and pMOS together. The inverter switching point (and with it the shared-data-line residual and the clipping offset) is most sensitive to the skewed corners sf and fs and to VDD; over the 9 correlated points V_Y* - V_sw moves only from 87 to 133 mV, mostly with temperature. H1, H2 and the worst-case designs are worst cases over correlated corners at nominal VDD.
- **Isothermal points.** At every point the cell is programmed and read at the same temperature. Programming at 27 C and reading at 85 C lowers the pull-down V_sw by 44 mV (0.442 -> 0.398 V); under the linear supply rule this is about +7 % current on a 0.6 V read, of order 0.5 LSB, unless the references track temperature. The results hold for isothermal operation per point.
- **PCM temperature dependence (stated limitation) is not neutral:** more drift at high temperature (larger D/a, tighter supply headroom), a nonlinearity that grows with temperature and a temperature-dependent G would mainly hurt supply-node cells, i.e. the baseline at 0.1 LSB.
- **Post hoc remap-only selection (after the decision, `experiments/S4h_posthoc_remap.py` -> `results/S4h_posthoc_remap_20261128_1353`).** Its docstring overstates the premise: a supply-node cell does not miss 1.10 r* at every V0_ref <= 2 V (the tt U*(0.2) meets it at V0_ref = 2 V for every beta, and a supply U_nl of 31.55 um2 exists at 0.1 LSB for V0_ref = 2 V, beta +0.5). Remap-only is the V0_ref <= 1 V case, not a combination of both parts, which would need the supply-node nonlinear errors at every PVT point. Read correctly: at 0.1 LSB the remap-only U_wc is 62.09 um2 (pd 160, D 0.15 V, 686 fJ); 27 remap M cells meet the error and clipping limits, the smallest is 23.89 um2 (ratio 0.385) at about 1240 fJ, 1.8 x the cap, so the frozen rule finds no M_wc; Mw_wc is 27.54 um2 (ratio 0.444 against U signed off on the uniform metric) and passes the cap. At 0.2 and 0.3 LSB it repeats H2.
- **Same sign-off metric for both designs (post hoc, area only, energy not checked):** with the occupancy-weighted error for both U and M, the worst-case ratio is 0.728 at 0.1 LSB (Uw_wc 20.50 um2, supply) and 0.470 at 0.2 and 0.3 LSB; restricted to the remap node it is 0.532 at 0.1 LSB (Uw_wc 44.93 um2) and 0.496 at 0.2 and 0.3 LSB. Comparing Mw_wc with a U signed off on the uniform metric mixes two metrics and is not used for any claim.
- Minor: the tt cells sit on their clipping limits (0.0498 and 0.0495), so H1 is mostly a clipping verdict (G_MAX fixed); the U slack (1.10) is not extended over PVT while M keeps its 10 % margin only through the guard (as planned); R2h compares the correction with itself for the zero part and covers the upper branch only (the lower-branch correction is not checked separately); R1h(b) matches area and error, not cell identity; E4_forest_system.py and E5_reliability_cost.py are not hashed (unchanged since 2026-11-13; R1h is exact); the smoke run did compute nonlinear selections on its tiny space, contrary to the literal wording above (disclosed, uninformative); the pull-down switching current is held constant over temperature; the upstream hashes of the new pfet ss/ff files were not re-checked against the SkyWater repository beyond the build from the pinned commit; the energy clauses of H2 and H3 cannot fail by construction (the cap is E'(U)).

### Post hoc
- Figures: `experiments/S4h_figures.py` -> `figures/S4h_robustness` (presentation only): (a) design error of the tt U* and M* at 0.1 and 0.2 LSB over the 9 points; (b) areas of the tt, worst-case and remap-only worst-case designs; (c) M_nl/U_nl against V0_ref (beta 0).
