# S4r protocol: device-pool confirmation of the S4q cells selected only for the nonlinear reads

Frozen before the smoke run. The plan is `experiments/S4r_config.json` and the code is `experiments/S4r_nlconfirm.py`. Everything else comes from S4q (`experiments/S4q_noniso.py`, run `results/S4q_20261202_2158`):
- selections, binding pairs, spaces, energies and Monte Carlo records;
- the pool builder;
- the two-pool evaluation with tracked references;
- the bootstrap.

## Why
S4q confirmed in device pools only the cells of its linear-read groups at 0.2 and 0.3 LSB in C and G (13 cells, 24 roles).

The nonlinear-read groups are W14 at V0 1 V, beta 0, and W15 at the nine grid reads. The cells they select rest on the two-point model. All of them use the input remap, whose error does not depend on the PCM read (E3a), so pools with a linear PCM test them.

One of these cells is the baseline of the only group where the co-design advantage failed: C, W14, nonlinear read, 0.2 LSB, ratio 0.956. The cell is the remap D 0.15 V k32 INV_Sn2. Its model error is 0.9904 of its limit, at ff, 27 -> 85 C, 1.62 V. That margin is inside the accuracy of the model: S4q found model / system 0.968-1.033 over 32 comparisons.

## What is done
1. **Cells.**
   - Every distinct (scenario, cell) among the U, M and Mplus selections of the nonlinear-read groups at 0.2 and 0.3 LSB in C and G.
   - For each one, the pair (P, R) where the stored model error over limit is largest over the cell's roles (the S4q rule).
   - A cell that S4q confirmed at the same pair is covered by the S4q result.
2. **Pools.** 2000 instances at P and R, built by the S4q pool builder. An S4q pool of the same hardware and point is reused.
3. **Evaluation.** The S4q computation:
   - two-pool cell levels with tracked references;
   - e_sys per encoding;
   - 2000 bootstrap replicates with the S4q seeds.

   Each result is stored per (scenario, cell, pair).
4. **Follow-up rounds.** When a U or M role exceeds its limit (point estimate):
   - That row is excluded from its group's selection for that designer.
   - The group is selected again with the S4q rules. Missing energies and Monte Carlo records are computed as in S4q, with the S4q seeds and within the budgets.
   - The new U and M are confirmed at their binding pairs in the next round.
   - There are at most 3 rounds. Mplus is reported, not followed.

The S4q labels are not changed. This run adds a system-checked version of the advantage criterion.

## Checks (gate)
- **R1r**: the S4q U and M selections of the nonlinear groups are reproduced from the stored records.
- **R2r**: every pool built here has its nominal switching points equal to the model's within 1e-6 V.
- **R3r**: the confirmation code reproduces the stored S4q evaluation of C, U remap D 0.3 V k24 INV_Sn4 on the S4q pools: e_sys and bootstrap bounds of both encodings within 1e-12 LSB.
- **R4r**: every U and M role of the nonlinear groups is evaluated in round 0 or covered by S4q at the same pair.

The decisions are made only if R1r-R4r pass.

## Criteria
- **Q1c**: NONISO_MODEL_HOLDS_PROSPECTIVE_NL if every branch of every round-0 role is within max(15 % of the system value, 0.02 LSB). Otherwise NONISO_MODEL_FAILS_PROSPECTIVE_NL_<n>_OF_<m>.
- **Q4n**: FINAL_CELLS_HOLD_IN_SYSTEM_NL if every round-0 role meets its limit at its pair (point estimate). Otherwise FINAL_CELLS_EXCEED_NL_<roles>.
- **Q2s** (C and G separately): CO_DESIGN_ADVANTAGE_HOLDS_<scn>_SYSTEM if M/U <= 0.80 in every 0.2 and 0.3 LSB group, with every U and M confirmed in the system. The confirmations come from:
  - S4q, for the linear groups and the covered cells;
  - this run, otherwise;
  - the follow-up selections, where a role failed.

  Otherwise ADVANTAGE_FAILS_<scn>_SYSTEM_<groups:ratio>. UNRESOLVED_<scn>_SYSTEM_<groups> where a follow-up ends without a confirmed U and M.
- **Q5** (the failing group):
  - FAILURE_HOLDS_IN_SYSTEM if its U and M meet their limits in the system;
  - FAILURE_CHANGES_IN_SYSTEM_<ratio> if a role exceeds and the follow-up ends with a confirmed U and M;
  - FAILURE_UNRESOLVED otherwise.
- **Reported**:
  - for every role: e_sys over limit with the bootstrap 95 % interval, and model against system per branch;
  - the follow-up selections and their cells.

## Known before the freeze
- S4q results, both reviews and the Record.
- Post-hoc analyses of 2026-12-04 (scratch, design model, not part of S4q). For the failing group:
  - The selection path has no Monte Carlo decision: 195 smaller baseline rows fail the error limit, and 756 smaller co-design rows fail the error limit or the energy cap.
  - With every model error scaled by 1.024, its baseline misses the limit and the ratio becomes 0.557; scaled by 0.989, it becomes 0.930.
  - With the baseline restricted to the input remap, the linear-read group of the same encoding and target also gives 0.956.
  - Without the baseline's 10 % allowance it gives 0.843.
- A design-model exploration of a finer co-design grid of divider lengths (1.5-3.5 um) was running at the freeze. At the sf combos (27 C programming), rows with L = 2.5-3 um met the 0.2 LSB co-design limit; their energies were not yet computed.
- **Program check.** Before the freeze, in a scratch folder outside results/ with the smoke settings:
  - round 0, the forced follow-up and the decide phase ran;
  - one change followed: the stored pool paths are written relative to the repository root only when possible. No value is affected.
- No cell of this plan had been evaluated on a 2000-instance device pool.

## Limitations stated in advance
- **Pair.** One pair per cell: the largest model error over limit. The other pairs are not tested.
- **PCM.** Linear PCM in the pools. For the input remap this matches the nonlinear reads by E3a.
- **Decision rule.** Point estimates, as in S4q Q4; the bootstrap intervals are reported.
- **Not modelled.** Temperature dependence of the PCM, supply changes between programming and read, and aging, as in S4q.

## Record (after the freeze)

### Run
- Frozen 2026-12-04 16:34:14 JST: config 6860ef56, S4r_nlconfirm.py 76675e88, protocol 5550c036; S4q_noniso.py 545dcc5b and S4q_law.py 5d862564 as in S4q. All seven run_info files of the smoke and main runs carry the same 79 hashes.
- Smoke run results/S4r_20261204_1634_smoke (2 cells, 20 instances, first role forced to fail): init, round 0, the forced follow-up and decide ran; the follow-up selection stopped at the energy budget of the smoke settings, and R4r fails as expected (two cells only), so its labels are not interpreted.
- Main run results/S4r_20261204_1636:
  - init 16:36:09; confirm from 16:36:15 with two workers.
  - Round 0: 13 cells (75 roles) at 25 pool points; U remap k48 INV_Sn2 at ff85_v162 serves both its C and its G pair; no S4q pool had the same hardware and point. 3 cells (45 roles, all W15 nonlinear at 0.3 LSB) are covered by S4q at the same pair.
  - 18:38: the background process reached its 2-hour limit with 20 of the 25 pools written; the two pools in progress had left no file (a pool is written when complete). The phase was started again at 18:38:16 (run_info_confirm_183816.json), found the 20 stored pools ("0 s" in run.log) and built the other five. elapsed_s (2237.8 s) and pools_built in confirm_result.json count from this start.
  - 19:01:22: round 0 evaluated. One role exceeded its limit: G, W14|nonlinear|0.2, U remap D 0.15 V k80 INV_Sn4 (1.0055).
  - 19:01:41: follow-up selection of that group with that U excluded; it needed the energy of one new row and no Monte Carlo record. New U remap D 0.15 V k80 INV_Sn8 3.7566/1.3416 (39.93 um^2, E' 1047.7 fJ); new M D 0.15 V k4 INV_Sn2 0.84/4 (17.57 um^2, E' 1047.0 fJ); ratio 0.440.
  - 19:08-19:15: four pools of round 1; 19:15:40 round 1 evaluated, both roles pass.
  - In total 29 pools, 346-1264 s each; every nominal switching point equals the model's within 1.7e-10 V (R2r; the pool log calls this check "R1q", its name in the S4q pool builder).
- Decide 19:16:00 (decision.json, decide.log).

### Decisions
- Checks pass: R1r (40 groups reproduced), R2r (29 pools), R3r (C U remap D 0.3 V k24 INV_Sn4 on the S4q pools: largest differences 0 in e_sys and the bootstrap bounds), R4r (no role missing).
- Q1c NONISO_MODEL_HOLDS_PROSPECTIVE_NL: every branch of the 13 round-0 cells within max(15 %, 0.02 LSB); model / system 0.978-1.024 over round 0 and round 1 (largest |difference| / tolerance 0.162).
- Q4n FINAL_CELLS_EXCEED_NL_G:W14|nonlinear|0.2:U: 1.0055 (95 % interval 0.975-1.036; model 0.9966). Every other round-0 role meets its limit (point estimate).
- Q2s_C ADVANTAGE_FAILS_C_SYSTEM_W14|nonlinear|0.2:0.956; the other 23 C groups at 0.2 and 0.3 LSB 0.469-0.705, every U and M confirmed.
- Q2s_G CO_DESIGN_ADVANTAGE_HOLDS_G_SYSTEM: 0.304-0.516, with the follow-up of W14|nonlinear|0.2 (0.440 instead of 0.500).
- Q5 FAILURE_HOLDS_IN_SYSTEM. Failing group at ff27_v162 -> ff85_v162: U remap D 0.15 V k32 INV_Sn2 0.9943 (95 % interval 0.966-1.024; model 0.9904); M D 0.15 V k4 INV_Sx2 1.68/2 0.8834 (0.858-0.908; model 0.8826).

### Reported
- Round 0, e_sys / limit by role: C U 0.921-0.994, M 0.876-0.883; G U 0.935-1.006, M 0.744-0.996. Covered cells (S4q values at the same pairs and limits): C M 0.766, C U 0.846, G M 0.981.
- 95 % intervals that contain the limit: C U k32 (failing group), G U k80 INV_Sn4 (the exceeding role), G U k96 (W15 nonlinear 0.2), G U k48 INV_Sn2 (W15 nonlinear 0.3), G M D 0.3 V k2 INV_Sn2 0.84/2 (W15 nonlinear 0.2, 0.996; with Mplus), and the round-1 U.
- Round 1: U 0.9855 (0.956-1.017), M 0.8202 (0.797-0.843).
- The follow-up G selection equals the one that S4q's remap sensitivity had given (errors x1.0051, After the run of S4q): k80 INV_Sn8 and k4 INV_Sn2 0.84/4, ratio 0.440.
- Over S4q and S4r, every final cell of the 48 groups at 0.2 and 0.3 LSB in C and G has been evaluated in device pools at its binding pair: 26 cells in round 0 (13 + 13) and 2 in the follow-up; model / system 0.968-1.033 (S4q 0.968-1.033, S4r 0.978-1.024).

### Corrections of statements made before the run (the frozen text above is unchanged)
1. "Why" and "Limitations stated in advance" say that the input-remap error does not depend on the PCM read (E3a), so linear-PCM pools test the nonlinear reads. That holds only when programming and read happen at one point. With verify at P and the read at R, the PCM voltage at the switching point moves from D - delta_P to D - delta_R, and the read current scales by s(D - delta_R) / s(D - delta_P) instead of (D - delta_R) / (D - delta_P). The S4q Record (implementation notes) had noted this for the model (coefficient coth(D/V0)/V0 instead of 1/D); I did not carry it over to this plan (review A). Its size in the system is in After the run; the frozen labels describe the linear-PCM evaluation.
2. "Known before the freeze" counts "195 smaller baseline rows" and "756 smaller co-design rows". These include the rows of the same area as the selected cells; strictly smaller are 190 baseline rows (all failing the error limit) and 752 co-design rows (628 error limit, 124 energy cap) (review B).
3. "Known before the freeze" says that with every model error scaled by 1.024 the ratio becomes 0.557. That variant replaces one Monte Carlo result by the model (D 0.15 V k40 INV_S at ff27_v198, model clipping 7.19 %); had it passed, the ratio would be 0.775. A uniform error scale removes the failure only from about +1.85 %; between +0.97 % and +1.8 % the ratio is 0.944 (review B).

### Implementation notes (no decision changes)
- Covered roles (27 U/M and 18 Mplus roles of 3 cells) are not evaluated against their own limits in the code, and Q2s takes the linear groups as checked without reading the S4q confirmations. The limits equal those of the S4q roles of the same cells and pairs, and all S4q roles passed (reviews A and B).
- Nothing checks that a nonlinear-group cell is at the input remap; all 18 cells are (review A).
- Follow-up selections carry no Mplus, as the protocol says ("Mplus is reported, not followed").
- The protocol says "at most 3 rounds"; the code allows round 0 plus 3 follow-up rounds. One follow-up round was used.
- R3r writes its evaluation into confirm/ under a plan-style name with round "R3r"; a repeated decide would reread it. Decide ran once (review A).
- Q1c counts 75 roles; there are 26 distinct cell-encoding-branch comparisons (reviews A and B). The label is the same either way.
- The smoke did not reach a confirmed follow-up round. Review A re-derived the main run's follow-up with the original S4q Selector and another exclusion mechanism: identical.
- The run_info files do not record the ngspice version (ngspice-42, unchanged from S4q).
- e_sys excludes clipped instances, as in S4q (e.g., 74 lower-branch instance-levels of the C co-design cell of the failing group). Keeping them gives 0.9973 for the failing group's baseline (review A).

### After the run (not part of the decisions)
- What if the failing group's baseline had exceeded its limit (experiments/S4r_posthoc_whatif.py -> posthoc_whatif/; design model; 25 new energies stored there; no Monte Carlo needed): the frozen follow-up gives U remap D 0.15 V k32 INV_Sn4 (21.925 um^2, E' 994.7 fJ, model 0.982) and M D 0.15 V k8 INV_Sx2 1.68/2 (20.691 um^2, 992.1 fJ), ratio 0.944. Review B computed the same independently.
- Why the grid offers nothing smaller (same script, stored values): at D = 0.15 V the 0.84/4 um co-design dividers meet the C limit easily (0.59-0.76 of it) but need 1029-1097 fJ, 1.6-8.3 % above the cap of 1013 fJ; the 0.84/2 um dividers miss the limit by 3.0-4.4 %; of the 1.68/2 um cells up to the selected area only the one with INV_Sx2 stays under the cap (997 fJ).
- Finer co-design grid for the failing group (experiments/S4q_explore_*.py, results/S4q_grid_20261204_1555, NOTE_post_hoc.txt): D 0.15 V k4 INV_Sn4 0.84/2.5 gives 0.755 within the cap (model 0.894, E'/cap 0.9956, clipping 2.69 %); in device pools at sf27_v198 -> sf85_v198 it is at 0.890 of its limit (0.869-0.915). Only the co-design grid was refined (scenario C, D 0.15 V); a smaller row (0.742) would need Monte Carlo (review B).
- The failing group's baseline at other pairs (review A, pools built in its own folder): the two nearest untested pairs also pass, sf27_v162 -> sf85_v162 0.9916 and ff27_v198 -> ff85_v198 0.9906; the confirmed pair is the worst of the three in the system too.
- Nonlinear reads in the pools (experiments/S4r_posthoc_sinh.py -> posthoc_sinh/): every S4r cell and the 3 covered cells evaluated with the sinh read of each role's group, through the repository's own programming and read functions (with P = R this equals the linear evaluation):
  - e_sys changes by -0.001 % to +0.465 % over 82 role-reads (most with V0 0.6 V; W14 at 1 V up to +0.24 %); the failing group's U 0.9943 -> 0.9945.
  - G W15|v0.6_b-0.5|0.2 M (D 0.3 V k2 INV_Sn2 0.84/2, sf85_v198 -> sfm40_v198): 0.9960 -> 1.0007, so it exceeds its limit under its own read; its U goes 0.9936 -> 0.9976. Review A found the same values with its own code.
  - The follow-up rule applied to that M (design model, no Monte Carlo needed): M D 0.3 V k4 INV_Sn2 0.84/2 (13.17 um^2, model 0.965), ratio 0.318. In device pools at its binding pair (ff85_v198 -> ffm40_v198; two new pools in posthoc_sinh/pools, nominal check passed): 0.980 with the linear PCM and 0.986 (95 % interval 0.960-1.012) with its own read, so it meets its limit.
- Which limit sizes the selected cells (experiments/S4q_posthoc_binding.py -> results/S4q_20261202_2158/posthoc_binding.json; model; the smallest feasible row meeting one limit alone, against the selected area):
  - Baselines. G: the error limit alone admits nothing below 0.96 of the selected area in all 24 groups (in W15 linear 0.3 clipping binds too). C: the error limit sizes 3 groups (W14 linear and nonlinear 0.2, W14 linear 0.3) and, with clipping, W15 linear 0.2; clipping sizes the 10 W15 groups at 0.3 LSB (error alone 0.69-0.73, clipping alone 1.08); both act in the other 10. I45: clipping sizes 23 groups (error alone 0.50-0.94); W14 nonlinear 0.2 LSB is sized jointly, mainly by its error (0.95).
  - Co-design cells: the energy cap sizes all 24 I45 groups, 23 C groups and 12 G groups (smaller rows meet both the error limit and 4 % clipping); in 11 G groups the error and clipping limits do, and in one C and one G group the clipping signed off by Monte Carlo.
- Post hoc work that ran during the confirm phase (none of it feeds S4r; review A): S4q_posthoc_failure.py wrote posthoc_failure.json at 18:54; the finer-grid pool check ran at 18:10-18:11 with two workers alongside S4r's two workers.
- Area beyond the transistor footprint (2026-12-05, experiments/S4r_posthoc_area.py -> posthoc_area/; stored selections only). The cost model counts six transistor footprints, (L + 0.58)(W + 0.26) um^2 each; a layout adds device spacing, the n-well of the pMOS, taps, gate and PCM contacts and routing, and it can share source and drain diffusion (the five nMOS have their sources at ground and the pull-downs share the match line). Selected cells: S4md (4 groups), S4me (20), the 25-point selections with the clipping model (S4q I25, which reproduces S4o and, at level 14, S4m; 24 groups at 0.2 and 0.3 LSB), C and G at 0.2 and 0.3 LSB (48, with the follow-up above) and the decided 0.1 LSB groups of C, G, I25 and I45 (50). R1: the footprint sum rebuilt from every cell key equals the stored area of all 292 cells; R2: the rebuilt ratio equals the stored ratio of all 146 pairs; R3: the device types are those of E3b and of the ML netlist. Models, each isolating one effect: the same area x added to both cells; device boxes (nMOS +0.27 um in W and L, difftap.3; the pMOS kept 0.52 um from n+ diffusion, difftap.8 plus difftap.9: +0.77 um in L, +0.51 um in W, n-well at least 0.84 um wide); shared diffusion (the best arrangement of the five nMOS into strips, at most three shared regions; 0.28 um between the two gates of a shared contact, 0.36 um between an nfet_01v8 and an nfet_01v8_lvt gate, lvtn.3a and lvtn.4b); boxes and sharing together; a cell area floor F set by wiring (0.80 at F = 0.8 U).
  - Below 0.80 in every model: S4me 0.621 (0.689 with boxes, 0.635 shared, 0.714 with both; 0.80 only with 11.5 um^2 more on top of both), I25 at level 15 0.601 (0.710 with both, 12.1 um^2 more), G 0.304-0.516 (at most 0.610 with both, 22.8 um^2 more), C at 0.2 LSB 0.469-0.484 (at most 0.626, 25.6 um^2 more), and the 0.1 LSB groups of C and G (0.389-0.525; 39.9 um^2 more).
  - Layout-dependent: the 25-point ratios at level 14, with Monte Carlo sign-off (S4md 0.753-0.785) and with the clipping model (I25 0.705-0.761), reach 0.80 at x = 0.90-6.25 um^2 on the footprint and are 0.805-0.896 with boxes and sharing (S4md 0.805-0.847 with the boxes alone). C at 0.3 LSB (0.689-0.705) reaches 0.80 at x = 6.25-10.28 um^2 on the footprint and is 0.794-0.805 with boxes and sharing (0.80 within 0.22-0.77 um^2 more). The failing group (0.956) exceeds 1 with shared diffusion (1.006).
  - The isothermal 0.1 LSB ratios keep their side of 1 in every model: nonlinear reads 0.543-0.768 (at most 0.876 with boxes and sharing), linear reads 1.242-2.130 (at least 1.175).
  - So the frozen 0.80 decisions at level 14 over 25 points (S4m, S4md) and the C advantage at 0.3 LSB hold on the footprint and depend on the layout; the decisions with all levels programmed, the G advantage and the C advantage at 0.2 LSB stay below 0.80 under each of these layout effects.
  - Reviews of this analysis (two, independent; each finding checked). B recomputed the first version (sha256 a693bdd9..., output 3e136b6d...) blind and reproduced all 2054 values; A reproduced the first and second versions with its own code. Corrections made after them: the pMOS box (first 0.70 um isotropic, which left 0.485 um of p+ to n+ spacing; now 0.77 um in L and 0.51 um in W, because the footprint already holds the end caps in W), R2 also for the 0.1 LSB pairs, a shared-diffusion model (B: equal-width dividers and pull-downs let the baseline share more), the 0.36 um limit between nfet_01v8 and nfet_01v8_lvt gates and the best arrangement per cell (A), boxes and sharing together and an nMOS margin sweep (A: the boxes are not a bound on the ratio), the isothermal 0.1 LSB groups and the clipping-model selections (A), a device-type check (A). Review A's rough count of gate contacts and a well tap is 0.5-1 um^2 per cell (an estimate, not a layout). The results above are from the final script; earlier outputs are not kept.

### Audit (two independent reviews, each finding checked)
Review A (code and physics):
- No critical finding. Its own code reproduces every stored evaluation within 3.4e-12 LSB; the S4r pools carry the S4q draws (L6T pools bit-identical across runs for the same hardware and point); the hashes are consistent; the five labels re-derived.
- M1, linear-PCM pools at P != R: correct (Correction 1, After the run). I checked it with the repository's own functions (S4r_posthoc_sinh.py): same values.
- M2, Q5 rests on a 0.57 % margin: correct as stated, and the nearest untested pairs pass. Its further statement, that an exceeding baseline would give 0.557 (from the protocol) and that Q2s_C would then hold, is not right: 0.557 belongs to the uniform error scaling; the frozen follow-up after excluding this baseline gives 0.944 (S4r_posthoc_whatif.py; review B the same), so Q5 would read FAILURE_CHANGES_IN_SYSTEM_0.944 and Q2s_C would still fail.
- Minor items: Implementation notes.
Review B (blind recomputation, then interpretation):
- Step 1 hashed at 19:26:34, before any frozen output was opened. Step 2: no difference (labels, checks, the 77 rows of decision.json and confirm_result.json, the follow-up, the 48 ratios, the new energy row).
- Claims on the post hoc analyses confirmed, with the counting note (Correction 2), the Monte Carlo stand-ins of the variants (Correction 3), the share of the divider term (76-100 % of the total two-point mean square; of the excess over the isothermal value all of it in the lower branch and 53-97 % in the upper) and the limits of the finer grid.
- Statements drawn from the results: 4 supported, 7 reworded, none wrong; rounding: 1.0055 is 1.005, the 0.1 LSB range is 0.39-0.52. The rewordings are the ones used.
- Under E'(M) <= E'(U), a baseline that fails in the system can improve the ratio: the G follow-up baseline is 5.8 % larger with 0.7 % more energy, which raised the co-design's cap (0.500 -> 0.440).

### Reading
- Every final cell of the 48 groups at 0.2 and 0.3 LSB in C and G has now been checked in device pools at its binding temperature pair. In the frozen (linear-PCM) evaluation the co-design keeps its advantage in 47 groups (C 0.469-0.705, G 0.304-0.516), and the one failure (C, level 14, nonlinear read, 0.2 LSB, 0.956) holds in the system.
- The failure is not a sampling outcome: no Monte Carlo decision lies on its selection path, and had its baseline exceeded in the pools the next baseline would also be a low-energy remap cell at D = 0.15 V (0.944). It is set by the energy rule on the grid: the dividers that meet the limit need 1.6-8.3 % more energy than the cap, and a 2.5-um divider, absent from the grid, gives 0.755 (0.890 in pools). A uniform model error of about +1.85 % would remove it.
- The linear-PCM pools are exact for the nonlinear reads only isothermally. Across temperatures the read changes e_sys by up to +0.47 %, and one co-design cell reaches 1.001 of its limit under its own read; its successor keeps that group far below 0.80 (0.318).
- The cells sit at the edge of their limits (several at 0.99-1.00 in device pools; one baseline exceeded, 1.0055, and was replaced), so the sign-off leaves no margin for effects outside the model (PCM temperature dependence, reference errors, supply changes, aging).
- With programming at any temperature the re-exposed error sizes every baseline; programmed at 27 C, clipping still sizes the level-15 baselines at 0.3 LSB and acts jointly in 10 more groups; isothermally, clipping sizes all but one. The co-design cells are mostly held by the energy cap.

### Later note (2026-12-11)
- "Every final cell of the 48 groups ... has been evaluated in device pools at its binding pair" refers to the S4q and S4r selections.
- It does not hold for the later selections (S4v, S5e, S5f): 15 of the 51 cells chosen in S5f appear in the confirmation records of S4q and S4r, and those were evaluated at one year and at the S4q pairs only.
