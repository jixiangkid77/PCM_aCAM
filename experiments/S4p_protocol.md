# S4p protocol: non-isothermal sign-off (program at 27 C, read at -40 C and 85 C) and aging sensitivity

Frozen before the smoke run. The plan is `experiments/S4p_config.json` and the code is `experiments/S4p_nonisothermal.py`. The code reuses the S4n pool builder, cell-level and forest statistics, and the S4n plan (cell-nodes, roles, limits). Pools of the S4n run are reused where S4n built the same hardware and point.

## Why
All sign-offs so far are isothermal: the cell is programmed and read at the same point, so threshold verify absorbs the transistor state of that point.

A cell programmed at room temperature and read hot or cold sees its switching points and divider characteristics move after programming. With references that follow the nominal devices, the nominal cell stays exact. Each instance's absorbed mismatch, however, is re-exposed by the temperature change, the same way drift compensation re-exposes it.

The paper names this only as a limitation (about 44 mV of V_sw shift from 27 to 85 C). Transistor aging after programming is a change of the same kind; its size is device- and stress-specific.

## What is done
**Cells.** The 8 S4n cell-nodes: every U and M selection of S4md (W14) and S4me (W15), with their limits.

**Points.** All at VDD 1.8 V.
- Corners: tt, plus the corner of each cell-node's worst isothermal error point. That is sf for seven cell-nodes and ff for the supply-node W14 baseline.
- Programming at 27 C.
- Read at -40 C and 85 C, with 27 C as the isothermal reference.

**Pools.** The S4n builder (E4 procedure, 2000 instances, the same instances at every point).
- 34 pools are built here.
- The rest are reused from the S4n run (tt27 for every hardware, sf85 for the four co-design hardware cells).

**Cell level.** Every instance at every level:
1. Programming on the 27 C pool.
2. Uniform drift to 1 year (a_hat = a).
3. Compensation at the cell's node.
4. Bound on the read pool.

The references at read are either:
- tracked: V_SL = V_sp,nom(T) + D_eff and the input map from the nominal lower divider at T; or
- untracked: both kept at 27 C.

The output is e_sys: the maximum over the two branch types of the rms over the encoded levels. The isothermal values at the same points (programming and read on the read pool) are computed for comparison.

**Forest level.** The S4n forest statistics with programming and read on different pools and tracked references:
- 300 forests;
- uniform drift and PCM noise;
- accuracy loss from bound violations.

**Aging sensitivity.** From the nominal curves of the 27 C pools, per level, and as the rms over the encoded levels, in LSB per mV:
- an un-absorbed random threshold shift of the divider;
- a shift of the switching point.

## Checks
- **R1p**: new pools meet the S4n R1n check. Reused pools have the sha256 recorded by S4n.
- **R2p**: the isothermal statistics at points also evaluated by S4n equal the S4n values.
- **R3p**: the two-pool code path on one pool equals the isothermal path exactly.

## Criteria
- **P1**: NONISOTHERMAL_HOLDS_WITH_TRACKED_REFERENCES if e_sys (tracked) <= the smallest limit of its roles for every cell-node, corner and read temperature. Otherwise NONISOTHERMAL_EXCEEDS_<list>, with e_sys / limit and the bootstrap interval.
- **Reported**:
  - the ratio to the isothermal read;
  - untracked references;
  - forest and PCM-noise statistics, and the accuracy loss;
  - top-level clipping at 27 C programming;
  - the isothermal model against the system at the new points (from the S4n build records);
  - the aging sensitivity.
- **Gate**: decisions only if R1p, R2p and R3p pass.

## Known before the freeze
- **S4n.** The S4n plan and smoke run, and the S4n instruments of the main run. When this plan was written, no system result of the main run had been seen.
- **Prior estimate.** The paper's estimate of the V_sw shift. No non-isothermal result for this cell family existed.
- **Smoke run.** One W14 cell, the tt and sf corners and 20 instances, reusing the S4n smoke pools. Its folder keeps the suffix _smoke.

## Limitations stated in advance
- **PCM temperature dependence is not modelled.** A uniform factor would be absorbed by the replica a_hat; a state-dependent one would not.
- **Fixed supply and programming temperature.** No supply change between programming and read, and no programming at temperatures other than 27 C.
- **Ideal references.** The reference circuits are taken as ideal trackers without their own mismatch.
- **Aging is a sensitivity only.** No aging model is used.
- **Corners.** ss and fs are not covered.

## Record (after the freeze)

### Run
- Freeze before the smoke run. Smoke run results/S4p_20261202_1650_smoke (16:50:38-16:51:41): one W14 cell (k2 INV_S 0.42/2), tt and sf, 20 instances, 6 pools (4 built, tt27 and sf85 reused from the S4n smoke run); all phases ran and R1p-R3p passed; the decision of a 20-instance smoke run is not interpreted.
- Main run results/S4p_20261202_1738: init 17:38:55 (8 cell-nodes, 7 hardware cells, 45 pools: 34 built here, 11 reused from S4n). The build started at 17:44:13 on two processes, at the lowest priority while S4o and the reviews of S4n and S4o ran. The background job running the build was stopped at its two-hour limit (19:44:13) after 25 of the 34 pools; the build phase was resumed at 19:44:21 with the same files (finished pools are skipped by design) and rebuilt the two pools that were in progress (k4 INV_S 0.84/2 at sfm40, k24 INV_Sn8 at tt85). Build done 20:20:03 (34 pools, 349-1021 s each). System 20:20:04-20:26:57 (54 jobs, 36 of them with 300 forests); decide 20:26:58.
- The resumed build phase overwrote run_info_build.json (its start is 19:44:21); the first start is in run.log.
- The 40 hashes of run_info_init equal those of the later phases except experiments/S4n_protocol.md, which is hashed as a reused file and changed when the S4n Record was appended (after the S4p init); S4p does not read it. The smoke run's hashes of code, plan, protocol and inputs equal those of the main run; its two other hashes are the S4n smoke pools it reused.

### Corrections
- The decide phase did not compute two reported items of the protocol: the isothermal model against the system at the new points, and the comparison of the top-level clipping at 27 C programming with the isothermal worst clipping points (only the pool clipping at programming is stored). The per-level values are in the system files but not in decision.json. experiments/S4p_posthoc.py, written after the run and not frozen, reads the stored records and pools and writes posthoc.json into the run folder: the two missing items, the per-level aging maxima and the divider shift that reaches the limit, P1 counted with the corners named per cell-node, the tracked error without the per-level mean errors, the references kept at 27 C one at a time, and the aging sensitivity on the read pools. Review B obtained the same numbers for the two missing items with its own code, and my separate scripts gave the same numbers for the reference split, the aging on the read pools and the level means.
- No code, plan or result was changed after the freeze.

### Decisions
- Checks: R1p (34 new pools pass the S4n R1n check; the 11 reused pools have the sha256 recorded by S4n), R2p (the isothermal statistics equal S4n at the 12 shared cell-node-points) and R3p (the two-pool path on one pool equals the isothermal path in every field of 54 files) pass.
- P1 NONISOTHERMAL_EXCEEDS: 17 of the 36 non-isothermal cell-node-points exceed their limits with tracked references (point estimates 1.034-1.514; every bootstrap interval lies above the limit, lowest lower bound 1.007; no passing interval reaches it, highest upper bound 0.987):
  - W14 U supply k10 at ttm40, ffm40, sfm40: 1.425, 1.507, 1.514;
  - W14 U remap k10 at tt85, ff85, sf85: 1.161, 1.170, 1.165;
  - W14 U remap k20 (D 0.2 V) at tt85, sf85: 1.245, 1.266;
  - W15 U remap k24 at tt85, sf85: 1.235, 1.267;
  - W14 M k1 at ttm40, sfm40, sf85: 1.048, 1.092, 1.061;
  - W14 M k4 0.84/2 (D 0.15 V) at sf85: 1.034;
  - W15 M k4 INV_Sx2 at ttm40, sfm40, sf85: 1.096, 1.116, 1.075.
  The W14 M k2 0.42/2 (D 0.2 V) passes everywhere (at most 0.711). The rows are correlated: the same instances everywhere, and the two k10 nodes share pools.
- Isothermal read at the same points (programming and read on the read pool): every cell-node-point meets its limit (at most 0.971, k1 at sf85).
- Reported:
  - tracked / isothermal read 0.949-2.511: supply node 2.40-2.51 at -40 C and 1.36-1.39 at 85 C; remap-node baselines 0.95-1.07 at -40 C and 1.33-1.41 at 85 C; co-design cells 1.17-1.52 at -40 C and 0.99-1.21 at 85 C. The ratio is below 1 in 5 rows (remap baselines read cold 0.949-0.975, k2 at tt85 0.995). The binding branch is UINV in every tracked and every isothermal-read row.
  - untracked references (both kept at 27 C): 4.66-39.97 times the limit (1.37-8.79 LSB);
  - aging sensitivity at the 27 C pools (rms over the encoded levels): divider threshold 0.072-0.189 LSB per mV (supply node 0.137-0.143, remap baselines 0.164-0.189, co-design cells 0.072-0.125), switching point 0.016-0.066 LSB per mV;
  - forest (tracked references): uniform-drift rms 0.14-0.34 LSB (larger branch); PCM noise 1.417-1.462 LSB; accuracy loss with PCM noise 2.40-3.01 pp; with uniform drift alone the loss is -0.38 to +0.04 pp (a negative loss is a small gain); W14 and W15 losses are not comparable (encoding of digits, see S4n);
  - after the run (S4p_posthoc.py): the isothermal model against the system at the 42 new cell-node-points, 84 of 84 branch comparisons within the S4j J1 tolerance, model / system 0.975-1.030 (at most 0.20 of the tolerance; the largest per-level deviation 6.6 % at level 14, at most 3.4 % below the top two levels; mean model / system U L6T 1.016, U UINV 1.005, M L6T 1.002, M UINV 0.987); top-level clipping at 27 C programming 2.10-3.85 % in the pools (larger branch; model 2.07-4.35 %), below the isothermal worst clipping points (model 3.12-6.30 %, S4n pools 3.20-5.30 %); the largest per-level aging sensitivity 0.289 (divider) and 0.106 (switching point) LSB per mV, at the top levels.

### Audit (two independent reviews, each finding checked)
Review A (code and physics; no critical finding):
- Reproduction: all 54 jobs and all five variants (per-level rms within 1.8e-15 LSB, e_sys within 5.6e-17, counts equal); an independent path with its own interpolation, map and root finding (two jobs, both references: within 1.3e-10 LSB per instance); its own bootstrap within 0.001 of the stored intervals; the first 4 instances of three built pools rebuilt with ngspice (identical; UINV v_sp within 4e-13 V); the forest statistics of three jobs (counts, histograms and accuracy losses equal, rms within 1 ulp; the forest rms equals the occupancy-weighted cell-level rms within 0.2 %); the aging rows exactly, and a finite-difference check of the aging slopes on every instance (within 0.5 % of the nominal-curve values). The same instances at every temperature: switching-point deviations correlate at 0.998 or more between 27 C and the read pool.
- The two-pool model implements the protocol: targets and clipping come from the 27 C pool, the read from the read pool with a * g_t; tracked references use v_sp_nom and the map of the read pool; "untracked" copies both from the 27 C pool, and nothing else in the read path depends on the programming pool.
- Major (interpretation, checked by me with my own script over all 36 rows and by S4p_posthoc.py): the untracked value mixes two references whose errors partly cancel. V_SL alone kept at 27 C gives 3.76-18.79 times the limit, the map alone 3.29-54.48 (without the 15 LSB cut; up to 11206 instance-levels beyond it, k20 at sfm40), both together 4.66-39.97 (reproduced exactly); for k2 and k4 0.84/2 the combined value is below the V_SL-only one. The untracked value therefore does not measure the switching-point shift (nominal V_sw -43.9 to -49.1 mV at 85 C, which confirms the earlier estimate of about 44 mV, and +53.2 to +58.8 mV at -40 C), and either reference alone at 27 C is as unusable as both.
- Minor:
  - the model-against-system item was not produced by the decide phase (see Corrections);
  - the aging values are 27 C sensitivities, as planned; on the read pools the divider sensitivity is 1.150-1.190 times larger at -40 C and 0.891-0.910 times at 85 C, the switching-point sensitivity is unchanged (checked by me on the read pools);
  - the aging docstring says "per level and type", but the output is one per-level array from the lower nominal curve; the upper curve changes it by at most 0.7 %;
  - weak check coverage, none of it fired: R3p cannot detect swapped pools and does not exercise the untracked branch; R1p of built pools reuses R1n, whose model and pool share the tag; R2p skips missing S4n files without an expected count (12 found, as expected) and compares rms and n_clipped only (an extended R2p over 96 comparisons gives 0 differences); a NaN would pass the max over types and P1, and an empty level would enter the bootstrap as 0 (no NaN, extreme or empty level occurred);
  - the build restart and the overwritten run_info_build.json (recorded under Run);
  - corners: the config takes, for each hardware cell, tt plus the worst-error corners of its cell-nodes and runs every cell-node at all of them, while the protocol text names the corners per cell-node; the two k10 nodes therefore also ran at each other's corner (supply node at sf, remap node at ff; 4 rows, 2 of them failing). Counted per cell-node as in the protocol text, 15 of 32 rows exceed; the verdict is the same;
  - "the nominal cell stays exact" holds for the lower branch only: the map replica is the lower divider at V_sw, the upper divider sits at V_Y*, and V_Y* - V_sw moves by 10-20 mV with temperature, so the nominal upper cell has 0.016-0.054 LSB rms over the levels at the read temperature (at most 0.013 at 27 C). This is part of the results; with the per-level mean errors removed entirely, all 17 failing rows stay above their limits (lowest 1.032; checked by me from the stored level statistics: the rms of the UINV level means is 0.012-0.056 LSB read cold or hot, 0.004-0.021 at 27 C).
- Physics: the switching-point change contributes at most 0.064 LSB (15 a_m rms(G/dG) sigma(dS) / D within 1 %); the change of the divider curve carries the excess (0.21-0.32 LSB cold and 0.10-0.15 LSB hot for the U cells) and scales roughly with |1 - T27/T|, which is why cold is worse; its correlation with the 27 C error sets whether the total rises (about 0 at the supply node, whose 27 C error comes from the pull-down; -0.65 to -0.69 cold and +0.18 to +0.36 hot for the remap U cells). A regression on the E4 mismatch draws (R^2 >= 0.96) shows the divider's vth0 and toxe terms growing when cold while the voff term changes with the opposite sign (tvoff = 0 in the model card; nfactor mismatch is not used for nfet_01v8); the 27 C remap error of the U cells is dominated by voff. The result therefore reflects the temperature behaviour of the sky130 statistical mismatch model, which is not validated across temperature.
- PCM temperature dependence (stated limitation, quantified): each meV of activation-energy difference between a state and the replica gives 0.062 LSB (85 C) and 0.110 LSB (-40 C) rms over the W14 levels (checked by hand: 1 meV / k = 11.6 K times the change of 1/T, times 15 rms(G/dG)); a few meV would rival the limits, so S4p is a CMOS-only result.
- Files that changed under the source tree during the review (README, the S4n Record, the figure script and Fig. 7, S4p_posthoc.py and posthoc.json) were my own edits; the reviewed S4p code, config, protocol and run outputs equal the hashes of run_info.

Review B (independent recomputation from the stored files; its code imports no experiment code):
- It reproduces decision.json (54 rows, 1026 numeric fields, largest difference 0) and tables.md (414 rounded cells, 0 disagreements), the P1 list and R1p-R3p. a(1 y) equals the E4 factor ((31536000 + 20) / 20)^-0.049 exactly; the sha256 of all 45 pools match; R2p holds for the means and all counts too (the code compares rms and n_clipped only); no instance exceeds 15 LSB in any tracked, untracked or isothermal-read row; n_clipped is identical across the variants, as it must be (clipping is set at programming).
- No check exercises the cross-pool path (R3p uses one pool for both roles). Its evidence that the path works: the instance V_sp deviations correlate 0.998-1.000 between the 27 C pool and each read pool (permuted control -0.02); tracked errors are nearly zero-mean (mean^2 / rms^2 at most 0.065), as expected when the nominal cell is nearly exact (see review A on the upper branch); untracked errors are almost all offset (0.91-1.00).
- Code notes, no result changed: for built pools R1p re-reads the stored R1n instead of recomputing it, and the decide phase does not recheck the sha256 (the system phase checks it before use).
- Corrections of my first reading, checked by me:
  - "The baselines exceed more than the co-design cells" is overstated. At -40 C two co-design cells (k1, W15 M) exceed while every remap-node baseline passes (at most 0.859), and the co-design cells are more temperature-sensitive cold (1.17-1.52 against 0.95-1.07). The baselines exceed more only at the supply node read cold and at the remap node read hot, and their limits are 1.10 times the target, the co-design limits equal it.
  - The uniform-drift numbers are losses: -0.38 to +0.04 pp of loss is an accuracy change of +0.38 to -0.04 pp. PCM noise dominates the forest errors (1.42-1.46 against 0.14-0.34 LSB), so the forest accuracy hardly reflects P1; per-dataset losses reach 1.72 pp and single-forest losses 4.26 pp.
  - A temperature change does not always add error: tracked / isothermal read is below 1 in 5 rows.
  - The mechanism is not decomposed. "Verify again at the read temperature" is tested only as programming on the read pool (the isothermal read, which passes); re-verifying after a 27 C programming was not simulated. The result covers tt plus one corner at 1.8 V, with ideal references and temperature-independent PCM, so the tracked results are optimistic. The untracked failure is a requirement on the reference offset rather than on the cells.
  - Aging: in quadrature with the 27 C isothermal error, the limit is reached at 0.18-3.59 mV rms of divider shift (k20 0.18-0.24, k24 0.36-0.42, k10 remap 0.72-0.84, k2 2.9-3.6); a divider shift alone reaches 0.2 LSB at 1.06-2.77 mV. Only the 27 C nominal curves are used, and no aging magnitudes are modelled.

### Reading
- The isothermal 25-point sign-off does not cover a temperature change between programming and read. With references that track the nominal devices, 17 of 36 cell-node-points exceed their limits (15 of the 32 named per cell-node in the protocol text), while programming on the read pool (the same instances) meets every limit. The excess therefore comes from programming at 27 C: threshold verify absorbed each instance's state only there. In the model the change of the divider curve with temperature carries it, i.e. the temperature behaviour of the PDK's statistical mismatch model, which is not validated across temperature.
- The pattern follows node and read temperature: the supply node read cold (2.40-2.51 times its isothermal value), the remap baselines read hot (1.33-1.41), the co-design cells both ways (1.17-1.52 cold, 0.99-1.21 hot); the remap baselines read cold improve slightly. The corner changes the result little.
- The cell with the largest isothermal margin (k2 0.42/2, D 0.2 V) passes everywhere.
- References kept at 27 C fail by 4.7-40 times the limits, almost all of it offset, and keeping either one alone at 27 C fails too (3.3-54 times): both must follow the nominal devices.
- A divider shift after programming (aging) of a fraction of a mV uses up the remaining budget of the cells near their limits; read cold the divider sensitivity is about 1.17 times larger.
- The paper may state: the isothermal sign-off does not cover the programming-to-read temperature change; with ideal tracking references 17 of 36 cases exceed (up to 1.51); programmed at the read temperature all meet their limits; the sign-off must cover the temperature pair (or program at the read temperature); both references must track; aging sensitivities at 27 C as above; the mismatch model is not validated over temperature. It may not state: tracking references suffice; S4p overturns the area comparison (no non-isothermal re-selection was made); aging is negligible; re-verifying at the read temperature solves it in practice; the co-design cells are more robust to temperature than the baselines; the untracked error measures the switching-point shift.
