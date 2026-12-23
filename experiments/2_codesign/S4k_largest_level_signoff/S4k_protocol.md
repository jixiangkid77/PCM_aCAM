# S4k protocol: sign-off rules independent of the evaluated workload and of the baseline's clipping

Frozen before the design phase. The plan is `experiments/S4k_config.json` and the code is `experiments/S4k_signoff.py`. Cost model, tt space (D <= 0.3 V), guards and selection rules are those of S4g/S4i; the instrument and system phases of `experiments/S4g_cell_system.py` are run unchanged on the new cells; the PVT part reads the stored S4j spaces.

## Why
- S4i: the occupancy-weighted laws are accurate per workload once clipping is removed; the own-workload sign-off is safe in sample but does not transfer to other workloads; the uniform sign-off M* is not a bound for every workload. Its audits asked for a workload-agnostic sign-off with its area cost, a test on forests not used for the sign-off, and a clipping term in the laws.
- S4j: at 0.2 and 0.3 LSB the worst-case baseline is set by top-level clipping at fast corners, 85 C and 1.98 V. The advantage must be checked against a baseline whose clipping is removed.

## Designs (tt, 27 C)
- U*, M*: S4g/S4i (uniform weighting over levels).
- Umax, Mmax (workload-agnostic): as U*, M* with the largest per-level error over both branches in place of e_cell (upper branch including the shared-data-line residual at the input remap); M with E' <= E'(Umax). For any occupancy the occupancy-weighted error is then at most the signed-off value.
- Mw_ho_d_s (held-out forest): the S4i own-workload rule with the occupancy of the other two splits of dataset d; judged on the 20 units of split s of d.

## Clipping term
Bounds whose required conductance exceeds G_MAX are programmed at G_MAX; the bound shifts by the missing conductance divided by the instance's gain. With the deviations of the S4b/S4c clipping model (pull-down or V_Y* deviation delta, divider mismatch eps, offset of the upper branch), the added mean square per level is q_l = E[(15 g_l (1 - exp(arg - eps)) / dg)^2 ; eps > arg]. Per dataset and type the prediction is sqrt(sum_l h_l (e_l^2 + q_l) / sum_l h_l) with h the dataset's occupancy of all bounds and e_l the S4i per-level law.

## PVT (S4j spaces, 25 points)
Main S4j worst-case rules, with three clipping settings: keep (S4j, regression R1k d), trim_U (the baseline's clipping constraint removed: an ideal, free remedy), trim_both. Energies at each point are simulated with the stored V_Y*, as in S4j.

## Checks
- R1k: (a) per-split histograms sum to the S4i per-dataset histograms; (b) the tt space equals the S4g space and U*, M* equal S4i; (c) per-dataset system errors equal the S4i values; (d) the PVT part with clipping kept reproduces the S4j main selections.
- R2k: the clipping-term prediction with q = 0 equals the S4i prediction.
- R3k: the clipped fraction from the same integration equals the S4b/S4c clipping model per level within 0.02 x max(P_clip, 0.05).
- System checks as S4g (R0g, instrument checks, E5 C5, units, K1 on new cells).

## Criteria
- **K16a:** Mmax system error <= 1.10 r* on every dataset and every (dataset, split). MAXLEVEL_SIGNOFF_SAFE / UNSAFE.
- **K16b:** per target, A(Mmax) <= 0.80 A(Umax) with E'(Mmax) <= E'(Umax). MAXLEVEL_ADVANTAGE_<targets> / NONE.
- **K17:** every Mw_ho_d_s system error on split s of d <= 1.10 r*. HELDOUT_SIGNOFF_HOLDS / FAILS.
- **K18:** every (cell, dataset) pair of the S4b-S4i equal-divider cells (anchors excluded) and the new cells within 10 % of the prediction with the clipping term. CLIPPED_LAW_HOLDS / FAILS.
- **K19:** trim_U at 0.2 and 0.3 LSB: A(M_wc) <= 0.80 A(U_wc) and E'_wc(M_wc) <= E'_wc(U_wc). ADVANTAGE_SURVIVES_BASELINE_TRIM / ADVANTAGE_NEEDS_BASELINE_CLIPPING.
- Reported: Mmax/M*, Umax/U*, Mmax/Mw_own; per-split values of U*, M*, Umax; K18 without the clipping term; trim_both; 0.1 LSB in the PVT variants; the binding constraint of each PVT design. Decisions only if all checks pass.

## Known before the freeze
- S4i: all per-dataset system errors of S4b-S4i cells; two K14 pairs outside 10 % without a clipping term (S4b U_r010 and U_r030 on digits); with the measured clipped excess apportioned by occupancy every pair was within about 2.3 % (S4i audit). The clipping-term model of this plan has not been compared with any system value before the freeze.
- S4i audit: for an occupancy at the top level only, M*(0.1) reaches 1.23 r* and U*(0.1) 1.59 r*; Mstare_r020 and Mstare_r030 stay below r* for any occupancy, so Mmax(0.2/0.3) may equal M*. A per-split check kept every S4i own sign-off at or below 1.011 r* (in sample).
- S4j: at 0.2/0.3 LSB no U smaller than 21.92 um2 meets clipping at ff85_v198, while 107 / 284 of them meet the error target.
- Program check before the freeze: the clipping-term integration on the S4d cell Mstar_r010 at tt reproduces the clipping model's clipped fraction per level within 4e-5 (relative to max(P_clip, 0.05)) for both branches, and q is finite and non-negative. No q was compared with a system value; no selection of this plan was computed.

## Limitations stated in advance
- K16-K18 at tt, 27 C, five workloads, linear PCM, bound errors only, static energy, footprint area.
- The clipping remedy of K19 is ideal and free; it is an upper bound on what a remedy can give the baseline.
- Held-out splits share the device pool of each cell; they test the forest, not the devices.

## Record (after the freeze)

### Run
- Plan files written 17:01 (code 17:01:19, config 17:01:32, protocol 17:01:58). Run folder `results/S4k_20261129_1702`: design 17:02-17:23 (R1k a, b pass; 6706 rows equal to S4g with zero difference); pvt 17:02-17:09, run as a separate process in parallel with the design phase (it reads only the S4j spaces; R1k d pass); instrument 17:23-17:36 (2 groups; R0g against S4b and S4f, 24 arrays each, difference 0); system 17:36-17:42; decide 17:42-17:44. No smoke run of the instrument and system phases (the S4g phases are unchanged). All hashes identical across phases; cells.json has one hash in design, instrument, system and decide.
- New cells (2): Mmaxk_r005 (remap, D 0.2 V, pd 4, INV_S, 1.68/8 um, 39.99 um2) and Umaxk_r010 (supply, D 0.3 V, pd 48, INV_Sn12, 31.55 um2). Reused: Mstar_r010, M_r010, Mstare_r020, Mstare_r030, Mstarf_r005, Mstarwg_r005, Mwowi_r005, Mwoir_r010, Bprimeg_r005, Bprimeg_r010, Bstarf_r030, Ustare_r010, Ustare_r030.

### Decisions (all checks pass: R1k a-d, R2k 0, R3k 9.6e-4, R0g, instrument checks, E5 C5, units, K1 on the new cells within 0.6 %)
- **K16a MAXLEVEL_SIGNOFF_SAFE:** Mmax at most 0.78 r* on every dataset and every (dataset, split).
- **K16b MAXLEVEL_ADVANTAGE_0.1_0.2_0.3:** A(Mmax)/A(Umax) 0.532 (0.1 LSB: M_r010 16.78 against Umaxk_r010 31.55 um2) and 0.548 (0.2 and 0.3 LSB: Mstare_r020 9.63 against Ustare_r010 17.56 um2); no Umax at 0.05 LSB. Mmax/M* 1.01 / 1.42 / 1.00 / 0.81; Umax/U* 1.80 at 0.1, 1.00 at 0.2 and 0.3 LSB (at 0.3 LSB Umax is the supply-node twin of U* with 2.57 x its energy; the 0.81 of Mmax/M* comes from the larger energy cap, not from the rule).
- **K17 HELDOUT_SIGNOFF_HOLDS:** 60 (dataset, split, target) rows, largest 1.041 r* (wine split 2, 0.3 LSB, Bstarf_r030) and 1.038 r* (iris split 2, 0.05 LSB, Mwowi_r005). 58 of 60 held-out selections equal the S4i own-workload cell; the two that differ are the two largest values.
- **K18 CLIPPED_LAW_HOLDS:** 155 (cell, dataset) pairs within 5.75 % with the clipping term (16.0 % without; three pairs outside 10 % without the term, all on digits: Mmaxk_r005 +16.0 % -> +0.3 %, S4b U_r010 +13.7 % -> +3.7 %, U_r030 +12.1 % -> +3.8 %). Only 14 pairs move by more than 1 %, all on digits; the term over-corrects some (Mstarf_r005 +1.0 % -> -5.7 %, Bprimeg_r005 +2.1 % -> -4.5 %).
- **K19 ADVANTAGE_NEEDS_BASELINE_CLIPPING:** with the baseline's clipping constraint removed (trim_U), A(M_wc)/A(U_wc) 1.051 (0.2 LSB) and 1.466 (0.3 LSB); trim_both 0.906 / 1.030; at 0.1 LSB 1.547 (the clipping constraint does not bind U there). The trimmed U_wc move to the supply node (10.44 / 7.47 um2), clip 27 % / 40 % of their top-level bounds at ff85_v198 before the remedy, and need 3092 / 3188 fJ against 1405 fJ with clipping kept; at 0.2 LSB the M_wc needs 0.46 x the energy of the trimmed U at 1.05 x its area.

### Audit (two independent reviews, each finding checked)
- No critical finding; both reproduced every number and decision.
- **The largest-per-level rule is workload-agnostic for the unclipped error only.** Mmax(0.05) and Mmax(0.1) sit near the 5 % clipping limit (P_clip,15 0.044 and 0.047); with the clipping term their top-level error is 2.64 / 2.42 r* (Mmaxk_r005, L6T / UINV) and 1.55 / 1.55 r* (M_r010) (checked with clip_q), so they exceed r* for a workload concentrated at the top level. Mmax(0.2/0.3) = Mstare_r020 stays at 0.89 / 0.73 r*, Umaxk_r010 at 0.92 / 0.94 r*, Ustare_r010 at 0.80 / 0.97 r*. K16a passes because the five workloads put at most a few per cent of their bounds at the top level. The 0.1 LSB value of K16b is therefore not workload-agnostic; 0.2/0.3 LSB are.
- **K16b at 0.2/0.3 LSB is the S4i pair** (known before the freeze); Umax there sits at the clipping limit (P_clip 0.0498), so it is a clipping-limited comparison at tt, as K19 shows over PVT.
- **K17 tests transfer in two cases only** (above); the splits share the task and the device pools.
- **K18 is carried by digits** and the clipping term agrees with the measured clipped excess within about a factor of 2 per cell (audit estimate from per_unit.npz minus unclipped.json: 0.97-1.71 x for UINV; not recomputed independently, consistent with the K18 residuals); it is validated for top-level clipping up to about 5 % at tt only.
- **K19's trimmed baseline is not realistic** (free remedy; supply node, which fails for a nonlinear PCM in S4j; 2.2 x energy), but it shows that the S4j area advantage at 0.2/0.3 LSB comes from the clipping (programmability) constraint, not from the error laws.
- Minor: R1k (a) and R2k are identities by construction (they guard the code path, not the model); R1k (b) and (d) compare areas, not full designs; the K16b energy clause cannot fail (cap = E'(Umax)); clip_q treats delta >= D as a full shift while E4 programs 0 (probability negligible); the design/decide hashes do not cover S4_/S4b_/S4c_cell_system.py or the S4i/S4j outputs (all older than the freeze).

### Post hoc (after the decisions; not part of the plan)
- `experiments/S4k_posthoc_maxclip.py` -> `results/S4k_posthoc_maxclip_20261129_1755`: clipping-aware workload-agnostic sign-off (max_l sqrt(e_l^2 + q_l), otherwise the K16 rules, tt). 0.05 LSB: no Uq; Mq 67.89 um2. 0.1 LSB: Uq = Umaxk_r010 (31.55 um2), Mq remap D 0.2 V pd 8 INV_Sn12 0.84/4 um 24.00 um2 (P_clip 0.009), ratio **0.761**. 0.2 and 0.3 LSB: Uq = Ustare_r010, Mq = Mstare_r020, ratio **0.548** (unchanged).
- `experiments/S4k_posthoc_trim_nl.py` -> `results/S4k_posthoc_trim_nl_20261129_1744`: K19 with the S4j nonlinear columns at every point (beta 0). V0_ref 1 and 0.6 V: trim_U 0.911 (0.2 LSB), 1.348 (0.3 LSB); trim_both 0.674 / 0.806; at 0.1 LSB 0.768 (the remap-only J4 pair; the clipping constraint does not bind). V0_ref 2 V: trim_U 0.964 / 1.355, trim_both 0.843 / 0.952. With clipping kept the S4j values (0.601) are reproduced. The trimmed baselines are input-remap cells at D 0.15 V clipping 24-30 % before the remedy.
- `experiments/S4k_figures.py` -> `figures/S4k_signoff_rules` (presentation only).

### Reading
- A workload-agnostic sign-off that counts clipping (post hoc) keeps the co-design at 0.55 of the baseline area at 0.2/0.3 LSB and 0.76 at 0.1 LSB, at tt; the frozen max-level rule (0.53 at 0.1 LSB) is not agnostic because it ignores clipping.
- Held-out forests of the same task: safe (largest 1.04 r*), mostly in sample.
- The per-level laws with the clipping term predict every equal-divider cell on every workload within 5.75 % at tt for top-level clipping up to about 5 %.
- The area advantage at 0.2/0.3 LSB, at tt and over PVT, is a programmability advantage: both baselines are limited by top-level clipping, and an ideal free clipping remedy for the baseline removes it (with a nonlinear PCM 0.91 / 1.35). The claim must be stated as "at equal programmability (top-level clipping <= 5 %)", and a real clipping remedy for the baseline, with its cost, is the open comparison.
