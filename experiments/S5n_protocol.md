# S5n protocol: the final selection rule at relaxed error targets (0.4 and 0.6 LSB)

Frozen before the smoke run. Plan: `experiments/S5n_config.json`; code: `experiments/S5n_relaxed.py`.

Inputs, read only:
- the final S5i run `results/S5i_20261211_0436` (rule, terms with the staleness, records, layouts, delay records, pools, exclusions) and everything it reuses;
- the S4q run `results/S4q_20261202_2158` (plan and model files) with the 15 space files of the S5m run `results/S5m_20261211_2201`, whose checks R1m-R3m passed (init refuses the run otherwise and stores the hashes of the space files);
- the S5l code (`S5l_final_arrays.quart`, `R_MAX`) and the S5l run `results/S5l_20261211_1619` (part B, for R6n).

## Why
- The selections of S5e-S5i use the error targets 0.2 and 0.3 LSB. S5j put the tolerable forest error (one year, s = 1, pooled over its 21 part B cells) at 0.28 LSB [0.08, 0.46] for a loss of 0.1 pp of forest accuracy and at 0.48 LSB [0.33, 0.60] for 0.25 pp. A designer who accepts 0.25 pp would select at a looser target.
- The cell comparison at the present targets, split by target (the code of this plan on the final S5i run; S5l reported the same pairs per scenario only): the median A(M)/A(U) over the distinct chosen pairs is 0.672 (C, 0.2 LSB), 0.798 (C, 0.3 LSB), 0.555 (G, 0.2 LSB) and 0.651 (G, 0.3 LSB). It rises from 0.2 to 0.3 LSB in both scenarios. Whether the co-design keeps an area advantage at looser targets cannot be read from these numbers.
- S5m extended the candidate spaces to 0.6 LSB x 1.1 x guard. This step makes the selections at 0.4 and 0.6 LSB with the final rule.
- What this step cannot show: that the cells chosen at a relaxed target keep the forest accuracy. In S5j the forest error of the final cells was 0.39-0.87 of their limit L (median 0.76). At 0.6 LSB (L = 0.66 for U, 0.6 for M) that is about 0.46-0.50 LSB, at the 0.48 LSB point estimate for 0.25 pp and within its interval. The accuracy of the relaxed cells is the next step (S5o, S5j part A on these cells, its criteria fixed before its run). A result of this step is used for a target only together with that check.

## Rule
- The rule of S5i without change: the S5f budget condition with the staleness term of S5i amendment 2 (r = 0.0025); the energy cap of the co-design (worst-case energy not above that of its baseline); the clipping sign-off with Monte Carlo (band U 0.05, M 0.04; cutoff U 0.08, M 0.06); the delay condition against the baseline (at most 8 delay rejections per search); new layouts with the S4s generator; the pool sign-off with follow-up rounds (2000 instances, drift factors 1, a(1 d), a(30 d), a(1 y), at most 6 follow-up rounds); the array choice of S5f (8-bit and 10-bit table).
- Exclusions (S5i): a row whose condition exceeded in the pools is excluded for its (scenario, error column, L); in a search with that scenario, column and L it fails the budget condition, whatever its budget values.
- Targets 0.4 and 0.6 LSB: L = 1.10 r* for U and r* for M, as before. The groups are those of S5f (12 per target: W14 linear and nonlinear, W15 linear, W15 sinh with V0 0.6/1/2 V and exponent offset -0.5/0/+0.5), both scenarios.
- The candidate rows are those of the S5m spaces; the S4q model files are unchanged.
- The energy cap and the delay condition refer to the baseline that the co-design replaces (S5e). The comparison is therefore at equal or better delay and energy. A smaller baseline at a looser target is also faster and cheaper, so the co-design must meet tighter delay and energy conditions there. Q1n is read with this in mind (secondary readings below).

## What is done
- **Records.** The records of the final S5i run (`sel/`) are copied into the run. The selection code works on the copy and adds to it; nothing of S5i is changed. Rows evaluated before keep their values (energies, range values, budget values with the S5i terms, data-line terms, Monte Carlo clipping records, layouts, delay records). The S5i pools are a pool source; the S5i range values are a range run.
- **Plans stored in the run.** `config_used.json` is the effective S5i plan of this process (read by the S5i independent check), `s5f_config_used.json` the effective S5f plan (targets, budgets, the space run), `s5n_config_used.json` this plan. `sel/config_used.json` is the copied S5f-era file and does not describe this run.
- **R1n first** (a dry round, no work possible): with the targets 0.2 and 0.3 LSB and the 42 exclusions of the S5i run, one pass of the selection code over every group requests no work, decides every group and gives the final S5i selections. This shows that the code of this process, the copied records and the S5m spaces reproduce S5i (the rows S5m added cannot pass at 0.2 or 0.3 LSB, since their 27 C error is above 0.33 x guard). It does not test what acts only at 0.4 and 0.6 LSB.
- **Selection** at 0.4 and 0.6 LSB, no exclusion at the start; then the pool sign-off and follow-up rounds of S5i.
- **Decisions of S5f** (`sel/decision.json`): the array choices of every group, dataset and table bound, with their Q1f-Q3f labels.
- **Part B** (as S5l part B): the distinct chosen pairs (scenario, group, U node, M node) of the array choices with the 8-bit table, with r_cell = A(M)/A(U) (layout areas) and the largest M/U ratio of the stored delay comparison; here per scenario and target, also over distinct cell pairs (U cell, M cell), since several groups choose the same cells. The same for the final S5i run at 0.2 and 0.3 LSB.
- **Slot readings** (no array choice): for every chosen M_{u,n}, A(M_{u,n})/A(U_u). Without the delay condition: per M slot with a chosen cell or a cell rejected for delay, the smallest layout area among them over A(U_u). Cells rejected for delay passed the energy cap, the clipping and the budget, so this is a lower bound of the area the rule would choose without the delay condition (the rule takes the first level by model area and, within it, the lowest energy); the energy cap is kept.
- **Mechanism** (reported): per chosen record, the budget value over L, the model clipping and its Monte Carlo records; per M search, the cells rejected for delay; search statuses per slot type (chosen, none, none within budget); the clipped share of instance-levels in the pools at the binding point; the rows ahead of each chosen or failed search by their first failing condition (energy cap, clipping, budget or exclusion, delay), from the output of R8n.
- **Smoke** (before the main run): the group W15 linear at 0.4 LSB in both scenarios (R1n on W15 linear at 0.2 LSB), with the smoke budgets below, through decide, R5n, R7n and R8n. It repeats the dev smoke (same group, budgets and inputs); its selections, statuses and exclusions are compared with those of the dev smoke (reported, not a gate).
- **Run time.** Segments of at most 60 minutes of selection budget (as S5f): a round started near the end of a segment stays within the 2-hour limit of a background process. The records are written atomically, and a segment resumes from them; a segment stopped by a restart of the machine resumes from them in the same way (a Monte Carlo job or simulation in progress is lost and done again with the same seed and inputs; a layout folder that such a stop leaves without its record in `cells.json` is removed before the next segment, since the generator gives the next layout the same name), and the Record lists such stops.

## Budgets
New work over the copied S5i records (the S5f counters are totals over the run folder; the values below are those totals):
- Main run: Monte Carlo cell-points 5735, energy rows 6116, delay cells 412, rows with exact budget values 2466. Each is the count in the copied S5i records (23, 20, 28, 66) plus 2 x 24 x the new work of the dev smoke (119, 127, 8, 50). The smoke is one of the 24 group-target pairs and lies at 0.4 LSB only; at 0.6 LSB more rows are candidates (candidate pools below), hence the factor 2. Monte Carlo records (per cell and condition) and delay records (per cell) are shared between groups, so the expected use is lower. All four are above the S5f values (223, 6020, 328, 1566).
- Smoke: Monte Carlo cell-points 260, energy rows 420, delay cells 48, rows with exact budget values 266 (the dev smoke used 142, 147, 36 and 116).
- If a budget would be exceeded, the pending groups stay undecided; decide reports them with their statuses.

## Checks
- **R1n.** As above: no work requested, every group decided, the same selections (keys, statuses, rejections) as the final S5i run.
- **R2n.** As R2i: every pool used, nominal switching points equal to the model's within 1e-6 V.
- **R3n.** As R3i: the evaluation function equals `cell_levels_2` (S4p) for every linear-read condition and `S4r_posthoc_sinh.levels` for every nonlinear-read condition at the input remap, within 1e-9 LSB, with the same clipping flags.
- **R4n.** The S5f gate of `sel/decision.json`. Of its parts, R1f-R3f are records copied from S5f and S5i (inherited, not checks of this run); R4f compares the budget bounds with the S4v values and covers only rows with stored S4v values, which the rows added by S5m do not have; R5f covers every new layout and delay record of this run (clean layouts, extraction within 1 nm, R2 within tolerance, every delay simulation settled).
- **R5n.** The S5i independent check (`experiments/S5i_independent/s5i_independent_check.py`, written without reading `S5i_poolsignoff.py`), unchanged, on this run (pools, budget values and decisions of every condition).
- **R6n.** The part B code of this plan, applied to the final S5i run, gives the S5l part B numbers per scenario (distinct pairs, pairs with r_cell <= 0.80, quartiles of r_cell and of the delay ratio; within 1e-12 relative).
- **R7n.** The S5a independent check on the first new U and the first new M cell of this run (decide writes them to `sel/s5a/pairs.json`).
- **R8n.** Independent check of the selections (`experiments/S5n_independent/s5n_selection_check.py`), written from the S5f protocol and check, S5i amendment 2 and this protocol, without reading `S5f_reselect.py`, `S5f_terms.py`, `S5i_poolsignoff.py` or `S5n_relaxed.py`: the terms with the staleness, the budget bounds, every search decision of the final selections (rows ahead failing, with their first failing condition and the exclusions of the run; chosen rows passing; rejections), the array choices and the S5f labels. Before the freeze it is run on the final S5i run, whose selections no such check has covered.

The labels are written only if R1n-R4n and R6n pass, every group is decided and the rounds end with no exceeding record. They stand only if R5n, R7n and R8n pass.

## Criteria (each scenario and relaxed target; the same numbers at 0.2 and 0.3 LSB from the final S5i run for comparison)
- **Q1n (primary, array choices with the 8-bit table).** ADVANTAGE_GROUPS_k/12: groups in which every dataset and table bound has a chosen co-design and every distinct chosen pair has r_cell <= 0.80. Groups without a co-design are split by cause (no baseline; every M slot of the chosen baseline none; at least one none within budget, which is the search limit of 8 delay rejections and is counted as undetermined, not as advantage). With m1 the median r_cell over the distinct chosen pairs and m2 over the distinct cell pairs:
  - HOLDS: k >= 9, m1 <= 0.80 and m2 <= 0.80;
  - LOST: no chosen pair, or m1 >= 1.00 and m2 >= 1.00;
  - REDUCED: otherwise.
  - 9 of 12 is three quarters of the groups. It was set with the present counts known (C 11 and 11, G 10 and 12 of 12); every group's value is reported, so other thresholds can be read off.
  - At the present targets (same code): C 0.2 LSB 11/12, m1 0.672, m2 0.629; C 0.3 LSB 11/12, 0.798, 0.771; G 0.2 LSB 10/12, 0.555, 0.428; G 0.3 LSB 12/12, 0.651, 0.628; all HOLDS.
- **Q1nT (secondary, without the array choice).** The median of A(M_{u,n})/A(U_u) over the distinct cell pairs of the chosen M slots: HOLDS <= 0.80, LOST >= 1.00, REDUCED otherwise.
- **Q1nD (secondary, without the delay condition; lower bound).** The same thresholds on the median of the slot reading without the delay condition, over its distinct cell pairs.
- **Reading of the classes**, fixed here:
  - Q1n HOLDS: the co-design keeps an area advantage at that target at equal or better delay and energy.
  - Q1n not HOLDS, Q1nT HOLDS: the cells keep the advantage; the array choice (table cost) removes it.
  - Q1n and Q1nT not HOLDS, Q1nD HOLDS: the advantage at that target is limited by the delay condition; a co-design that may be slower than the smaller baseline would still be smaller.
  - Q1nD not HOLDS: even without the delay condition the co-design is not clearly smaller at that target. The energy cap is kept in Q1nD; the rows ahead by first failing condition (R8n) show whether the cap, the clipping or the budget holds the co-design.
  - In every case the statement holds for a scenario and target only if its cells pass S5o, fixed here: S5j part A on the final conditions of this run (one year, s = 1, kappa 0 and 1, the S5j units, statistics and intervals); it passes if no slot has U and M shown different at +-0.5 pp (Q1j) and no condition is shown to add more than 0.25 pp to the loss of the ideal cell (Q2j with 0.25 pp in place of 0.1 pp). Open outcomes are reported with their counts; they do not fail the check.
- **Q2n.** As Q1i-Q3i on the conditions of this run: MODEL_HOLDS_AT_SELECTED_CELLS_k/K, SELECTED_CELLS_MEET_BUDGET_IN_POOLS_k/K (with rounds and exclusions), BUDGET_FORMULA_NOT_BELOW_LOOP_k/K.
- **Q3n.** The S5f labels (Q1f-Q3f) on the selections of this run, each scenario, table bound and dataset (k/24 over both targets) and per target (k/12); without the S5e comparison, which has no choices at these targets.
- **Reported:**
  - per scenario and target: quartiles of r_cell and of the delay ratio, pairs and distinct cell pairs with r_cell <= 0.80, the groups without advantage and why;
  - per group, the change of its median r_cell from 0.2 to 0.4 LSB and from 0.3 to 0.6 LSB;
  - search statuses per slot type; the mechanism listed above;
  - median layout areas of the chosen U and M per scenario and target;
  - new records (layouts, delay cells, energy rows, Monte Carlo cell-points, exact rows, data-line rows, pools) and the run time.

## Known before the freeze
- The S5i, S5j, S5l and S5m results, including the numbers above. S5m: R1m-R3m pass; 5902 rows that S4q pruned for error are kept at the relaxed limit (5458 of them feasible at all three temperatures: M 5111, U 347), 14172 are now pruned for clipping; the newly kept rows start at 3.45 um^2 model area for M and at 8.64 um^2 for U (the chosen S5i records at 0.3 LSB: model-area medians 25.3 um^2 for U and 13.3 um^2 for M, both scenarios pooled).
- The S5m design-phase probe (isothermal, model area, no Monte Carlo, delay, energy cap or budget): beyond about 0.3 LSB both families are held by the top-level clipping, and M/U stays at 0.51-0.53 from 0.3 to 0.6 LSB.
- In S5i the M searches rejected cells for delay 236 times (22 at 0.2 LSB, 214 at 0.3 LSB; 9 and 82 of them in searches that then chose a cell); M slots that ended none within budget: 1 at 0.2 LSB, 17 at 0.3 LSB. The chosen model areas fall from 0.2 to 0.3 LSB more for U (medians C 26.1 -> 19.1, G 42.7 -> 26.1 um^2) than for M (C 14.1 -> 13.3, G 19.8 -> 14.1 um^2). The chosen U records use a median 0.981 (0.2 LSB) and 0.960 (0.3 LSB) of their budget limit, the chosen M records 0.931 and 0.882.
- The slot readings of this plan on the final S5i run: median A(M)/A(U) over the chosen M slots 0.798 (C) and 0.644 (G) at 0.3 LSB, and 0.710 and 0.524 without the delay condition; at 0.2 LSB the delay condition changes neither median (C 0.672, G 0.555).
- R8n on the final S5i run (`--edl-sample 4 --no-mc`, before the freeze): passes. 254 searches (174 chosen, 62 none, 18 none within budget); all 3378 rows ahead proved failing; the 42 exclusions met; 62183 values compared, largest relative deviation 2.2e-16. With the exclusions dropped it fails in 36 places, without the staleness term in 47567 comparisons (no outcome changes). First failing condition of the rows ahead (the order of the protocol above): energy cap 2754 (all in M searches), clipping 180 (all on Monte Carlo records), budget 146, exclusion 42, delay 236, unbuildable 9, not evaluable 11. In M searches the energy cap, which refers to the baseline as the delay condition does, stops most smaller rows: at 0.3 LSB 1390 of 1582 rows ahead in C and 645 of 814 in G. 92 rows fail on a stored Monte Carlo record with an undecided budget and 15 on the budget with no Monte Carlo record: a stored record is used before the budget, a new one is requested only after it, as in the rule of S5f. Every row ahead fails a decided condition.
- In S5l, the four pairs above 0.80 have the baseline at the supply node; three of them take a co-design at the supply node, which needs no table.
- A design review of this plan (2026-12-12, before the freeze) asked for: the secondary readings and their meaning; the causes of a missing co-design; the reading over distinct cell pairs; the conditional use on S5o; a dry R1n (the first version set the Monte Carlo limit to the record count, 176, while the counter counts cell-points, 23); R7n and R8n; the stored effective plans; and corrections of the text. All were taken up.
- The candidate pools of the relaxed groups (masks only: feasibility, scenario error, clipping cutoff, family and node; scratch script on the S5m and the S4q spaces): with the S5m spaces 507 rows become feasible in each scenario (24 U, 483 M). Over the 12 groups and both nodes they add 103 candidates at 0.4 LSB in C (U 16, M 87) and none in G; at 0.6 LSB 1141 in C (U 46, M 1095) and 726 in G (U 24, M 702). The others fail the scenario error, which is the worst case over the program/read pairs and lies above the 27 C error that S4q pruned on (at 0.4 LSB 5979 of 6084 in C, all in G), or at 0.6 LSB also the clipping cutoff (C 3093, G 1719). No candidate of the S4q spaces is lost. At 0.4 LSB 3 new candidates in C lie below the smallest area of the S4q pool of their slot, at 0.6 LSB 4 in C and 12 in G.
- Dev runs in a scratch copy of the repository (2026-12-12, with the code of this plan; not kept):
  - Init of the full plan: R1n passes (48 selections equal to those of the final S5i run, no work requested, counters unchanged). A dry first round at 0.4 and 0.6 LSB leaves all 48 searches pending and requests 90 energy rows, 9 rows with exact budget values and 13 data-line rows, no Monte Carlo and no delay.
  - Smoke (W15 linear, 0.4 LSB): R1n passes. Selection and pool sign-off in 14 segments, 13.3 h of work (Monte Carlo 10.5 h, exact budget values 1.1 h, delay 0.7 h, energies 0.6 h, data-line terms 0.3 h); new work 119 Monte Carlo cell-points (1016 records, 10 cells), 127 energy rows, 7 layouts, 8 delay cells, 50 rows with exact budget values. A restart of the machine at about 10:36 stopped one segment in its third round; the next segment resumed from the records, with no layout folder left without its record. The smoke Monte Carlo budget was raised from 63 to 150 cell-points after the segment that ended at 11:37 and from 150 to 260 before the segment of 16:56; the first values were set before the Monte Carlo use was known. The smoke budgets above are the final ones.
  - Selections of the smoke: U 0.3|24|INV_Sn4 at both nodes in C; 0.3|32|INV_Sn4 (dac_remap) and 0.3|24|INV_Sn8 (supply) in G. The M slot dac_remap>supply ends none within budget in both scenarios, with 8 delay rejections each: D = 0.15 cells that pass the energy cap but are slower than the baseline and use more search energy in the transient (largest ratio per cell: settle_max 1.8-3.8, t_search 1.4-2.6, e_search 1.2-2.2); the smallest of them is larger than the baseline (A(M)/A(U) 1.08 in C, 1.21 in G). The other 3 M slots choose a cell in each scenario. The pool sign-off found 1 of 10 conditions exceeding (C, M dac_remap>dac_remap, e15); the follow-up round chose another cell, and none of the 10 conditions exceeded.
  - Labels of the smoke (they do not stand for a smoke; 1 group): Q1n advantage in 1 of 1 group in both scenarios, median r_cell 0.696 (C) and 0.635 (G); Q1nT 0.798 and 0.672; Q1nD 0.725 and 0.660; Q2n 44/44, 10/10 after 1 follow-up round, 6/11. R1n-R4n and R6n pass.
  - R5n passes. R8n passes (12 searches; 713 rows ahead, all proved failing: energy cap 655, clipping 35, exclusion 1, delay 22; 242183 values compared, largest relative deviation 2.2e-16; the Monte Carlo reruns are identical) after one correction that it found: the stored S5f plan (`s5f_config_used.json`) held the smoke budgets of the S5f code, not those that the S5i code applies at run time, and R8n compares the counters with the stored plan. The code now sets the smoke budgets in the S5f plan at import, so that the stored plan holds the effective budgets; the selection is unchanged, since the S5i code applied the same values at run time. R8n on a copy of the dev smoke with the corrected plan passes, with the same values as before apart from the budgets. R7n passes (pair U c40, M f028; 3 conditions, both drift ends; 846 values compared, none outside the tolerance).

## Not modelled
- As S5i. The comparison is at equal or better delay and energy (S5e); other conditions would give other M cells. The slot reading without the delay condition is a lower bound, not a decision.

## Record (after the freeze)

### Run
- Frozen at commit a6425be (protocol, plan, code and R8n); no amendment. R5n and R7n are the S5i and S5a independent checks, unchanged.
- Smoke `results/S5n_20261212_2052_smoke` (W15 linear at 0.4 LSB, both scenarios, the smoke budgets): 13 segments of 60 min from 2026-12-12 20:52 JST; decided at 2026-12-13 10:04; decide, R5n, R8n and R7n at 10:15.
  - Against the dev smoke (reported, not a gate): the output of decide is identical; selections, search statuses, rejected cells, exclusions and state are the same; the 20 confirmation pools are identical byte for byte, and so are the energy rows (147), the rows with exact budget values (116), the data-line rows (583), the Monte Carlo records (1192) and the layouts (35). Of the 36 delay records, 28 are identical and 8 (c40, f028-f034) differ in the last digits: largest relative difference of a deciding metric 1.2e-7, of final_dev_lo 3.1e-2 on a value of 7.4e-12 LSB. Magic's extraction writes the coupling capacitances in a different order on each run (the .ext files differ only in their time stamps, and the capacitances are the same as unordered node pairs), and ngspice then rounds the last digits differently.
  - R5n passes (1779 values, none differs). R8n passes (12 searches, 10 chosen, 2 none within budget; 713 rows ahead, all proved failing: energy cap 655, clipping 35, exclusion 1, delay 22; 242183 values, largest relative deviation 2.2e-16; Monte Carlo reruns t0 and grid25 identical). R7n passes (pair c40/f028; 846 values, none outside the tolerance).
  - Labels of the smoke (they do not stand for a smoke; gate pass False): Q1n REDUCED in C (median r_cell 0.696) and in G (0.635), since one group cannot reach 9 of 12; Q1nT HOLDS, 0.798 (C) and 0.672 (G); Q1nD HOLDS, 0.725 and 0.660.
  - The smoke folder is not kept. The machine was replaced after 10:17 on 2026-12-13, before the folder was committed; the scratch copy of the dev smoke and a main run started at 10:15 (`S5n_20261213_1015`) were lost with it. The values above were taken from the outputs of the smoke at 10:15-10:17.
- After the replacement (2026-12-13 19:10-19:25) the tools were installed again at the versions of the earlier runs: ngspice-42 (Ubuntu 24.04 package 42+ds-3build1), magic 8.3.105 and netgen 1.5.133 (as in this README), klayout 0.30.14 (pip); Python 3.13.18 with numpy 2.5.3 and scipy 1.18.1 (as in S5m), scikit-learn 1.9.1 and matplotlib 3.11.2. Checked against the committed S5i records:
  - the Monte Carlo of D0.15|k48|INV_Sn12|2.9098/1.0392 at ff85_v198, both branches, n = 1000 with the stored seeds: equal value for value;
  - the delay of f000 (U|dac_remap|0.2|40|INV_S|2.6563|0.9487), extracted and simulated again: largest relative difference of a deciding metric 8.9e-12, of final_dev_lo 2.5e-5 on a value of 1.7e-9 LSB; the .ext is the same, and its 41 capacitances are the same as unordered node pairs (the cause above).
  - A smoke started again at 19:13 was stopped at 19:16 after R1n (pass), for these checks, and its folder removed. The smoke was not repeated; the main run below started at 19:26.
- Main run `results/S5n_20261213_1926`, 2026-12-13 19:26 to 2026-12-15 20:50 JST (49.4 h), in 43 segments of 60 min of selection budget, two of them cut by restarts (below) (`stdout.log`, `run.log`, `run_info_advance_*.json`, `sel/run.log`, `sel/run_info_run_*.json`):
  - init at 19:26: R1n passes (48 selections equal to those of the final S5i run, no work requested, counters unchanged, the 42 exclusions of S5i; 10.7 s);
  - selection, round 0: decided on 2026-12-15 at 14:43 (43.3 h);
  - pool sign-off, round 0: 222 conditions and 97 pools, 57 of them built here (the last at 19:00); evaluated in 2897 s; 5 exceed;
  - round 1: the selection with 5 exclusions decided at 20:22 (energies of 10 rows, 10 Monte Carlo jobs, exact budget values in two batches of 5 rows, data-line terms of 4 rows, one layout, f088, and its delay); 8 pools built; 8 new conditions evaluated (100 s); 1 exceeds;
  - round 2: the selection with 6 exclusions decided at 20:50 with no new work; no pool to build and no new condition; none exceeds; status confirmed;
  - decisions at 20:51; R5n, R8n and R7n from 20:52.
  - The budget of a segment is checked between batches (as frozen), so a batch begun near its end runs on: 19 segments ran longer than 65 min, the longest 109 min. When a segment reaches its budget during the pools, the pools already handed to the two processes finish and are stored without a log line: 12 pools of round 0 (4 in each of the segments that ended at 15:12, 16:44 and 18:00 on 2026-12-15). Their files hold the nominal check and the time, and the next segment found them.
  - Two restarts of the machine, at about 10:09 and 13:56 on 2026-12-15, stopped the selection of a segment (in its 2nd and 13th batch); these two segments have no end line in `stdout.log`. The next segment resumed from the records: the Monte Carlo jobs in progress were run again with the same seeds and inputs; no layout folder was left without its record, no partial file was left, and the tool versions were unchanged.
  - Copies during the run: from 2026-12-14 12:12, every 20 minutes the processes of the segment were stopped (SIGSTOP) while the changed files were copied to storage outside the machine, and then continued (SIGCONT); 87 copies, each stop 0.4-10.3 s. A copy is the state that a stop of the machine at that moment leaves, which the run-time rule covers; the times in the logs include these stops.
- Layouts that cannot be built (recorded as not clean, and the search goes on, as in S5f):
  - f046 (M|supply|0.15|8|INV_Sn4|0.42|1): the routing fails in all 40 variants tried (signal nets with no path);
  - f060 (M|supply|0.15|8|INV_Sx12|0.84|4): 40 of 2592 variants tried; LVS matches in all of them, and the DRC fails only on the latch-up rules LU.2/LU.3 (diffusion to tap within 15 um) in the abutted arrays; device wpp/lpp 1.455/13.855 um, cell about 63.8 um^2.
- New records over the copied S5i records (totals of `sel/selections.json` minus the S5i counts):
  - 61 layouts (f028-f088), 59 of them clean; 60 delay cells (52 M, 8 U; one of them the S5a cell c40), all evaluable;
  - 454 energy rows; 2092 Monte Carlo clipping records at 250 cell-points (45 cells);
  - 464 rows with exact budget values; 524 rows with data-line terms;
  - use of the budgets (totals over the folder): Monte Carlo 273 of 5735 cell-points, energy 474 of 6116 rows, delay 88 of 412 cells, exact budget values 530 of 2466 rows. No budget was reached.
- Pools: 65 built in this run (57 in round 0, 8 in round 1; 2000 instances each; 353-1465 s each, median 427 s, the slowest at the -40 °C reads); 111 used in all, with those of S5i, S4q and S4r.
- `sel/edl.json` (147 MB) is stored compressed as `sel/edl.json.gz` (gzip), since it is above the file-size limit of the repository host; the README gives the command that restores it. SHA-256 of `sel/edl.json`: 07ef4f04e1894dfb565fb8459593d85b8f83bbc2bd4ad85ae85b96b3e709a7c1.

### Checks
- R1n passes (above).
- R2n passes: 111 pools, none failed.
- R3n passes: largest deviation 2.5e-10 LSB.
- R4n passes: R1f-R5f pass and the selection is decided. R1f-R3f are records copied from S5f and S5i; R4f covers the rows with stored S4v values only. R5f: 89 layouts, 87 clean (f046 and f060 unbuildable, as above), controls pass, extraction within 9.1e-13 nm, R2 within tolerance (largest 5.2e-5 LSB), every delay simulation settled, none not evaluable.
- R6n passes: the S5l part B numbers per scenario, largest relative deviation 0.
- R5n passes (`independent_check.json`, `independent_check_stdout.txt`):
  - 3 rounds, 230 distinct conditions (666 rows over the rounds), 2664 drift points, 111 pool files, 768 pool evaluations;
  - 35183 values that decide the result, none differs; the reported quantities agree;
  - 76 conditions with the sinh read at the supply node (844 drift points counted over the rounds), all reproduced under the check's own reading;
  - 36 anchors (stored S4q and S4r values, one year, 2000 instances): largest relative deviation 3.8e-14;
  - Q1i and Q3i count distinct conditions (S5i amendment 4); over the last round only they read 884/884 and 96/221.
- R8n passes (`independent_check_selection.json`, `independent_check_selection_stdout.txt`):
  - 282 searches (224 chosen, 43 none within budget, 15 none), all checked; 9226 rows ahead, all proved failing, none undecidable; the 224 chosen rows pass the budget;
  - the 6 exclusions are met in the pools;
  - 462518 values compared; largest relative deviation 8.6e-12 (a delay metric; 6.9e-16 or less for the budget values); the Monte Carlo reruns (t0, grid25) are identical; 24 data-line entries (2544 values) are identical.
- R7n passes (`sel/s5a/independent_check.json`): the first new U and M cells, f028 (U|dac_remap|0.3|10|INV_Sn2|1.3282|0.4743) and f030 (M|dac_remap|0.3|4|INV_Sn2|0.42|1), at tt27, ss27_m40_v162 and ff27_85_v198 and both drift ends: 846 values compared, none outside the tolerance (largest 0.16 of the tolerance, a settling time); 661 s. The check writes `independent_check.json` and its console output `independent_check_stdout.log` in place of the files copied from S5i (the S5f check of its first pair, kept in `results/S5i_20261211_0436/sel/s5a`) and appends to `independent_check.log`.

### Decisions
- Gate: R1n-R4n and R6n pass, every group is decided, and the rounds ended with no exceeding record, so the labels are written. R5n, R7n and R8n pass, so they stand. As fixed in the criteria, each holds for a scenario and target only together with S5o.
  - S5o (added 2026-12-16; `S5o_protocol.md`, run `results/S5o_20261215_2159`): PASS for C at 0.4 and 0.6 LSB and for G at 0.4 LSB; FAIL for G at 0.6 LSB (four conditions shown to add more than 0.25 pp). For G at 0.6 LSB the readings of Q1n, Q1nT and Q1nD and the per-target Q3n counts below therefore do not stand.
- Q1n, with Q1nT and Q1nD (`decision_s5n.json`):

| scenario, target | Q1n | groups with advantage | median r_cell, distinct pairs / distinct cell pairs | Q1nT | Q1nD |
|---|---|---|---|---|---|
| C, 0.4 LSB | HOLDS | 11/12 | 0.798 / 0.704 | HOLDS, 0.665 | HOLDS, 0.709 |
| C, 0.6 LSB | HOLDS | 12/12 | 0.705 / 0.697 | HOLDS, 0.697 | HOLDS, 0.701 |
| G, 0.4 LSB | HOLDS | 10/12 (1 undetermined) | 0.672 / 0.672 | HOLDS, 0.601 | HOLDS, 0.665 |
| G, 0.6 LSB | HOLDS | 11/12 | 0.643 / 0.658 | HOLDS, 0.647 | HOLDS, 0.658 |

  - For comparison (same code, final S5i run): C 0.2 LSB 11/12, 0.672 / 0.629; C 0.3 LSB 11/12, 0.798 / 0.771; G 0.2 LSB 10/12, 0.555 / 0.428; G 0.3 LSB 12/12, 0.651 / 0.628.
  - C at 0.4 LSB: m1 = 0.798 lies 0.002 below the bound of HOLDS. It is the r_cell of one cell pair, U INV_Sn4 k24 2.0576/0.7348 (27.06 um^2) and M INV_Sn4 k8 0.42/2 (21.59 um^2), at both nodes, which 10 of the 22 distinct pairs use; the same cell pair holds the median of S5i at C 0.3 LSB (10 of 21 pairs). m2 = 0.704.
  - Groups without advantage: C 0.4 LSB W14 nonlinear (r_cell 0.920 for dac_remap>dac_remap and 0.891 for supply>supply); G 0.4 LSB W14 linear (0.864, supply>dac_remap) and W14 nonlinear (undetermined: 3 of its 10 dataset and table cases have no co-design, because the M slot of their array choice ended at the search limit; its one chosen pair is at 0.797); G 0.6 LSB W14 nonlinear (0.810, supply>supply).
- Q2n: MODEL_HOLDS_AT_SELECTED_CELLS_920/920 (230 conditions, 4 drift points each); SELECTED_CELLS_MEET_BUDGET_IN_POOLS_221/221 after 2 follow-up rounds (6 exclusions); BUDGET_FORMULA_NOT_BELOW_LOOP_100/230.
  - Round 0: 222 conditions, 5 exceed. Round 1: 8 new conditions, 1 exceeds. Round 2: no new condition, none exceeds.
  - The 6 excluded rows are all U at the supply node (C 1, G 5). All bind at one year, at a pair read at ff, -40 °C, 1.62 V (programmed at 27 °C in C, at 85 °C in G). Their model values were 0.987-0.999 L, their pool values 1.0004-1.0225 L.
  - In the other 130 conditions the simulated total of the loop exceeds the formula by up to 1.3 % (more than 1 % in 2); loop / formula is 0.979-1.013 with the terms of this plan and with the replica term of a uniform drift.
- Q3n, the S5f labels on the selections of this run (`sel/decision.json`; without the S5e comparison). Over both targets (k/24): Q1f CO_DESIGN_EXISTS 24/24 and DELAY_SAFE 24/24, except G with one shared table for breast cancer, digits and synthetic (23/24, 23/23). Q2f CELL_ADVANTAGE 23/24 in C, 22/24 in G (21/24 for G, one shared table, breast cancer). Q3f (provisional, 8-bit table; the 10-bit table where it differs):

| scenario | table copies | dataset | 0.4 LSB | 0.6 LSB | both |
|---|---|---|---|---|---|
| C | one shared | iris, wine | 8/12 | 12/12 | 20/24 |
| C | one shared | breast cancer, digits, synthetic | 5/12 | 12/12 | 17/24 |
| C | one per feature column | all five | 8/12 | 12/12 | 20/24 |
| G | one shared | iris, wine | 8/12 | 10/12 | 18/24 |
| G | one shared | breast cancer | 10/12 (10-bit 11/12) | 11/12 | 21/24 (22/24) |
| G | one shared | digits | 10/12 | 12/12 | 22/24 |
| G | one shared | synthetic | 10/12 | 11/12 | 21/24 |
| G | one per feature column | all five | 8/12 | 10/12 | 18/24 |

### Reported
- **Part B per scenario and target** (array choices with the 8-bit table; r_cell and the largest M/U delay ratio of the stored comparison, as min / lower quartile / median / upper quartile / max):

| scenario, target | distinct pairs (r_cell <= 0.80) | r_cell | delay ratio | distinct cell pairs (r_cell <= 0.80) |
|---|---|---|---|---|
| C, 0.4 LSB | 22 (20) | 0.293 / 0.594 / 0.798 / 0.798 / 0.920 | 0.581 / 0.774 / 0.927 / 0.955 / 0.993 | 10 (8) |
| C, 0.6 LSB | 23 (23) | 0.523 / 0.594 / 0.705 / 0.787 / 0.798 | 0.535 / 0.774 / 0.893 / 0.960 / 0.993 | 9 (9) |
| G, 0.4 LSB | 20 (19) | 0.301 / 0.600 / 0.672 / 0.677 / 0.864 | 0.724 / 0.799 / 0.876 / 0.965 / 0.985 | 9 (8) |
| G, 0.6 LSB | 22 (21) | 0.372 / 0.587 / 0.643 / 0.672 / 0.810 | 0.670 / 0.784 / 0.843 / 0.900 / 0.994 | 10 (9) |

- **Change of the group median r_cell** (`paired_change`): from 0.2 to 0.4 LSB it rises in 19 of 24 groups (median change +0.123, range -0.372 to +0.429); from 0.3 to 0.6 LSB it rises in 6 of 24 (median -0.021, range -0.184 to +0.246). The largest rises are the W14 groups (C W14 nonlinear 0.480 -> 0.906 and G W14 nonlinear 0.368 -> 0.797 from 0.2 to 0.4 LSB; G W14 linear 0.546 -> 0.788 and G W14 nonlinear 0.553 -> 0.799 from 0.3 to 0.6 LSB).
- **Median layout areas of the chosen cells** (um^2; U / M): C 0.4 LSB 27.06 / 21.59, C 0.6 LSB 27.06 / 19.09, G 0.4 LSB 29.62 / 20.05, G 0.6 LSB 29.85 / 19.20; final S5i: C 0.2 LSB 34.05 / 22.88, C 0.3 LSB 27.06 / 21.59, G 0.2 LSB 54.78 / 30.37, G 0.3 LSB 34.05 / 22.88.
- **Search statuses per slot type** (both scenarios and targets, 282 searches): U dac_remap 48 chosen; U supply 45 chosen, 3 none; M dac_remap>dac_remap 46 chosen, 2 none within budget; M dac_remap>supply 40 none within budget, 8 none; M supply>dac_remap 45 chosen; M supply>supply 40 chosen, 1 none within budget, 4 none. A U slot with no cell leaves its two M slots unsearched (186 M searches).
- **Mechanism** (`decision_s5n.json`, `mechanism`; R8n):
  - budget value over L of the chosen records (as selected), median: C 0.658 (0.4 LSB), 0.629 (0.6 LSB); G 0.884, 0.674 (final S5i: C 0.954, 0.865; G 0.972, 0.958 at 0.2 and 0.3 LSB). Chosen records with Monte Carlo clipping records: C 32 of 55 and 36 of 60, G 19 of 50 and 31 of 59.
  - delay rejections in the M searches: C 117 and 103, G 110 and 88 (final S5i: C 22 and 108, G 0 and 106). Slot reading without the delay condition, median over the chosen M slots: C 0.710 and 0.705, G 0.648 and 0.643 (with it: 0.798, 0.705, 0.672, 0.643).
  - rows ahead by first failing condition (R8n, in the order of the check; in the order of the protocol 10 rows move from clipping to budget: clipping 613, budget 39):

| scenario, target, family | searches | rows ahead | energy cap | clipping (Monte Carlo) | budget | exclusion | delay | unbuildable | not evaluable |
|---|---|---|---|---|---|---|---|---|---|
| C, 0.4, U | 24 | 70 | 0 | 66 | 3 | 1 | 0 | 0 | 0 |
| C, 0.4, M | 46 | 2278 | 2063 | 86 | 10 | 0 | 116 | 3 | 0 |
| C, 0.6, U | 24 | 74 | 0 | 74 | 0 | 0 | 0 | 0 | 0 |
| C, 0.6, M | 48 | 2802 | 2633 | 60 | 2 | 0 | 103 | 3 | 1 |
| G, 0.4, U | 24 | 77 | 0 | 68 | 5 | 4 | 0 | 0 | 0 |
| G, 0.4, M | 44 | 1627 | 1441 | 63 | 9 | 0 | 110 | 3 | 1 |
| G, 0.6, U | 24 | 99 | 0 | 98 | 0 | 1 | 0 | 0 | 0 |
| G, 0.6, M | 48 | 2199 | 2001 | 108 | 0 | 0 | 88 | 2 | 0 |

  - At the relaxed targets the budget rarely stops a smaller row: the U searches are held by the Monte Carlo clipping, the M searches by the energy cap and then the delay comparison. No row fails on the model clipping cutoff.
  - clipped share of instance-levels in the pools at the binding point, median: C 0.0021 and 0.0023, G 0.0013 and 0.0020; largest 0.0038.
- **Slots changed by the pool sign-off** (round 0 against the final selections): 9 slots in 5 groups, all U slots at the supply node or M slots with such a U as baseline. U supply: 4 hold another cell (C W15 v0.6_b+0.5 0.4 LSB k48 -> k56; G W14 nonlinear 0.4 LSB k24 -> k28; G W15 v1_b+0 0.4 LSB k40 -> k48; G W15 v1_b+0.5 0.6 LSB k24 -> k32), 1 has none (G W15 v0.6_b+0 0.4 LSB: k224, then k256, excluded; no other row passes). M supply>dac_remap: 2 hold another cell after their baseline changed, 1 is no longer searched (the U slot above). M supply>supply: G W14 nonlinear 0.4 LSB had no cell in round 0 and holds M|supply|0.15|16|INV_Sn8|0.84|1 with the new baseline.
- **Pools against the model.** model / e_sys is 0.965-1.042 over the 920 points (median 1.006).
- **Margins of the final conditions.** B_sys / L of the 221 conditions of the last round: median 0.711, largest 0.999. 24 lie within 5 % of L and have bootstrap intervals; 15 of these reach above L (largest upper end 1.030). The decision is a point estimate, as frozen.
- **Terms.** The staleness part of e_rep' is 0.0072-0.0076 LSB at the binding points; e_rep' is 0.0205-0.0465 LSB. The binding point is one year in 204 of 230 conditions and a = 1 in 26.
- **Tails at the binding point** (share of instance-levels beyond 0.5 and 1 LSB, the larger of the two encodings): at 0.4 LSB median 0.123 and 0.005, largest 0.220 and 0.033; at 0.6 LSB median 0.203 and 0.024, largest 0.500 and 0.120.
- **Scope.** None of the numbers above shows that the relaxed cells keep the forest accuracy; that is S5o.
