# PCM_aCAM

Code, simulation records and results of my study of drift compensation in analog content-addressable memories (aCAMs) that use phase change memory (PCM) for tree-based inference.

An aCAM evaluates a decision tree by storing each split threshold as a conductance in a voltage divider of a cell, and threshold-verify programming absorbs each cell's transistor mismatch into that conductance. PCM conductance drifts with time. An aCAM has no digital output that could be rescaled, so a global drift compensation has to act on an analog node: the data-line (input) voltages, called *input remap* here, or the supply of the dividers, called *divider supply*. The study measures which mismatch each node re-exposes as the PCM drifts, formulates first-order laws for the resulting bound errors, tests them as a design-time predictor against transistor-level Monte Carlo simulations (SkyWater sky130 device models in ngspice), and evaluates random-forest accuracy at system level. All results are simulations.

## Layout

```
experiments/<stage>/<step>/   frozen plan, protocol, run, analysis and figure scripts of a step and its
                              independent check
results/<stage>/<step>/       one folder per run, never overwritten
logs/<stage>/<step>/          console logs of the main runs (E0.1-S4l) and of two independent-check reruns;
                              freeze records (SHA-256) of E2-E6
figures/<stage>/<step>/       figures of the step (PDF and PNG), made by its *_figures.py
src/pcm_acam/                 simulation library
third_party/                  sky130 device-model subsets for ngspice, layout views (LEF) and two
                              transistor netlists of sky130 standard cells, the layout view of a
                              published sky130 8-bit resistor DAC and the sky130A technology file
                              of magic (see THIRD_PARTY_NOTICES.md)
make_workspace.py             builds workspace/, the folder in which the scripts run
```

The index of each stage lists its steps with the question, the code, the results and the run of record:

| stage | steps | content |
|---|---|---|
| [1_mechanism](experiments/1_mechanism/) | E0.1-E6 | Mechanism, first-order laws and the published cell. Which mismatch each compensation node re-exposes, the laws that predict it, and what it costs a forest. |
| [2_codesign](experiments/2_codesign/) | P0-P0d, S1, S4-S4p | Co-design at one temperature. The laws as the cost model of a cell-level co-design, against uniformly upsized baselines, signed off over process, voltage and temperature with programming and read at the same point. |
| [3_temperature_and_layout](experiments/3_temperature_and_layout/) | S4q-S4x | Across temperatures and over the drift range; layouts. Programming and read at different temperatures, the whole drift range, the spread of the PCM activation energy, and the cell layouts. |
| [4_post_layout](experiments/4_post_layout/) | S5a-S6j | After layout: final cells, accuracy and array. Extracted cells, the final selections with delay, energy, leakage and compensation error in the rule, their forest accuracy, and the array around them. |

**Running the code.** `python make_workspace.py` links the files of all steps into `workspace/` (no second copy on the disk where the file system has hard links); run every command in that folder. The scripts, plans and records, and the rest of this README, name a file by its path there, for example `results/S5r_20261217_0952` for `results/4_post_layout/S5r_row_leakage/S5r_20261217_0952`.

| module (`src/pcm_acam/`) | content |
|---|---|
| `pcm_model.py` | PCM programming noise, drift and read noise: NumPy transcription of the PCM model of AIHWKit |
| `trees.py` | datasets, random forests, conversion of root-to-leaf paths into CAM rows, quantization |
| `acam.py` | threshold mapping, device states, replica tracking, matching and voting |
| `cell.py` | behavioral 6T2M bound equation (Li et al. 2020, Eq. 1) with transistor mismatch, threshold or conductance verification, compensation nodes |
| `io_utils.py` | run folders, logging, hashes |
| `sky130_models.py` | builds the model subsets in `third_party/` (per-instance mismatch parameters) |
| `spice_iv.py` | ngspice runner, binary raw-file reader, I-V sweeps, full-branch DC sweeps |
| `branch_post.py` | bounds of a branch from its I-V curves, input maps, error summaries |
| `law_predict.py` | first-order laws as a predictor (sensitivities from ±1σ single-device sweeps) |
| `pcm_iv.py` | sinh-type PCM read characteristic, supply rules, extended supply-node predictor |
| `inverter.py` | upper-bound branch: inverter transfer curve, trip point, sensitivities |
| `ml_transient.py` | match-line transient: row netlists, crossing times, bisection |
| `row_model.py` | row-level match-line model: Monte Carlo pools of the branch types, per-instance leakage, row decisions and votes |
| `sky130_layout/` | S4s cell layouts: design rules and device blocks (`geom.py`), floorplan and assembly (`cell.py`), router (`router.py`), magic and netgen runs (`magic_io.py`), checks of a layout (`verify.py`) and of the layers magic generates (`derived.py`), variant search (`search.py`), plots (`plot.py`), the magic technology file (`tech.py`) |

## Experiments

Plans and scripts are in `experiments/`, runs in `results/`. A run of record with two entries is a two-phase run (first phase, then the phase that uses it).

| step | question | plan | main script | runs of record | independent check |
|---|---|---|---|---|---|
| E0.1 | Behavioral: can PCM hold the thresholds of an aCAM, does drift break it, and do replica tracking or ratio thresholds rescue it? | `E0_1_config.json` | `E0_1_acam_magnitude.py` | `E0_1_20261012_1652` | `E0_1_independent_check_20261012_1708`, `E0_1_compare_independent_20261012_1717` |
| E0.2 | Behavioral: does global compensation re-expose the transistor mismatch absorbed by threshold verification, and at which node? | `E0_2_config.json` | `E0_2_mismatch_coupling.py` | `E0_2_20261013_1325` | `E0_2_independent_check_20261013_1338`, `E0_2_compare_independent_20261013_1341` |
| E1 | Transistor level, lower-bound branch with the PDK mismatch model: operating region of the divider transistor and the error of each node | `E1_config.json` | `E1_spice_bound.py` | `E1_20261014_0156` | `E1_independent_check_20261014_0206`, `E1_compare_independent_20261014_0224` |
| E2 | Prospective test of the first-order laws as a design-time predictor in 14 conditions not used to formulate them (geometries, ss/ff corners, −40/85 °C); before it, a calibration of the predictor on the E1 design points | `E2_config.json`, `E2cal_E1_config.json` | `E2_law_validation.py` | `E2_predict_20261014_0315` + `E2_20261014_0316`; calibration `E2cal_E1_predict_20261014_0303` + `E2cal_E1_20261014_0303` | `E2_independent_check_20261014_0335` |
| E3a | PCM read nonlinearity (sinh-type characteristic) at the two nodes, with a linear or a replica-feedback supply rule | `E3a_config.json` | `E3a_pcm_nonlinearity.py` | `E3a_predict_20261014_0442` + `E3a_20261014_0442` | `E3a_independent_check_20261014_0458` |
| E3b | Upper-bound branch (divider, inverter, pull-down) | `E3b_config.json` | `E3b_upper_branch.py` | `E3b_predict_20261014_0532` + `E3b_20261014_0532` | `E3b_independent_check_20261014_1441` |
| E3c | Transient match-line sensing and crosstalk from the other matched cells of a row (nominal devices) | `E3c_config.json` | `E3c_ml_transient.py` | `E3c_predict_20261014_1543` + `E3c_20261014_1549` | `E3c_independent_check_20261014_1628` |
| E4 | System level: random-forest accuracy with transistor-level bound errors, PCM noise and match-line crosstalk at both nodes; the 6T2M cell as published versus a lower-bound branch with a two-inverter gain stage | `E4_config.json` | `E4_forest_system.py` | `E4_spice_20261017_0602` + `E4_20261017_0618` | `E4_independent_check_20261017_0741` |
| E4.1 | Full-row transient check of the E4 row model for the gain-stage cell set (check V1 of E4 repeated for rows of gain-stage lower bounds and one-inverter upper bounds) | `E4_1_config.json` | `E4_1_gainstage_rows.py` | `E4_1_20261113_1612` | `E4_1_independent_check_20261113_1643` |
| E5 | Reliability metrics of the E4 bound errors (shares beyond 1 LSB, tail quantiles, programming failures, time until an error budget is exceeded) and the error and resolution required of the compensation itself (replica count, gain error, converter bits); no new SPICE | `E5_config.json` | `E5_reliability_cost.py` | `E5_20261024_0210` | `E5_independent_check_20261024_0328` |
| E6 | Circuit cost of the two nodes with nominal devices: settling time after a data-line step, static search power and energy, data-line and match-line energy, area and update counts | `E6_config.json` | `E6_cost.py` | `E6_20261024_1032` | `E6_independent_check_20261024_0936` |

Most steps also have analysis and figure scripts (`E*_analysis.py`, `E*_figures.py`) that take a run folder; E0.1, E0.2 and E3c have no analysis script. E5 and E6 have table scripts (`E5_tables.py`, `E6_tables.py`) and post-hoc diagnostics that were not part of their plans (`E5_posthoc_failures.py`, `E6_posthoc_settling.py`). Three further post-hoc analyses of the stored records are not part of any plan: `E5_posthoc_budget.py` (time to an rms budget as a function of the budget, from the E5 curves), `E2_posthoc_bootstrap.py` (bootstrap intervals of the Monte Carlo rms errors of E1, the E2 calibration, E2, E3a and E3b, and the spread of the pull-down offsets between the draws) and `E4_posthoc_datasets.py` (node difference of E4 for each dataset). Each first reproduces the stored values it starts from (check R1) and stops if it cannot.

### Outcomes

Classes and gates are those of the frozen plans; the full records are in each run's `decision.json`. E5 and E6 report quantities without decision rules; their records are the run tables and `checks.json`. LSB is one 4-bit threshold step (1/15 of the normalized input range); pp is percentage points. For E1-E3b, errors are rms over 300 Monte Carlo instances and the 16 thresholds, one year after programming.

| step | outcome |
|---|---|
| E0.1 | GO. Random forests (16 trees, depth 6, 4-bit thresholds; five datasets, 3 splits × 5 device seeds) lose 18.4 pp of accuracy on average one day after programming without drift tracking, and 0.42 pp after 30 days with tracking by 64 replica cells, relative to an ideal 4-bit CAM. |
| E0.2 | NO_GO. With 20 mV threshold and 2 % current-factor mismatch and threshold verification, compensation by the DAC gain costs 0.70 pp more than ideal compensation after one year, below the 1.0 pp gate (supply node, for reference: 0.40 pp). |
| E1 | Design dependent. The supply node cancels the divider mismatch (below 1e-7 LSB) and exposes the pull-down offset (0.52-0.54 LSB). The input remap exposes the divider mismatch (0.72, 0.33, 0.10 and 0.03 LSB alone for divider lengths of 0.15, 1, 4 and 8 µm) and, for the long dividers, also part of the pull-down offset (0.06 and 0.15 LSB at 4 and 8 µm); with both mismatched it gives 0.73, 0.32, 0.12 and 0.15 LSB. Largest gap between the nodes 0.42 LSB. |
| E2 | 28/28 frozen predictions within max(15 %, 0.02 LSB) of the Monte Carlo result, largest deviation −12.4 %; predicted better node correct in all 12 clear cases (and in the 2 close ones); mismatch decomposition 42/42. |
| E3a | The input remap is immune to the read nonlinearity (largest change 9.3e-5 LSB). The extended supply law held in 173/173 usable cases (3 excluded by the frozen validity rule; largest deviation −14.8 %) and predicted the better node in 79/79 clear cases. Where the supply node is better with a linear PCM (short divider), the linear supply rule loses this advantage at chord-conductance ratios G(0.4 V)/G(0.2 V) of 1.005-1.06; with replica feedback the supply node keeps it over the whole tested range if the nonlinearity is the same at all conductance levels, and loses it at ratios between 1.06 and 1.54 if the nonlinearity scales with the level. |
| E3b | 10/10 predictions within tolerance (largest +7.7 %), better node 4/4, decomposition 15/15. The inverter divides the pull-down offset by its gain (16-23), so the switching point of the upper branch is set by the inverter itself. |
| E3c | For an isolated cell, transient sensing reproduces the quasi-static bound (48/48 within 0.02 LSB). The crosstalk law held in 98/100 cases; the supply node gave the smaller crosstalk shift in 28/28 cases (9-36 % of that with the input remap). |
| E4 | H2 holds: in the 6T2M cell as published, the one-year accuracy loss with the supply node is 2.20 and 1.21 pp lower than with the input remap (short and long divider). H3 holds: crosstalk costs 4.12 and 3.15 pp at t0. H1 does not hold: with a gain stage, the node with the smaller predicted cell error wins for the short divider (+0.74 pp, 95 % CI [+0.51, +0.98]), but the difference for the long divider is not resolved (−0.06 pp [−0.21, +0.08]). |
| E4.1 | PASS. For 48 rows of gain-stage cells (breast_cancer, 30 features; P1 and P3 at t0 and one year after programming with each node), the row model predicted the full-row transient crossing time within \|ln(t_sim / t_pred)\| <= 0.018 (gate: 0.05 in at least 90 % of the cases), and no row decision differed. In 44 of the 48 rows the leakage came mainly from the upper bounds (one inverter), in 4 from the gain-stage lower bounds. |
| E5 | Without PCM noise, one year after programming, the input remap leaves 15.3 % of the lower bounds of the short divider more than 1 LSB off and the supply node 6.4 % of those of the long divider, against 1.5 % and 0.2 % from clipping alone. With the PCM noise model, an rms error budget of 1.5 LSB is exceeded for the short divider after 23 days (input remap), 90 days (supply node) and 240 days (ideal scaling). 256 replica cells and an 8-bit supply converter each add less than 0.1 LSB rms. |
| E6 | After one year, the upper-bound branch of the 6T2M cell settles within 0.01 LSB in up to 141 ns (input remap) or 126 ns (supply node), against up to 77 ns at t0 and a sense time of 331 ns for 16 cells; the gain-stage lower branch needs 271-310 ns at any time. In the 6T2M cell the supply node needs 1.86-2.05 times the static search energy of the input remap after one year. The input remap rewrites a table of 2^8 entries of 10 or 9 bits per cell type (6T2M or gain stage) at each of the 61-64 updates of the first year; the supply node changes two 8-bit supply codes. |

## Co-design experiments (P0-S1)

The co-design and sign-off experiments use the E-series laws as a cost model. Each has a plan (`experiments/<step>_config.json`), a written protocol in the repository (`experiments/<step>_protocol.md`; a "Record" section with the run, corrections, decisions, audit findings and post hoc analyses was appended after each run, nothing above it was changed) and a main script; the hashes of plan, protocol and code are recorded in the `run_info*.json` of every phase. Post hoc scripts (`*_posthoc_*.py`) and design-model explorations (`*_explore_*.py`) are not part of any plan.

| step | question | main script | run of record |
|---|---|---|---|
| P0, P0b-P0d | co-design probe, robustness, strong baselines, bias of the laws (guards) | `P0_codesign_probe.py`, `P0b_codesign_robustness.py`, `P0c_strong_baselines.py`, `P0d_predictor_bias.py` | `P0_20261125_0024`, `P0b_20261125_1614`, `P0c_20261125_0046`, `P0d_20261125_0116` |
| S4-S4c | cell-level co-design with the full cost model (inverter energy, programmability, shared-data-line offset) and forest systems | `S4_cell_system.py`, `S4b_cell_system.py`, `S4c_cell_system.py` | `S4_20261125_2338`, `S4b_20261126_1430`, `S4c_20261126_1703` |
| S4d, S4e | comparison with programmable uniform-upsizing baselines, system confirmation | `S4d_cell_system.py`, `S4e_cell_system.py` | `S4d_20261126_1844`, `S4e_20261126_2055` |
| S4f, S4g | attribution, recalibrated proxy, occupancy-weighted sign-off, D range | `S4f_cell_system.py`, `S4g_cell_system.py` | `S4f_20261126_2308`, `S4g_20261127_0130` |
| S4h, S4j | sign-off over 9 and 25 PVT points, PCM nonlinearity | `S4h_pvt_pcm.py`, `S4j_pvt_extended.py` | `S4h_20261128_1154`, `S4j_20261129_1033` |
| S4i, S4k | workload sign-off, largest-level and held-out sign-off, clipped law, baseline clipping trim | `S4i_workload.py`, `S4k_signoff.py` | `S4i_20261128_1426`, `S4k_20261129_1702` |
| S4l, S4m | window shift; level 15 not programmed | `S4l_window.py`, `S4m_level15.py` | `S4l_20261129_1833`, `S4m_20261130_0437` |
| S4mc | completion of the S4m checks: exhaustive minimality over the 25 points, top-level ordering, Monte Carlo of the level-14 clipping at the deciding points; post hoc selection with the measured clipping | `S4mc_check.py`, `S4mc_posthoc_measured_clip.py` | `S4mc_20261201_0019` |
| S4md | Monte Carlo sign-off of the level-14 clipping near the limit (0.2 and 0.3 LSB, 25 points) with the selections repeated; post hoc model bias, reversed near-limit decisions and interval rules | `S4md_mc_signoff.py`, `S4md_posthoc.py` | `S4md_20261201_2330` |
| S4me | the same sign-off for the 25-point selections with all 16 levels programmed (level-15 clipping, linear and nonlinear reads); post hoc model bias at level 15, reversed near-limit decisions and interval rules | `S4me_mc_signoff.py`, `S4me_posthoc.py` | `S4me_20261202_0214` |
| S4n | forest-system confirmation of the S4md and S4me selections at tt and at their worst error and clipping points (2000-instance device pools per PVT point, encoding without level 15, uniform drift and PCM noise) | `S4n_system_pvt.py` | `S4n_20261202_1624` |
| S4o | superset comparison: the co-design rules applied to the co-design rows plus every baseline cell, 36 groups (both encodings, linear and nonlinear reads, 0.1-0.3 LSB) over 25 points with the Monte Carlo clipping sign-off | `S4o_superset.py` | `S4o_20261202_1744` |
| S4p | non-isothermal sign-off of the S4n cells (programmed at 27 °C, read at -40 °C and 85 °C, tracked and untracked references) and the aging sensitivity; reported items computed after the run by `S4p_posthoc.py` (`posthoc.json`) | `S4p_nonisothermal.py` | `S4p_20261202_1738` |
| S4q | co-design and sign-off with programming and read at different temperatures: two-point re-exposure laws (verify at one point, read at another; checked against S4p and on device pools), worst-case selections over 45 points (5 corners, -40/27/85 °C, 1.62/1.8/1.98 V) with isothermal, 27 °C-programmed and any-temperature sign-off and the Monte Carlo clipping sign-off; the Monte Carlo budget was raised after the search reached it (the state at the frozen budget is kept as `selections_budget80.json` and `decision_budget80.json`); items computed after the run by `S4q_posthoc.py` (`posthoc.json`) | `S4q_noniso.py`, `S4q_law.py` | `S4q_20261202_2158` |
| S4r | device-pool confirmation of the S4q cells selected only for the nonlinear reads (all at the input remap; linear-PCM pools, which match the nonlinear reads exactly only when programming and read share a temperature, see the Record) at the temperature pair of their largest model error, with pre-registered follow-up selections where a baseline or co-design role exceeds its limit; the system-checked advantage in C and G and the decision on the one failing group; after the run, the follow-up selection had that group's baseline exceeded its limit (`S4r_posthoc_whatif.py`, `posthoc_whatif/`) and the cells evaluated with the PCM read of their own groups (`S4r_posthoc_sinh.py`, `posthoc_sinh/`); how the area ratios of the selected cells of S4md, S4me, S4q and S4r change with the layout beyond the transistor footprint: a common area per cell, device spacing by the sky130 rules, shared diffusion, both together and a wiring floor (`S4r_posthoc_area.py`, `posthoc_area/`) | `S4r_nlconfirm.py` (with `S4q_noniso.py`) | `S4r_20261204_1636` |
| S4q, post hoc | what limits the S4q selections, and how the failing group (C, W14, nonlinear read, 0.2 LSB) responds to the comparison rules and to the model accuracy (`posthoc_failure.json` in the S4q run); which limit sizes the selected cells under each sign-off (`posthoc_binding.json`); a design-model exploration of a finer co-design divider grid for that group with a device-pool check of its smallest cell (`NOTE_post_hoc.txt` in its folder); not part of any plan | `S4q_posthoc_failure.py`, `S4q_posthoc_binding.py`; `S4q_explore_grid.py`, `S4q_explore_energy.py`, `S4q_explore_select.py`, `S4q_explore_confirm.py` | `S4q_20261202_2158`, `S4q_grid_20261204_1555` |
| S4s | sky130 layouts of the 56 distinct U and M cells of the S4r area groups, drawn by one generator for both (the PCM devices are not drawn) and kept only if they pass magic's DRC in two mirrored arrays, a check of the layers magic generates (NPC, implants, LVTN, contact cuts) and netgen LVS; the layout area ratios against 0.80, with tap columns (S1) and with the hierarchical GDS also checked (S2); the post hoc checks of the first amended run that led to amendment 2; amendments 2 and 3 and the reviews that led to them are in the Record (`S4s_posthoc_checks.py`, `posthoc_checks/` in `S4s_20261205_2250`); after the review of amendment 3, a test of each of the 50 rules of the generated-layer check at its value and with a planted error (`S4s_rule_test.py`, `S4s_rule_test_20261206_0215`) and a post hoc check that every LVS pin is paired with the pin of the same name and every drawn contact area holds a cut (`S4s_posthoc_pins_cuts.py`, `posthoc_pins_cuts/` in `S4s_20261206_0117`) | `S4s_layout.py` | `S4s_20261206_0117` |
| S4t | the S4q temperature sign-off with the device-to-device spread of the PCM activation energy as an error that no reference tracks (sigma_Ea 0-15 meV; e' = sqrt(e^2 + T^2) on the stored S4q errors); the S4q selections of C and G repeated with the S4q rules; the largest spread at which every group still has a baseline and a co-design cell, the area ratios up to it, and the result at the literature spread of 15 meV ; after the run, the spread each design tolerates at no more than the baseline's area and energy (`S4t_posthoc_isoarea.py`, `posthoc_isoarea.json`) | `S4t_pcm_temperature.py` | `S4t_20261207_0611` |
| S4u | (A) the S4q final cells evaluated with the S4q two-point model without drift (a = 1) and after 1 day, 30 days and 1 year of drift: the share of the cross-temperature error that the PCM drift compensation causes; (B) over all candidate rows, the PCM activation-energy spread tolerated by the best co-design row and the best baseline row within the baseline-of-record's area and energy, with the S4q clipping rule | `S4u_drift_tolerance.py` | `S4u_20261207_1911` |
| S4v | the cross-temperature sign-off over the whole drift range, from programming (a = 1) to one year (a(1y)), on a grid of drift factors at all corners, supplies and temperature pairs: (A) the S4q, S4t and S4u cells checked over the range; (B) the S4q selections of C and G repeated with the range condition; after the run, the S4r follow-up cells of G W14 nonlinear 0.2 LSB over the range (`S4v_posthoc_s4r_followup.py`) | `S4v_drift_range.py` | `S4v_20261208_1431` |
| S4w | the S4t selections (PCM activation-energy spread 0-15 meV) repeated with the S4v range condition; after the run, the S4u lower bounds of the pending groups over the range (`S4w_posthoc_s4u_bounds.py`) | `S4w_pcm_range.py` | `S4w_20261208_1921` |
| S4x | layouts of the five cells that the S4v selections add, with the S4s generator, search and checks unchanged, and the layout ratios of the C and G groups under the S4v selections | `S4x_layout_new_cells.py` | `S4x_20261208_1920` |
| S5a | post-layout settling, search time, energy per search, match-line load and leakage weight of the final cells (extracted layouts, three corners and temperatures, both drift ends) | `S5a_postlayout_ppa.py`, `S5_pex.py` | `S5a_20261209_0021` |
| S5b | first-order settling model (DC operating point and small-signal poles) against S5a | `S5b_delay_model.py` | `S5b_20261209_0300` |
| S5c | array-level area ratio with the periphery that does not scale with the cell | `S5c_array.py` | `S5c_20261209_0025` |
| S5d | Monte Carlo of the extracted cells of one group against the error model, and the match-line decision at the DC bound | `S5d_mc.py` | `S5d_20261209_0145` |
| S5e | the C and G selections at 0.2 and 0.3 LSB repeated with the post-layout delay and the array periphery in the rule: baselines and co-designs per node (input remap, supply), co-designs no slower and no costlier per search than their baseline at the S5a conditions, new cells laid out with the S4s generator and extracted as in S5a, and the cheapest array per dataset and table bound; amendments 1-3 are in the Record; after the run, the array choice with an area charged to the supply node's adjustable supplies (`S5e_posthoc_supply_periphery.py`, `posthoc_supply_periphery.json`), and the chosen cells against the S1 compensation budget (`S5e_posthoc_compensation_budget.py`, `posthoc_compensation_budget.json`) | `S5e_reselect.py` | `S5e_20261209_1410` (smoke: `S5e_20261209_1306_smoke`) |
| S5f | the S5e selections repeated with the S1 compensation budget in the sign-off: at every drift factor of the S4v grid and every error pair, (e/g)^2 + e_rep^2 + e_DL^2 + e_SL^2 <= L^2 with the S1 reference setting (replica term from the S1 Monte Carlo at every grid time), new cells laid out and evaluated as in S5e, and the provisional array choice with an 8-bit table (10-bit alongside); after the run, the consistency with S5e and its post hoc (`S5f_posthoc_consistency.py`, `posthoc_consistency.json`) and the binding term of every chosen cell (`S5f_report_terms.py`, `binding_terms.json`) | `S5f_reselect.py`, `S5f_terms.py` | `S5f_20261210_1835` (smoke: `S5f_20261210_1724_smoke`) |
| S5g | intervals for the periphery that differs between the two compensation nodes: the rewritable table as two simulated standard-cell netlists (latches without buffers; flip-flops with clock gates and buffers at density 0.5), a multiplexer ROM for the fixed map of the supply node, and two supply-line DACs scaled from the outline of a published 8-bit ladder DAC layout; mutation controls of the simulation (`S5g_mutation_controls.py`) | `S5g_periphery.py` | `S5g_20261211_0031` (smoke: `S5g_20261211_0031_smoke`) |
| S5h | the S5f array decisions over the S5g box: per group, dataset and table bound, whether r_eff <= 0.80 holds at every point (robust) or at some point (possible), by linear programs with a grid check | `S5h_robust.py` | `S5h_20261211_0037` (smoke: `S5h_20261211_0037_smoke`) |
| S5i | the S5f selections with the staleness of the compensation between updates in the budget (update threshold r = 0.0025, amendment 2), and every chosen record signed off in device pools of 2000 instances at its binding pair and at a = 1, 1 day, 30 days and 1 year (linear and sinh reads, both nodes), with exclusion and repeated selection until no chosen record exceeds; the compensation loop simulated on the same pools (64 arrays, quantized DACs) against the budget formula; amendments 1-4 are in the Record | `S5i_poolsignoff.py` | `S5i_20261211_0436` (smoke: `S5i_20261211_0430_smoke`; earlier smoke runs `S5i_20261211_0212_smoke`, `S5i_20261211_0246_smoke`) |
| S5j | forests on the final cells of S5i at their binding pairs (50 forests of 16 trees, 300 units of forest and device draw): accuracy of baseline and co-design cells against each other and against an ideal cell, at uniform drift and at the AIHWKit PCM statistics scaled by s (0.25-1), with an activation-energy spread of 5 and 15 meV between the two temperatures of the pair; the cell error scaled by kappa (0-4), its parts (level mean, rest, shuffled, Gaussian), a Gaussian error on the ideal cell, and the tolerable error for an added loss of 0.1, 0.25 and 0.5 pp; amendments 1-2 are in the Record | `S5j_system.py` | `S5j_20261211_1528` (smoke: `S5j_20261211_0515_smoke`) |
| S5k | what the final cells of S5i tolerate, without a new selection: (A) the update threshold of the compensation (r = 0.0025-0.02, centred and one-sided staleness, model and pools); (B) the device-to-device spread of the PCM activation energy held in the cell budget as in S4t; (C) a temperature factor common to all PCM devices, evaluated on the device pools of the binding pair at drift factor a f (factor grid 0.5-2, a projected-device coefficient of -0.3 %/K and Arrhenius with 0.2 eV), with line-voltage limits | `S5k_sensitivity.py` | `S5k_20261211_1504` (smoke: `S5k_20261211_0650_smoke`) |
| S5l | the S5h array decisions repeated on the final selections of S5i (S5h functions unchanged; S5h-format output in `arrays/`, checked with the S5h independent check), the class changes against S5h, and the cell-level numbers of the final chosen pairs (layout area ratio and post-layout delay ratio) against S5f | `S5l_final_arrays.py` | `S5l_20261211_1619` (smoke: `S5l_20261211_1618_smoke`) |
| S5m | the S4q candidate spaces extended to relaxed error targets: the S4q space job run unchanged at the 11 pruned combos with the prune limit at 0.6 LSB instead of 0.3 LSB (the rows S4q pruned for error evaluated at -40 C, 85 C and as pairs); no selection | `S5m_space.py` | `S5m_20261211_2201` (smoke: `S5m_20261211_2152_smoke`) |
| S5n | the final rule of S5i (staleness term, energy cap, Monte Carlo clipping sign-off, delay condition, pool sign-off with follow-up rounds) at the relaxed error targets 0.4 and 0.6 LSB on the S5m spaces, both scenarios: whether the co-design keeps its area advantage over the baseline (median r_cell of the array choices), with the readings without the array choice and without the delay condition; the smoke folder was lost before it was committed, see the Record | `S5n_relaxed.py` | `S5n_20261213_1926` |
| S5o | forest accuracy of the cells chosen in S5n (S5j Part A, unchanged code, on the 221 final conditions of S5n: t0 and one year, uniform drift and the AIHWKit statistics at s = 0.25 and 1): per scenario and target, whether any slot shows baseline and co-design different at ±0.5 pp or any condition adds more than 0.25 pp to the loss of the ideal cell, which the S5n statements depend on; two S5j jobs repeated to show that the environment reproduces S5j | `S5o_relaxed_accuracy.py` | `S5o_20261215_2159` (smoke: `S5o_20261215_2157_smoke`) |
| S5p | the final rule of S5i at 0.2 and 0.3 LSB with two more conditions on the co-design searches: the post-layout leakage weight of the co-design cell within 5 % of its baseline's (form `each`: at every condition and drift end, as S5a Q5a; form `life`: per condition, the larger drift end of each cell, as a second selection) and a footprint below the baseline's; a nominal leakage model screens the rows before the post-layout evaluation; whether the co-design keeps its area advantage at equal leakage, against the cheapest baseline of the array cases and against a baseline at the same node | `S5p_leakage.py`, `S5p_leak_model.py` | `S5p_each_20261216_1142`, `S5p_life_20261216_1441` (smoke: `S5p_each_20261216_1027_smoke`) |
| S5q | forest accuracy of the cells chosen in S5p under ideal sensing (S5j Part A, unchanged code, on the final conditions of both forms: 144 of `each`, 164 of `life`, 139 in both; t0 and one year, uniform drift and the AIHWKit statistics at s = 0.25 and 1): per form, scenario and target, whether any slot shows baseline and co-design different at ±0.5 pp or any condition adds more than 0.25 pp to the loss of the ideal cell, which the area statements of S5p depend on; the 50 and 56 conditions that S5j never evaluated are read apart; every condition that S5j also ran is compared with its stored job; the `life` run copies the jobs it shares with the `each` run | `S5q_accuracy.py` | `S5q_each_20261217_0136`, `S5q_life_20261217_0556` (smoke: `S5q_each_20261217_0133_smoke`, `S5q_life_20261217_0136_smoke`) |
| S5r | forest accuracy with the match-line leakage in the sensing (the E4 sum rule on the S5j evaluation; the divider node of a matched bound solved for the linear and the nonlinear read; read-point instruments at the three conditions of the leakage condition; a second reading with the analog upper bounds off) for the chosen pairs of S5p (`each`, `life`), of the final S5i run and of the cell rejected in R10p: per source, scenario and target, whether any pair shows baseline and co-design different at ±0.5 pp or the co-design paying over 0.25 pp more for the leakage than its baseline, at tt 27 °C, ss -40 °C and ff 85 °C, t0 and one year; the cost of the leakage itself; full-row transients against the sum rule | `S5r_row_leakage.py`, `S5r_instrument.py` | `S5r_20261217_0952` (smoke: `S5r_20261217_0901_smoke`; pools and instruments built ahead: `S5r_pools_20261217`) |
| S5s | what the final cells of S5p tolerate, both forms (the S5k step on the cells chosen with the leakage condition; S5k code and plan unchanged, with the confirmed S5p run in the place of the S5i run): update threshold of the compensation, activation-energy spread in the cell budget and a common temperature factor of the PCM; every condition that the S5k run also holds is compared with it value for value; counts and quartiles for the shared and the new conditions; three conditions fixed beforehand say whether the statements that rest on S5k carry over to the final cells | `S5s_tolerance.py` | `S5s_each_20261218_0953`, `S5s_life_20261218_1011` (smoke: `S5s_each_20261218_0950_smoke`, `S5s_life_20261218_0952_smoke`) |
| S5t | the S5h array decisions and the cell-level numbers on the final selections of S5p, both forms (the S5l step on the cells chosen with the leakage condition; S5h functions and S5l code unchanged apart from the loop of part A, which reads an array case whose cheapest baseline has no co-design cell; S5h-format output in `arrays/`, checked with the S5h independent check): the classes over the periphery box, the class changes against S5l, and the chosen pairs with r_cell and delay ratio against the final selections of S5i; a reference run reproduces S5l with the same code | `S5t_final_arrays.py` | `S5t_each_20261218_0904`, `S5t_life_20261218_0904` (reference: `S5t_s5i_20261218_0903`; smoke: `S5t_each_20261218_0903_smoke`, `S5t_life_20261218_0903_smoke`) |
| S5u | the relaxed-target selections with the leakage and footprint conditions of S5p (0.4 and 0.6 LSB, form `each`): the S5p code unchanged, at the targets of S5n and from the records, the exclusions and the selections of the final S5n run; per scenario and target the class of the area advantage on the chosen pairs of the array choices and the groups with a smaller co-design cell, read against S5n; the final conditions that S5n did not hold | `S5u_relaxed_leakage.py` | `S5u_each_20261218_1321` (smoke: `S5u_each_20261218_1225_smoke`) |
| S5v | forest accuracy of the cells chosen in S5u under ideal sensing (the S5q code unchanged, with the criteria of S5o, on the 164 final conditions of the S5u run; t0 and one year, uniform drift and the AIHWKit statistics at s = 0.25 and 1): per scenario and target, whether any slot shows baseline and co-design different at ±0.5 pp or any condition adds more than 0.25 pp to the loss of the ideal cell, which the area readings of S5u depend on; the 33 conditions that S5o never evaluated are read apart from the 131 that it did; every one of the 131 is computed again and compared with its stored S5o job | `S5v_relaxed_leak_accuracy.py` | `S5v_each_20261218_2116` (smoke: `S5v_each_20261218_2113_smoke`) |
| S5w | the chosen co-design cells of S5p under tighter leakage limits (1.00 to 1.05 in steps of 0.01), read from the stored records of S5p (both forms of the condition) and S5r without a new selection: per limit the chosen slots that stay within it, the two group counts of Q2p as lower bounds, and of the pairs S5r evaluated the kept and the removed ones with their S5r readings; the ratio ranges of the pairs failing by the leakage and of the others, also by the bias difference of the two cells; every ratio is recomputed from the stored post-layout records | `S5w_limit_reading.py` | `S5w_20261219_1229` |
| S5x | the array decisions of S5t with the replica group of the drift compensation counted (S1 budgets 1024 replica devices, which are in none of the array costs before this step): the S5h functions unchanged on the final selections of S5p, both forms, with the group built of cells of the design itself or of baseline cells for both designs (512 and 1024 cell places), and the largest area of a block common to every design at which a robust decision stays robust; without a group the stored S5t decisions are reproduced | `S5x_replica_area.py` | `S5x_20261219_1321` |
| S5y | the read time of the shared look-up table of S5g, which S5g lists as not modelled: the read path of both table netlists simulated with ngspice from the transistor netlists of the two standard cells on it (three conditions; 0, 10 and 50 fF of wire capacitance per net), and the serial reads of one search (one per feature) set against the stored post-layout search times of the chosen pairs of S5t, both forms | `S5y_table_read.py` | `S5y_20261219_1841` |
| S6a | row leakage with a segmented match line: the cells of the chosen pairs of S5p (`each`) as in S5r, on the same draws, with the cells of a row divided into segments of 16, 8 or 4 cells with a sense amplifier and a reference each; per division, scenario and target, whether any co-design cell is shown to pay over 0.25 pp more for the leakage than its baseline, the cost of the leakage of every cell, and the area ratio of a segment as a function of the amplifier area; transients of segments against the sum rule; the undivided row must reproduce S5r | `S6a_segmented_rows.py` | `S6a_20261224_0129` (smoke: `S6a_20261224_0128_smoke`) |
| S6b | Monte Carlo of the extracted final cells: the 35 distinct cells of the chosen pairs of S5p (`each`), each simulated as a whole after extraction at the conditions of its sign-off (39 cases, one year, nonlinear reads) on 100 of the mismatch instances of its device pools; per case the error of both branches over that of the pools on the same instances, the budget of the cell with the extracted error, and match-line transients at the bounds +- 0.02 and +- 0.05 LSB | `S6b_postlayout_mc.py` | `S6b_20261224_0521` (smoke: `S6b_20261224_0202_smoke`) |
| S6c | the bounds that a row does not use, held by the PCM of the cell: in S5j to S6a they were off; here every unconstrained upper bound of ten cells (five of the 20 distinct pairs of S5p, `each`) gets its own transistor instance and PCM draws and is stored at 25 to 40 uS, with the drift statistics of the top of the window or without drift, on the draws of S5r; per conductance the added accuracy loss of every cell, condition, time and data set with ideal sensing and with segments of 16 cells, the smallest conductance that keeps it at or below 0.25 pp, and whether the two designs differ; the leakage of stored unconstrained lower bounds; with the bypass the counts of S6a are reproduced | `S6c_stored_wildcards.py` | `S6c_20261224_1436` (smoke: `S6c_20261224_1435_smoke`) |
| S6d | the selections of S5p with the replica rule at the supply node, V_PCM = V* with a s(V*) = s(D) for a replica at 12.5 uS, in range evaluation, budget and pools, and one guard of 1.0 at both nodes; baselines sized uniformly and baselines whose pull-down is sized apart from the dividers, with the leakage condition in the form `each`, and next to it in the form `life` (amendments 3, 5 and 6); per scenario and target the class of the array decisions, the groups at an area ratio of at most 0.80 against the smallest baseline and against the baseline at the same node, and the area that the tie of the pull-down costs the baseline. The runs here are the spaces and the first uniform selection, with the co-design dividers of S5p; the final selections take those of S6j | `S6d_space.py`, `S6d_selection.py` | `S6d_space_20261224_1608` (spaces), `S6d_uniform_each_20261225_0338` |
| S6e | what the drops on the source lines, the ground and VDD and an error of the reference temperature do to the final cells of S6d: shifts of both bounds of the extracted cells per millivolt and per kelvin, cell currents on forest rows and their mirrored neighbours, sections of 4 to 64 cells between straps, two corners of the metal; the longest section at which the rms shift stays at or below 0.05 LSB, per design, and the temperature error of the references that costs 0.05 LSB; first on the typical pairs, then on every pair (amendments 1 and 2) | `S6e_lines_references.py` | `S6e_20261228_1023`, `S6e_20261230_0430` (every pair of the final selections), `S6e_20270102_1323` (the decoupled selection after the round of amendment 6 of S6d) |
| S6f | the area that both designs share: the write path of every final cell of S6d for programming currents of 50 to 600 uA (parallel transistors or a wider divider, placed again with the generator of S4s; drive current of the dividers at two points), and a common write area of 0 to 6 um2; per scenario and target the groups that stay at an area ratio of at most 0.80, and the array decisions with it; all chosen pairs | `S6f_common_area.py`, `S6f_write_cells.py` | `S6f_20261228_1928`, `S6f_20261230_0505` (the final selections), `S6f_20270102_1400` (the decoupled selection after the round of amendment 6 of S6d) |
| S6g | forest accuracy of the final cells of S6d with every effect of a complete cell at once: ideal sensing, undivided rows and segments of 16 and 8 cells, unconstrained bounds bypassed or held by the PCM with their own instances, programming noise and drift (35 and 40 uS; lower bounds at 0.1 uS); three conditions and the sign-off pair, right after programming and after one year; first on the typical pairs, then on every pair (amendments 1 to 3) | `S6g_forests.py` | `S6g_20261228_1023`, `S6g_20261230_0429` (every pair of the final selections), `S6g_20270101_1342` (every pair of the uniform selection of the form `life`, amendment 3) |
| S6h | the step of S6b on the final cells of S6d: every extracted cell simulated as a whole at its sign-off conditions on 100 mismatch instances of its pools, with the replica rule at the supply node; error against the pools, budget with the extracted error, and match-line transients around the bounds; first on the typical pairs, then on every final cell (amendments 1 and 2) | `S6h_postlayout_mc.py` | `S6h_20261228_1024`, `S6h_20261228_2046` (after the round of amendment 4 of S6d; nine cases taken over from the first run), `S6h_20261228_2019` (every final cell of the selection with decoupled pull-downs), `S6h_20261229_1349` (every final cell of the uniform selection), `S6h_20261230_0322` (decoupled pull-downs after their round of amendment 4; all cases taken over), `S6h_20261230_0429` (uniform selection after its second round), `S6h_20270101_0809` and `S6h_20270101_1252` (uniform selection of the form `life`, before and after its round), `S6h_20270102_0431` and `S6h_20270102_0932` (decoupled pull-downs, form `life`, before and after its round), `S6h_20270102_1321` (decoupled pull-downs, form `each`, after the round of amendment 6) |
| S6i | the final cells of S6d on 2000 device instances that no selection has seen: the budget at the temperature pair of the largest budget, with its bootstrap interval, and the ratio of the new to the old error for each design; first on the typical pairs, then on every final cell (amendments 1 and 2) | `S6i_new_instances.py` | `S6i_20261228_1023`, `S6i_20261230_0429` (every cell of the final selections), `S6i_20270102_1322` (the decoupled selection after the round of amendment 6 of S6d) |
| S6j | the co-design dividers in half steps (five widths, nine lengths) for the selections of S6d: 9000 further rows, 3355 left out by a screen on footprint and on the error of the neighbours in the old grid, 5645 evaluated as in S6d; the check of the screen fails in the first run (its record says why) and passes with the rows of the second | `S6j_space.py`, `S6d_selection.py --fine` | `S6j_space_20261225_0944`, `S6j_space_20261225_1505` (spaces), `S6d_uniform_each_20261225_1739` (selection, static energy not above that of the baseline), `S6d_uniform_each_20261226_1500` (uniform baselines), `S6d_uniform_each_20261228_1929` and `S6d_uniform_each_20261230_0305` (the same after one and two more rounds without the cells that S6h finds above their limit, amendment 4 of S6d; the second is final) `S6d_decoupled_each_20261227_0815` (baselines with a pull-down of their own size) and `S6d_decoupled_each_20261230_0208` and `S6d_decoupled_each_20270102_0922` (the same after a round of amendment 4 and that of amendment 6; the second is final), `S6d_uniform_life_20270101_0237` and `S6d_uniform_life_20270101_1235` (uniform baselines, leakage condition in the form `life`, before and after its round of amendment 4), `S6d_decoupled_life_20270101_0723` and `S6d_decoupled_life_20270102_0742` (the same with decoupled pull-downs), all with the static energy within 5 %, the rule in force since amendment 2 of S6d; all in the folder of S6d |
| S6k | what the final cells of S6d tolerate, the step of S5s with the replica rule at the supply node and one guard: update threshold of the compensation, activation-energy spread held in the cell budget, a temperature factor common to all PCM devices; per selection, design and node | `S6k_tolerance.py` | `S6k_20270102_1552` |
| S5a, S5p, post hoc | readings after the runs, without a frozen plan: the typical final pair of each scenario and target (the pair chosen in the most groups of form `each`) with its post-layout figures from the stored records; the data-line charge per input step of the co-design cells against their baselines in the 19 S5a pairs, in the pairs of the chosen slots and in the 52 final pairs; and the transients of one typical pair (settling of the upper decision node at ss, -40 °C after one year; match-line discharge at ff, 85 °C) re-simulated with the stored extractions and the S5a code and settings, checked against the stored settling and sense times | `S5p_posthoc_pairs.py`, `S5a_posthoc_dl_charge.py`, `S5a_posthoc_waveforms.py` | `S5p_posthoc_pairs_20261219_2335`, `S5a_posthoc_dl_charge_20261220_1331`, `S5a_posthoc_waveforms_20261219_2338` |
| S6d, post hoc | the same readings on the final selections of S6d (form `each`): the typical pair of each scenario and target with its post-layout figures, the ratios of settling time, search time, energy, leakage weight and data-line charge over the distinct pairs of both selections, and the transients of one typical pair, re-simulated and checked against the stored times | `S6d_posthoc_pairs.py`, `S6d_posthoc_waveforms.py` | `S6d_posthoc_pairs_20270102_1553`, `S6d_posthoc_waveforms_20270102_1620` |
| S1 | error budget of the compensation circuit | `S1_budget.py` | `S1_20261129_2215` |

The decisions of every step are in its `decision.json` and in the Record of its protocol.

## Frozen plans and records

- Every step has a plan, `experiments/E*_config.json`, with its settings, checks and decision rules, fixed before the main run. Every main run records the SHA-256 of its plan and of the code it ran in `run_info.json` (E0.1 and E0.2: plan and main script; from E1 on also the library modules) and keeps the plan as `config_used.json` (re-serialized up to E3c, so its bytes differ from the plan file; identical for E4). `logs/*_freeze_sha256.txt` record the files frozen for E2-E6 and E4.1.
- The library was extended twice without changing earlier results: before E2, `spice_iv.py` gained a temperature option (netlists without it are identical to those of E1) and `sky130_models.py` gained process corners (a tt-only build is byte-identical to the E1 subset); before E3b, `sky130_models.py` gained an optional device list (default unchanged; the earlier subsets rebuild byte for byte). The SHA-256 recorded by E1 for both files, and by the E2 calibration, E2 and E3a runs for `sky130_models.py`, therefore differ from the files here; all other hashes recorded by the runs of record match.
- E2, E3a, E3b and E3c run in two phases: the prediction phase (`--phase predict`) writes `predictions.json`, whose SHA-256 is recorded before the Monte Carlo or transient phase (`--phase mc` or `--phase sim`) reads it. E4 first stores the transistor-level instrument (`--phase spice`) and then evaluates the forests (`--phase forest`). E4.1 reuses the E4 instrument and machinery (it loads `E4_forest_system.py` as a module) and adds only the case selection for the gain-stage cell set and the netlist of its lower branch.
- Before a freeze, only smoke runs (code checks with small sizes), nominal feasibility scans and, for E2, the calibration on the in-sample E1 design points were run. Two smoke runs changed a model before the freeze: the λ_b factor of the crosstalk law (E3c) and the per-instance leakage of the row model (E4). Smoke runs also changed checks or settings before the freeze (for example the C4 tolerance of E1, the x grid of E2, check C4 of E3b and check T1 of E3c); the NOTE file of each superseded smoke run says what changed. The E4 plan also records how its row model reproduced the E3c data before the freeze and that the number of device seeds was chosen from the run time of a smoke run.
- Three main runs were repeated without a change of the decision rules or settings: `E0_1_20261012_1650` stopped at check 2 before any result was computed (the check was corrected in plan 1.1), `E1_20261014_0151` stopped at a secondary design point whose nominal input map left the 1.8 V sweep range (code fix), and `E6_20261024_0901` stopped after its settling part at a coding error in check C4 (plan 1.1 fixed the check and limited ngspice to one OpenMP thread, which changes only the speed; the settling outputs of the two runs are identical, see its `NOTE_crashed.txt`).
- Some comments say "pre-registered" or "not pre-registered". This means part of the frozen plan or not; the plans were fixed and hashed before the runs, not registered on a public platform.
- Independent checks: for every step, a separate re-implementation written from the plan file and a description of the step, without reading the main code, recomputed selected cases and compared them with the run of record. The E4 check reused the forest construction (`trees.py`) and the noise draws (`make_draws` in `acam.py`). The checks of E2-E4 compare with the runs of record through paths fixed in their scripts. Each `E*_independent/` folder has a README with its method.
- The scripts of the E0.1 and E0.2 checks in `experiments/` differ from the copies that ran only in their file paths (each says so in a comment), so the script SHA-256 in those checks' `run_info.json` differ; the E1 and E2 checks were rerun after the same change (`_rerun` folders, same results).

## Results folders

- Main runs and comparisons are named `<step>_<YYYYMMDD_HHMM>` after the start time in Japan Standard Time and never reuse a folder (a suffix `_b`, `_c`, ... is added). The independent checks use the same pattern; most of them stop if the folder exists (the E2 check waits for the next minute, the E4 check adds a suffix), and the E1 check writes into a folder given on its command line.
- `_predict_`, `_spice_`: first phase of a two-phase run. `_smoke`: smoke run. `_independent_check_`, `_compare_independent_`: independent checks. `_rerun`: an independent check repeated after its paths were made relative.
- Typical files: `run_info.json` (environment, SHA-256 of plan, code and inputs), `config_used.json`, `run.log`, `checks.json`, `decision.json`, `summary.csv`, `arrays_*.npz` (per-instance values), `per_eval.csv` (one row per evaluation), `predictions.json`, `instrument.npz` (E4), `instruments/<cell>@<point>.npz` and `pools/<cell>@<point>.npz` (device pools per hardware cell and PVT point: S4n and S4p; S4q and S4r), `tables.md` (E5, E6 and the S-series).
- Smoke runs and the folders with a `NOTE_superseded.txt` or `NOTE_crashed.txt` (which says why) are kept as records; the decisions come only from the runs of record. `E0_1_20261012_1650` explains itself at the end of its `run.log`.
- Not included: the ngspice binary output (`*.raw`, 28 MB) of task 3 of the two E4 independent checks (`spice_task3/`), whose netlists and logs are included and whose parsed values are in the CSV and JSON files; and the scratch folders `logs/*_independent_work/` of the E1-E3c checks (netlists, logs and raw files of single solver jobs), which some included files mention. Rerunning a check writes them again (the E4 check into its new results folder).

## Reproducing

Python with numpy, scipy, scikit-learn and matplotlib (`requirements.txt`). The runs of record used Python 3.13.16, numpy 2.5.3, scipy 1.18.1 and scikit-learn 1.9.1 on Linux, and the figures were made with matplotlib 3.11.2; other versions may change the random forests and therefore the numbers. E1-E4 and E6 need ngspice on the PATH (the runs used ngspice-42); run one ngspice job at a time, or set `OMP_NUM_THREADS=1` before running several (ngspice-42 uses OpenMP, and two processes with the default setting ran about 30 times slower on two cores, with identical results; `E6_cost.py` sets it itself). Times below are those of the runs of record on a 2-core machine.

```
pip install -r requirements.txt
python make_workspace.py
cd workspace

python experiments/E0_1_acam_magnitude.py                    # about 5 min
python experiments/E0_1_independent_recompute.py
python experiments/E0_2_mismatch_coupling.py                 # about 7 min

python experiments/E1_spice_bound.py                         # about 5 min
mkdir results/E1_independent_check_repeat
python experiments/E1_independent/run_e1_indep.py results/E1_independent_check_repeat

python experiments/E2_law_validation.py --config experiments/E2cal_E1_config.json --phase predict
python experiments/E2_law_validation.py --config experiments/E2cal_E1_config.json --phase mc --predictions results/E2cal_E1_predict_20261014_0303/predictions.json
python experiments/E2_law_validation.py --phase predict
python experiments/E2_law_validation.py --phase mc --predictions results/E2_predict_20261014_0315/predictions.json   # about 7 min
python experiments/E2_independent/run_check.py

python experiments/E3a_pcm_nonlinearity.py --phase predict
python experiments/E3a_pcm_nonlinearity.py --phase mc --predictions results/E3a_predict_20261014_0442/predictions.json
python experiments/E3a_independent/e3a_independent_check.py
python experiments/E3b_upper_branch.py --phase predict
python experiments/E3b_upper_branch.py --phase mc --predictions results/E3b_predict_20261014_0532/predictions.json
python experiments/E3c_ml_transient.py --phase predict                # about 6 min
python experiments/E3c_ml_transient.py --phase sim --predictions results/E3c_predict_20261014_1543/predictions.json   # about 15 min
python experiments/E3c_independent/e3c_independent_check.py           # about 5 min

python experiments/E4_forest_system.py --phase spice                  # about 15 min
python experiments/E4_forest_system.py --phase forest --instrument results/E4_spice_20261017_0602   # about 36 min with 2 processes
python experiments/E4_independent/run_check.py                        # about 3.5 min
python experiments/E4_1_gainstage_rows.py                             # about 2 min; reads the E4 instrument
python experiments/E4_1_independent/run_check.py                      # about 1 min (see its README)

python experiments/E5_reliability_cost.py --part all --workers 2      # about 67 min with 2 processes; reads the E4 runs of record
python experiments/E5_independent/run_check.py                        # about 3 min (method in its docstring)
python experiments/E6_cost.py --part all --workers 2                  # about 9 min with 2 processes
python experiments/E6_independent/run_check.py                        # about 1 min (see its README)

python experiments/E5_posthoc_budget.py                               # post hoc, seconds
python experiments/E2_posthoc_bootstrap.py                            # post hoc, about 1 min
python experiments/E4_posthoc_datasets.py                             # post hoc, seconds
```

The second phase can be run on the stored first phase of the run of record, as above, or on a new one. `run_e1_indep.py` writes into the existing folder given as its argument, so give it a new, empty one. Comparisons with the independent checks write new folders:

```
python experiments/E0_1_compare_independent.py results/E0_1_20261012_1652 results/E0_1_independent_check_20261012_1708
python experiments/E0_2_compare_independent.py results/E0_2_20261013_1325 results/E0_2_independent_check_20261013_1338
python experiments/E1_compare_independent.py results/E1_20261014_0156 results/E1_independent_check_20261014_0206
```

The analysis scripts (`E1_analysis.py`, `E1_analysis_current_mismatch.py`, `E2_analysis.py`, `E3a_analysis.py`, `E3b_analysis.py`, `E4_analysis.py`, `E5_tables.py`, `E6_tables.py`, `E6_posthoc_settling.py`) take a run folder and write their tables into it. For the runs of record these tables are already stored; all but `E4_analysis.py` and the E5 and E6 scripts refuse to overwrite them. The second phase of the E6 check (`run_extra_lbuf.py`, `compare.py`) writes into the folder of its first phase; its README describes it. The figure scripts take the run folder, read these tables where needed (E1, E3a, E3b), and write into `figures/`, replacing the stored figures:

```
python experiments/E0_1_figures.py results/E0_1_20261012_1652
python experiments/E0_2_figures.py results/E0_2_20261013_1325
python experiments/E1_figures.py results/E1_20261014_0156
python experiments/E2_figures.py results/E2_20261014_0316
python experiments/E3a_figures.py results/E3a_20261014_0442
python experiments/E3b_figures.py results/E3b_20261014_0532
python experiments/E3c_figures.py results/E3c_20261014_1549
python experiments/E4_figures.py results/E4_20261017_0618
```

The model subsets in `third_party/` can be rebuilt from the SkyWater repository (only `LICENSE`, `models/parameters/lod.spice` and `cells/{nfet_01v8,nfet_01v8_lvt,pfet_01v8}/` are read); from the workspace folder, with `src/` on the Python path (on Windows, set `PYTHONPATH` to `src` instead of the prefix):

```
git clone https://github.com/google/skywater-pdk-libs-sky130_fd_pr ../skywater-pdk-libs-sky130_fd_pr
git -C ../skywater-pdk-libs-sky130_fd_pr checkout f62031a1be9aefe902d6d54cddd6f59b57627436
PYTHONPATH=src python -m pcm_acam.sky130_models ../skywater-pdk-libs-sky130_fd_pr third_party/sky130_fd_pr_subset
PYTHONPATH=src python -m pcm_acam.sky130_models ../skywater-pdk-libs-sky130_fd_pr third_party/sky130_fd_pr_subset_corners tt ss ff
PYTHONPATH=src python -m pcm_acam.sky130_models ../skywater-pdk-libs-sky130_fd_pr third_party/sky130_fd_pr_subset_e3b --devices nfet_01v8,nfet_01v8_lvt,pfet_01v8
```

This reproduces the three subsets byte for byte; `MANIFEST.json` in each lists the source commit and the SHA-256 of the original and of every written file. The files of `third_party/sky130_fd_pr_subset_hvt/` (the pfet_01v8_hvt model, used by S5y) are copied unmodified from `cells/pfet_01v8_hvt/` of the same commit, and those of `third_party/sky130_fd_sc_hd_spice_s5y/` from `cells/mux4/` and `cells/buf/` of https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd at commit ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1; the three library files `hd_<corner>.lib.spice` are written for this repository, and `MANIFEST.json` lists the SHA-256 of every file. The 8 µm divider of E1 lies on a model bin edge (4-8 and 8-20 µm); ngspice-42 uses the 8-20 µm bin, and the other choice moves the nominal bounds by at most 0.11 mV, about 0.002 LSB (`results/E1_independent_check_20261014_0206/bin_probe.json`).

S4s also needs magic 8.3.105 and netgen 1.5.133 on the PATH (Ubuntu 24.04: `apt install magic netgen-lvs`) and the Python package klayout. The magic technology file in `third_party/sky130A_magic_tech_c9b68fa/` is rebuilt from open_pdks, whose `sky130/magic/sky130.tech` is read as text (nothing of open_pdks is run); `MANIFEST.json` lists the SHA-256 of the source and of the result. Then a smoke run (two cells), the main run (about 15 min with 2 processes), the post hoc checks of the first amended run (about 1 min), the test of the 50 rules of `derived.py` (seconds; no magic) and the post hoc check of the pins and contact cuts of the run of record (about 1 min):

```
git clone https://github.com/RTimothyEdwards/open_pdks ../open_pdks
git -C ../open_pdks checkout c9b68faba3e95462bb1da035cbb01de957f9cb5b
PYTHONPATH=src python -m pcm_acam.sky130_layout.tech ../open_pdks third_party/sky130A_magic_tech_c9b68fa/sky130A.tech
python experiments/S4s_layout.py --out results/S4s_repeat_smoke --smoke
python experiments/S4s_layout.py --out results/S4s_repeat --jobs 2
mkdir results/S4s_20261205_2250_copy
cp -r results/S4s_20261205_2250/cells results/S4s_20261205_2250_copy/
python experiments/S4s_posthoc_checks.py --run results/S4s_20261205_2250_copy
python experiments/S4s_rule_test.py
mkdir results/S4s_20261206_0117_copy
cp -r results/S4s_20261206_0117/cells results/S4s_20261206_0117_copy/
python experiments/S4s_posthoc_pins_cuts.py --run results/S4s_20261206_0117_copy
```

S4t reads the stored S4q run (`results/S4q_20261202_2158`: spaces, energies, Monte Carlo records) and repeats its selections for ten values of the PCM activation-energy spread; new energies and Monte Carlo records go into the new run folder. A smoke run (seconds), the main run (about 3.5 h with 2 processes, almost all Monte Carlo at 0.25-2 meV) and the independent check (about 1 min):

```
python experiments/S4t_pcm_temperature.py init --smoke                  # prints results/S4t_<stamp>_smoke
python experiments/S4t_pcm_temperature.py select --run results/S4t_<stamp>_smoke
python experiments/S4t_pcm_temperature.py decide --run results/S4t_<stamp>_smoke
python experiments/S4t_pcm_temperature.py init                          # prints results/S4t_<stamp>
python experiments/S4t_pcm_temperature.py select --run results/S4t_<stamp> --workers 2
python experiments/S4t_pcm_temperature.py decide --run results/S4t_<stamp>
python experiments/S4t_independent/s4t_independent_check.py results/S4t_<stamp>
python experiments/S4t_posthoc_isoarea.py --run results/S4t_<stamp>          # post hoc, about 2 min
```

S4u reads the same S4q run. Part A takes about 10 min, Part B several hours of Monte Carlo (up to 60 new cell-points); `run` can be started again on the same folder and reuses what is stored:

```
python experiments/S4u_drift_tolerance.py init [--smoke]                # prints results/S4u_<stamp>
python experiments/S4u_drift_tolerance.py run --run results/S4u_<stamp> --workers 2
python experiments/S4u_drift_tolerance.py decide --run results/S4u_<stamp>
python experiments/S4u_independent/s4u_independent_check.py results/S4u_<stamp>
```

S4v reads the S4q, S4t and S4u runs. Part A (about 3 h with 2 processes) evaluates the stored cells over the drift range; Part B repeats the selections (under 1 h; no new Monte Carlo was needed). S4w reads S4v and repeats the S4t selections (about 1 h). `run` can be started again on the same folder and reuses the stored range values, energies and Monte Carlo records. The independent checks take about 1 and 2 h:

```
python experiments/S4v_drift_range.py init [--smoke]                    # prints results/S4v_<stamp>
python experiments/S4v_drift_range.py run --run results/S4v_<stamp> --workers 2
python experiments/S4v_drift_range.py decide --run results/S4v_<stamp>
python experiments/S4v_independent/s4v_independent_check.py --run results/S4v_<stamp> --workers 2
python experiments/S4v_posthoc_s4r_followup.py                           # post hoc, about 10 min
python experiments/S4w_pcm_range.py init [--smoke]                      # prints results/S4w_<stamp>
python experiments/S4w_pcm_range.py run --run results/S4w_<stamp> --workers 2
python experiments/S4w_pcm_range.py decide --run results/S4w_<stamp>
python experiments/S4w_independent/s4w_independent_check.py --run results/S4w_<stamp> --workers 2
python experiments/S4w_posthoc_s4u_bounds.py                             # post hoc, seconds
python3 experiments/S4x_layout_new_cells.py --out results/S4x_<YYYYMMDD_HHMM> [--smoke] --jobs 2   # about 1 min
export OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE                       # S5: one ngspice process at a time
python3 experiments/S5a_postlayout_ppa.py init [--smoke]                # prints results/S5a_<stamp>
python3 experiments/S5a_postlayout_ppa.py run --run results/S5a_<stamp> --workers 1      # about 70 min
python3 experiments/S5a_postlayout_ppa.py extend --run results/S5a_<stamp>               # amendment 1
python3 experiments/S5a_postlayout_ppa.py decide --run results/S5a_<stamp>
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5a_<stamp>
python3 experiments/S5b_delay_model.py predict --s5a results/S5a_<stamp> --out results/S5b_<stamp> --workers 1 --amendment 1
python3 experiments/S5b_delay_model.py validate --out results/S5b_<stamp>
python3 experiments/S5c_array.py --out results/S5c_<stamp>             # seconds
python3 experiments/S5c_independent/s5c_independent_check.py --run results/S5c_<stamp>
python3 experiments/S5d_mc.py init [--smoke]                            # prints results/S5d_<stamp>
python3 experiments/S5d_mc.py run --run results/S5d_<stamp> --workers 1             # about 70 min
python3 experiments/S5d_mc.py decide --run results/S5d_<stamp>
python3 experiments/S5d_independent/s5d_independent_check.py --run results/S5d_<stamp>
python3 experiments/S5e_reselect.py init [--smoke]                      # prints results/S5e_<stamp>
python3 experiments/S5e_reselect.py run --run results/S5e_<stamp> --budget-min 80     # one segment; repeat until decided (about 24 h in all)
python3 experiments/S5e_reselect.py decide --run results/S5e_<stamp>
python3 experiments/S5e_independent/s5e_independent_check.py --run results/S5e_<stamp>
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5e_<stamp>/s5a
python3 experiments/S5e_posthoc_supply_periphery.py                     # post hoc, seconds
python3 experiments/S5e_posthoc_compensation_budget.py                  # post hoc, about a minute
python3 experiments/S5f_reselect.py init [--smoke]                      # prints results/S5f_<stamp>
python3 experiments/S5f_reselect.py run --run results/S5f_<stamp> --budget-min 60     # one segment; repeat until decided (about 4 h in all)
python3 experiments/S5f_reselect.py decide --run results/S5f_<stamp>
python3 experiments/S5f_independent/s5f_independent_check.py --run results/S5f_<stamp>
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5f_<stamp>/s5a
python3 experiments/S5f_posthoc_consistency.py                          # post hoc, about a minute
python3 experiments/S5f_report_terms.py                                 # report, about a minute
python3 experiments/S5g_periphery.py [--smoke]                          # prints results/S5g_<stamp>; seconds
python3 experiments/S5g_independent/s5g_independent_check.py --run results/S5g_<stamp>
python3 experiments/S5g_mutation_controls.py --run results/S5g_<stamp>  # about 25 min
python3 experiments/S5h_robust.py [--smoke]                             # prints results/S5h_<stamp>; about a minute
python3 experiments/S5h_independent/s5h_independent_check.py --run results/S5h_<stamp>
python3 experiments/S5i_poolsignoff.py init [--smoke]                  # prints results/S5i_<stamp>
python3 experiments/S5i_poolsignoff.py advance --run results/S5i_<stamp> --budget-min 100   # one segment; repeat until confirmed (about 10 h in all)
python3 experiments/S5i_poolsignoff.py decide --run results/S5i_<stamp>
python3 experiments/S5i_independent/s5i_independent_check.py --run results/S5i_<stamp> [--anchors 8]
python3 experiments/S5j_system.py init [--smoke]                       # prints results/S5j_<stamp>
python3 experiments/S5j_system.py run --run results/S5j_<stamp> --budget-min 100   # one segment; repeat until complete (about 4.5 h in all, two workers)
python3 experiments/S5j_system.py decide --run results/S5j_<stamp>
python3 experiments/S5j_independent/s5j_independent_check.py --run results/S5j_<stamp>   # about 8 min
python3 experiments/S5j_independent/s5j_independent_check.py --run results/S5j_<stamp> --jobs 21 --all-units --out results/S5j_<stamp>/independent_check_all_units.json   # extended
python3 experiments/S5k_sensitivity.py run [--smoke]                   # prints results/S5k_<stamp>; about 25 min
python3 experiments/S5k_independent/s5k_independent_check.py --run results/S5k_<stamp> --all --amendment-2   # about 45 min
python3 experiments/S5l_final_arrays.py [--smoke]                      # prints results/S5l_<stamp>; seconds
python3 experiments/S5h_independent/s5h_independent_check.py --run results/S5l_<stamp>/arrays --config experiments/S5l_config.json
python3 experiments/S5m_space.py init [--smoke]                        # prints results/S5m_<stamp>; links the four combos S4q did not prune
python3 experiments/S5m_space.py run --run results/S5m_<stamp>         # two combos per call (about 75 min each); repeat until none is left
python3 experiments/S5m_space.py check --run results/S5m_<stamp>       # R1m and R2m
python3 experiments/S5m_independent/s5m_independent_check.py --run results/S5m_<stamp>   # R3m, seconds
python3 experiments/S5n_relaxed.py init [--smoke]                      # prints results/S5n_<stamp>; R1n, seconds
python3 experiments/S5n_relaxed.py advance --run results/S5n_<stamp> --budget-min 60   # one segment; repeat until confirmed (about 49 h in all)
python3 experiments/S5n_relaxed.py decide --run results/S5n_<stamp>
python3 experiments/S5i_independent/s5i_independent_check.py --run results/S5n_<stamp> --anchors 12   # R5n, about 3 min
python3 experiments/S5n_independent/s5n_selection_check.py --run results/S5n_<stamp>                  # R8n, about 2 min
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5n_<stamp>/sel/s5a        # R7n, about 10 min
python3 experiments/S5o_relaxed_accuracy.py init [--smoke]             # prints results/S5o_<stamp>; R4o
python3 experiments/S5o_relaxed_accuracy.py run --run results/S5o_<stamp> --budget-min 100   # one segment; repeat until complete (about 3.5 h in all, two workers)
python3 experiments/S5o_relaxed_accuracy.py decide --run results/S5o_<stamp>
python3 experiments/S5o_independent/s5o_independent_check.py --run results/S5o_<stamp>   # R3o and R5o, about 2 min; prints the option for the extended R3o
python3 experiments/S5o_independent/s5o_independent_check.py --run results/S5o_<stamp> --names <names printed by the check> --all-units --out results/S5o_<stamp>/independent_check_extended.json   # extended R3o, about 30 min
python3 experiments/S5p_leakage.py init --form each [--smoke]          # prints results/S5p_each_<stamp>; R1p and R2p run in the first segment (about 10 min)
python3 experiments/S5p_leakage.py advance --run results/S5p_each_<stamp> --budget-min 70   # one segment; repeat until confirmed (about 2 h in all)
python3 experiments/S5p_leakage.py decide --run results/S5p_each_<stamp>
python3 experiments/S5p_independent/s5p_independent_check.py --run results/S5p_each_<stamp>   # R7p, about 5 min
python3 experiments/S5p_independent/s5p_pool_check.py --run results/S5p_each_<stamp>          # R8p (the S5i check, amendment 1), about 2 min
python3 experiments/S5p_leakage.py screen-check --run results/S5p_each_<stamp>                # R10p, about 20 min
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5p_each_<stamp>/sel/s5a   # R11p, about 10 min
python3 experiments/S5p_leakage.py init --form life --records-from results/S5p_each_<stamp>   # prints results/S5p_life_<stamp>; then advance, decide and the four checks as above (about 2 h)
python3 experiments/S5q_accuracy.py init --form each [--smoke]            # prints results/S5q_each_<stamp>; R4q
python3 experiments/S5q_accuracy.py run --run results/S5q_each_<stamp> --budget-min 70   # one segment; repeat until complete (148 jobs, two workers; 4.3 h in all with the cores shared with other jobs)
python3 experiments/S5q_accuracy.py decide --run results/S5q_each_<stamp>
python3 experiments/S5q_independent/s5q_independent_check.py --run results/S5q_each_<stamp>   # R3q (seeded sample) and R5q, about 2 min; prints the options of the further runs
python3 experiments/S5q_independent/s5q_independent_check.py --run results/S5q_each_<stamp> --names <new conditions, printed by the check> --out results/S5q_each_<stamp>/independent_check_new.json   # R3q on every condition that S5j did not evaluate, about 4 min
python3 experiments/S5q_independent/s5q_independent_check.py --run results/S5q_each_<stamp> --names <names printed by the check> --all-units --out results/S5q_each_<stamp>/independent_check_extended.json   # extended R3q, about 30 min
python3 experiments/S5q_accuracy.py init --form life --reuse results/S5q_each_<stamp>   # prints results/S5q_life_<stamp>; copies the jobs it shares with the each run; then run, decide and the checks as above
python3 experiments/S5q_independent/s5q_independent_check.py --run results/S5q_life_<stamp> --names <computed jobs, printed by the check> --out results/S5q_life_<stamp>/independent_check_computed.json   # R3q on every job of the life run that is not a copy
python3 experiments/S5r_row_leakage.py init [--smoke]            # prints results/S5r_<stamp>; R0r
python3 experiments/S5r_row_leakage.py run --run results/S5r_<stamp> --budget-min 70   # one segment; repeat until complete (missing pools and instruments, rebuilds, row checks, 501 jobs; two workers; 21.5 h in all with 159 pools and 99 instruments to build)
python3 experiments/S5r_row_leakage.py decide --run results/S5r_<stamp>
python3 experiments/S5r_independent/s5r_independent_check.py --run results/S5r_<stamp>   # R3r and R5r (amendment 1), about 7 min
python3 experiments/S5s_tolerance.py run --form each [--smoke]           # prints results/S5s_each_<stamp>; about 11 min. --form life the same, about 16 min
python3 experiments/S5s_tolerance.py decide --run results/S5s_<form>_<stamp>   # the reading again from the files of the run; seconds
python3 experiments/S5k_independent/s5k_independent_check.py --run results/S5s_<form>_<stamp> --all --amendment-2   # R4s, about 25 min
python3 experiments/S5s_independent/s5s_independent_check.py --run results/S5s_<form>_<stamp>   # R7s
python3 experiments/S5t_final_arrays.py --form each [--smoke]             # prints results/S5t_each_<stamp>; seconds. --form life the same; --form s5i is the reference run (R5t)
python3 experiments/S5h_independent/s5h_independent_check.py --run results/S5t_<form>_<stamp>/arrays --config results/S5t_<form>_<stamp>/config_used.json   # R3t
python3 experiments/S5t_independent/s5t_independent_check.py --run results/S5t_<form>_<stamp>   # R7t
python3 experiments/S5u_relaxed_leakage.py init [--smoke]                 # prints results/S5u_each_<stamp>; the dry round and the model check run in the first segment (about 10 min)
python3 experiments/S5u_relaxed_leakage.py advance --run results/S5u_each_<stamp> --budget-min 50   # one segment; repeat until confirmed (seven segments, 6 h in all)
python3 experiments/S5u_relaxed_leakage.py decide --run results/S5u_each_<stamp>
python3 experiments/S5u_independent/s5u_independent_check.py --run results/S5u_each_<stamp>   # R12u, seconds
python3 experiments/S5u_independent/s5u_pool_check.py --run results/S5u_each_<stamp>          # R8u (the S5i check), about 2 min
python3 experiments/S5p_independent/s5p_independent_check.py --run results/S5u_each_<stamp>   # R7u, about 9 min
python3 experiments/S5u_relaxed_leakage.py screen-check --run results/S5u_each_<stamp>        # R10u, about 12 min
python3 experiments/S5a_independent/s5a_independent_check.py --run results/S5u_each_<stamp>/sel/s5a   # R11u, about 8 min
python3 experiments/S5v_relaxed_leak_accuracy.py init [--smoke]           # prints results/S5v_each_<stamp>; R4v
python3 experiments/S5v_relaxed_leak_accuracy.py run --run results/S5v_each_<stamp> --budget-min 70   # one segment; repeat until complete (168 jobs, two workers; about 107 s per job and 2.5 h in all when nothing else runs)
python3 experiments/S5v_relaxed_leak_accuracy.py decide --run results/S5v_each_<stamp>
python3 experiments/S5v_independent/s5v_independent_check.py --run results/S5v_each_<stamp>   # R3v (seeded sample) and R5v, about 2 min; prints the options of the two further runs
python3 experiments/S5v_independent/s5v_independent_check.py --run results/S5v_each_<stamp> --names <new conditions, printed by the check> --out results/S5v_each_<stamp>/independent_check_new.json   # R3v on every condition that S5o did not evaluate, about 2 min
python3 experiments/S5v_independent/s5v_independent_check.py --run results/S5v_each_<stamp> --names <names printed by the check> --all-units --out results/S5v_each_<stamp>/independent_check_extended.json   # extended R3v, about 21 min
python3 experiments/S5w_limit_reading.py run                                           # prints results/S5w_<stamp>; R0w, R1w, R2w, R4w; about a second
python3 experiments/S5w_independent/s5w_limit_check.py --run results/S5w_<stamp>         # R3w, under a second
python3 experiments/S5x_replica_area.py                                                 # prints results/S5x_<stamp>; R0x-R3x, R5x; about a minute
python3 experiments/S5x_independent/s5x_replica_check.py --run results/S5x_<stamp>      # R4x, about 25 s
python3 experiments/S5y_table_read.py                                                   # prints results/S5y_<stamp>; R0y-R3y, R5y; 144 ngspice transients, about 8 min
python3 experiments/S5y_independent/s5y_read_check.py --run results/S5y_<stamp>         # R4y, its own 144 transients, about 9 min
python3 experiments/S6a_segmented_rows.py init [--smoke]                               # prints results/S6a_<stamp>; R0s
python3 experiments/S6a_segmented_rows.py run --run results/S6a_<stamp> --budget-min 70   # one segment; repeat until complete (6 transient jobs and 255 jobs, two workers; about 3.5 h in all)
python3 experiments/S6a_segmented_rows.py decide --run results/S6a_<stamp>
python3 experiments/S6a_independent/s6a_independent_check.py --run results/S6a_<stamp>    # R3s, about 4 min
python3 experiments/S6b_postlayout_mc.py init [--smoke]                                # prints results/S6b_<stamp>
python3 experiments/S6b_postlayout_mc.py run --run results/S6b_<stamp> --budget-min 90    # one segment; repeat until complete (39 cases, two workers; about 10 min per case)
python3 experiments/S6b_postlayout_mc.py decide --run results/S6b_<stamp>
python3 experiments/S6b_independent/s6b_independent_check.py --run results/S6b_<stamp>     # R4b, about 2 min
python3 experiments/S6c_stored_wildcards.py init [--smoke]                             # prints results/S6c_<stamp>; R0c
python3 experiments/S6c_stored_wildcards.py run --run results/S6c_<stamp> --budget-min 100  # one segment; repeat until complete (30 jobs, two workers; about 5 to 10 min per job)
python3 experiments/S6c_stored_wildcards.py decide --run results/S6c_<stamp>
python3 experiments/S6c_independent/s6c_independent_check.py --run results/S6c_<stamp>     # R3c, about 4 min
python3 experiments/S6d_space.py init [--smoke]                                       # prints results/S6d_space_<stamp>
python3 experiments/S6d_space.py run --run results/S6d_space_<stamp> --budget-min 100    # one segment; repeat until complete (15 corners and supplies, two workers; about 11 h in all)
python3 experiments/S6d_space.py check --run results/S6d_space_<stamp>                   # R1d, R2d, R7d
python3 experiments/S6d_selection.py init --baseline uniform --form each --space results/S6d_space_<stamp>   # or decoupled, life; prints results/S6d_<baseline>_<form>_<stamp>
python3 experiments/S6d_selection.py advance --run results/S6d_uniform_each_<stamp> --budget-min 100   # one segment; repeat until confirmed
python3 experiments/S6d_selection.py screen-check --run results/S6d_uniform_each_<stamp> # R10p, about 20 min
python3 experiments/S6d_selection.py decide --run results/S6d_uniform_each_<stamp>
python3 experiments/S6d_independent/s6d_independent_check.py --space results/S6d_space_<stamp> --out results/S6d_space_<stamp>/independent_check.json   # R3d, part A; the same with a folder of S6j (R4j), 20 to 30 min
python3 experiments/S6d_independent/s6d_independent_check.py --selection results/S6d_uniform_each_<stamp> --out results/S6d_uniform_each_<stamp>/independent_check.json   # R3d, part B, 15 to 30 min
python3 experiments/S6j_space.py init [--after results/S6j_space_<stamp>]                # prints results/S6j_space_<stamp>; --after: the rows that the wide screen adds
python3 experiments/S6j_space.py run --run results/S6j_space_<stamp> --budget-min 100    # one segment; repeat until complete
python3 experiments/S6j_space.py check --run results/S6j_space_<stamp>                   # R1j, R2j
python3 experiments/S6d_selection.py init --baseline uniform --form each --space results/S6d_space_<stamp> --fine results/S6j_space_<stamp> --static-energy tolerance --records-from results/S6d_uniform_each_<stamp>   # selection with the finer dividers, static energy within 5 % (strict, the default: not above that of the baseline)
python3 experiments/S6d_selection.py follow-up --run results/S6d_uniform_each_<stamp> --postlayout results/S6h_<stamp>   # a further round without the cells above their limit after extraction; prints the new folder, then advance, screen-check and decide as above
python3 experiments/S6d_selection.py init --baseline uniform --form life --space results/S6d_space_<stamp> --fine results/S6j_space_<stamp> --static-energy tolerance --records-from results/S6d_uniform_each_<stamp> --records-from results/S6d_decoupled_each_<stamp> --exclusions-from results/S6d_uniform_each_<stamp>   # the form life, with the records and exclusions of the final selections (amendment 5)
python3 experiments/S6e_lines_references.py init --selection results/S6d_uniform_each_<stamp> --selection results/S6d_decoupled_each_<stamp> --layouts results/S6d_uniform_each_<stamp>/sel --layouts results/S6d_decoupled_each_<stamp>/sel   # prints results/S6e_<stamp>; every chosen pair; --pairs typical for the first run
python3 experiments/S6e_lines_references.py run --run results/S6e_<stamp> --workers 2 --budget-min 100   # one segment; repeat until complete
python3 experiments/S6e_lines_references.py decide --run results/S6e_<stamp>
python3 experiments/S6e_independent/s6e_independent_check.py --run results/S6e_<stamp>
python3 experiments/S6f_common_area.py --selection results/S6d_uniform_each_<stamp> --selection results/S6d_decoupled_each_<stamp> --nproc 2   # prints results/S6f_<stamp>
python3 experiments/S6f_independent/s6f_independent_check.py --run results/S6f_<stamp>
python3 experiments/S6g_forests.py init --selection results/S6d_uniform_each_<stamp> --selection results/S6d_decoupled_each_<stamp> --pairs all  # prints results/S6g_<stamp>; --pairs typical for the first run
python3 experiments/S6g_forests.py take-over --run results/S6g_<stamp> --source results/S6g_<earlier stamp>  # jobs, pools and instruments that are the same in earlier runs
python3 experiments/S6g_forests.py run --run results/S6g_<stamp> --budget-min 100        # one segment; repeat until complete
python3 experiments/S6g_forests.py decide --run results/S6g_<stamp>
python3 experiments/S6g_independent/s6g_independent_check.py --run results/S6g_<stamp>
python3 experiments/S6h_postlayout_mc.py init --selection results/S6d_uniform_each_<stamp> --pairs all  # prints results/S6h_<stamp>; --pairs typical for the first runs
python3 experiments/S6h_postlayout_mc.py take-over --run results/S6h_<stamp> --source results/S6h_<earlier stamp>  # cases that are the same in earlier runs
python3 experiments/S6h_postlayout_mc.py run --run results/S6h_<stamp> --budget-min 100    # one segment; repeat until complete
python3 experiments/S6h_postlayout_mc.py decide --run results/S6h_<stamp>
python3 experiments/S6h_independent/s6h_independent_check.py --run results/S6h_<stamp>
python3 experiments/S6i_new_instances.py init --selection results/S6d_uniform_each_<stamp> --selection results/S6d_decoupled_each_<stamp> --pairs all  # prints results/S6i_<stamp>; --pairs typical for the first runs
python3 experiments/S6i_new_instances.py take-over --run results/S6i_<stamp> --source results/S6i_<earlier stamp>  # pools that are the same in earlier runs; S6e has the same command
python3 experiments/S6i_new_instances.py run --run results/S6i_<stamp> --budget-min 100    # one segment; repeat until complete
python3 experiments/S6i_new_instances.py decide --run results/S6i_<stamp>
python3 experiments/S6i_independent/s6i_independent_check.py --run results/S6i_<stamp>
python3 experiments/S6k_tolerance.py run [--run results/S6k_<stamp>]                     # prints results/S6k_<stamp>; about 3 h; --run goes on with a run that was stopped
python3 experiments/S6k_tolerance.py decide --run results/S6k_<stamp>                     # the reading again from the files of the run; seconds
python3 experiments/S6k_independent/s6k_independent_check.py --run results/S6k_<stamp> --sample 40   # R4k, about 40 min
python3 experiments/S5p_posthoc_pairs.py                                                # post hoc, prints results/S5p_posthoc_pairs_<stamp>; seconds
python3 experiments/S5a_posthoc_dl_charge.py                                            # post hoc, prints results/S5a_posthoc_dl_charge_<stamp>; seconds
python3 experiments/S5a_posthoc_waveforms.py                                            # post hoc, prints results/S5a_posthoc_waveforms_<stamp>; ngspice
python3 experiments/S6d_posthoc_pairs.py                                                # post hoc, prints results/S6d_posthoc_pairs_<stamp>; seconds
python3 experiments/S6d_posthoc_waveforms.py                                            # post hoc, prints results/S6d_posthoc_waveforms_<stamp>; ngspice
```

`select` can be started again on the same folder; it reuses the energies and Monte Carlo records stored there.

In `results/S5n_20261213_1926` the file `sel/edl.json` (147 MB, above the file-size limit of the repository host) is stored as `sel/edl.json.gz`. Restore it before running decide or the checks on that folder:

```bash
python3 -c "import gzip, shutil; shutil.copyfileobj(gzip.open('results/S5n_20261213_1926/sel/edl.json.gz'), open('results/S5n_20261213_1926/sel/edl.json', 'wb'))"
```

The same holds for `sel/edl.json` of `results/S5u_each_20261218_1321` and `sel_smoke/edl.json` of `results/S5u_each_20261218_1225_smoke`:

```bash
python3 -c "import gzip, shutil; shutil.copyfileobj(gzip.open('results/S5u_each_20261218_1321/sel/edl.json.gz'), open('results/S5u_each_20261218_1321/sel/edl.json', 'wb'))"
python3 -c "import gzip, shutil; shutil.copyfileobj(gzip.open('results/S5u_each_20261218_1225_smoke/sel_smoke/edl.json.gz'), open('results/S5u_each_20261218_1225_smoke/sel_smoke/edl.json', 'wb'))"
```

And for `sel/edl.json` of the selections of S6d from `S6d_uniform_each_20261226_1500` on, and `sel/range.json` of those with decoupled pull-downs of 2027:

```bash
python3 -c "import glob, gzip, shutil; [shutil.copyfileobj(gzip.open(p), open(p[:-3], 'wb')) for p in glob.glob('results/S6d_*/sel/*.json.gz')]"
```

The 138 read-point instruments of S5r (1.6 GB; `results/S5r_pools_20261217/instruments` and `results/S5r_20261217_0952/instruments`) are not in the repository history. They are attached to the release `s5r-instruments` (https://github.com/jixiangkid77/PCM_aCAM/releases/tag/s5r-instruments) as six archives; unpacked in the workspace folder, the archives restore the two folders. `decide` and the independent check of S5r, and S6a, read the instruments, and the job records name each file with its hash; the release text gives the SHA-256 of each archive.

`S4s_posthoc_checks.py` and `S4s_posthoc_pins_cuts.py` read only the `cells/` folder of a run and write `posthoc_checks/` or `posthoc_pins_cuts/` into it; they stop if that folder exists, hence the copies. S4s runs on Linux (magic and netgen).

## Data

The five datasets are loaded at run time: iris, wine, breast cancer (Wisconsin, diagnostic) and digits as shipped with scikit-learn, and a synthetic set from `sklearn.datasets.make_classification` (parameters in the plans and in `src/pcm_acam/trees.py`). No data file is included.

## What is not here

- No measured device or chip data. In E0.1, E0.2 and E4 the PCM follows the AIHWKit PCM model (programming noise, drift with a state-dependent exponent, read noise); E1-E3c use a uniform drift factor (exponent 0.049) with ideal tracking. In SPICE the PCM is a linear conductance, or a sinh-type element in E3a.
- Transistors are the sky130 models, with the PDK's mismatch model in E1-E3b and E4 (E3c and E6 use nominal devices); the cells are laid out in S4s, S4x, S5e and S5f (the PCM devices are not drawn) and extracted with their parasitics from S5a on; the steps before S5a have no layout and no parasitic extraction (no source and drain diffusion geometry in the simulations; E6 adds an assumed capacitance at the divider node). The match line is a lumped capacitance, and no array is laid out. Converters, adjustable supplies, look-up tables and the replica readout are not designed at transistor level: E6 counts them, S5c-S5f take the table as the area of its flip-flops, and S5g gives area intervals from standard-cell netlists of the table (with write decoder and read multiplexer, not placed or routed) and from the outline of a published DAC layout.
- Temperature enters only through the transistor models (E2: −40 and 85 °C; the PVT points of S4h-S4r; programming and read at different temperatures in S4p-S4w); the PCM model has no temperature dependence, except the device-to-device spread of the activation energy added as an untracked error in S4t.
- The PCM read nonlinearity is studied in E3a and in the nonlinear-read groups of S4h-S4r; E4 uses a linear read characteristic.

## License

My code and records are under the MIT License (`LICENSE`). `third_party/` holds subsets of the SkyWater sky130 device models (modified, except the pfet_01v8_hvt files), unmodified layout views and two unmodified transistor netlists of sky130 standard cells, the unmodified layout view of a published sky130 8-bit resistor DAC and the sky130A technology file of magic from open_pdks with its conditional blocks resolved, all under the Apache License 2.0, and `src/pcm_acam/pcm_model.py` transcribes formulas and constants of IBM AIHWKit (MIT License); see `THIRD_PARTY_NOTICES.md`.

## References

The plans name the sources of individual parameters; the main ones:

- C. Li et al., "Analog content-addressable memories with memristors," *Nat. Commun.*, vol. 11, 1638, 2020, doi: [10.1038/s41467-020-15254-4](https://doi.org/10.1038/s41467-020-15254-4).
- G. Pedretti et al., "Tree-based machine learning performed in-memory with memristive analog CAM," *Nat. Commun.*, vol. 12, 5806, 2021, doi: [10.1038/s41467-021-25873-0](https://doi.org/10.1038/s41467-021-25873-0).
- S. R. Nandakumar et al., "Phase-change memory models for deep learning training and inference," in *Proc. IEEE ICECS*, 2019, pp. 727-730, doi: [10.1109/ICECS46596.2019.8964852](https://doi.org/10.1109/ICECS46596.2019.8964852).
- M. J. Rasch et al., "A flexible and fast PyTorch toolkit for simulating training and inference on analog crossbar arrays," in *Proc. IEEE AICAS*, 2021, doi: [10.1109/AICAS51828.2021.9458494](https://doi.org/10.1109/AICAS51828.2021.9458494); AIHWKit: https://github.com/IBM/aihwkit
- SkyWater sky130 primitive device models: https://github.com/google/skywater-pdk-libs-sky130_fd_pr (commit f62031a1be9aefe902d6d54cddd6f59b57627436)
- ngspice: https://ngspice.sourceforge.io/
