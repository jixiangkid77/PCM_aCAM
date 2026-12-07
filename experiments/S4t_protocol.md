# S4t protocol: temperature sign-off with the device-to-device spread of the PCM activation energy

Frozen before the smoke run. The plan is `experiments/S4t_config.json` and the code is `experiments/S4t_pcm_temperature.py`. Everything else comes from S4q (`experiments/S4q_noniso.py`, run `results/S4q_20261202_2158`):
- the spaces (every candidate row at the 45 points and at the temperature pairs), the plan and the point tags;
- the energies and Monte Carlo records of S4q and of the runs S4q reuses;
- the Selector, Store, energy and Monte Carlo jobs, seeds and budgets logic.

## Why
S4q treats the PCM conductance and drift as temperature independent; only the transistors change with temperature. A PCM device follows an Arrhenius law, G(T) proportional to exp(-Ea/kT), and its activation energy Ea varies from device to device. Giannopoulos et al. (IEDM 2018) model Ea ~ N(0.2 eV, 15 meV) from measured devices and state that this spread cannot be compensated at array level.

In our cell:
- the factor common to all devices is taken into the replica estimate a_hat, like drift;
- a known dependence of the mean Ea on the level can be taken into the input map of the input remap;
- the device-to-device spread is tracked by no reference.

This experiment adds that spread to the S4q temperature sign-off and repeats the S4q selections.

## Model
- Read at temperature T_R after programming at T_P, device i has the relative conductance error zeta_i = -(sigma_Ea z_i / k)(1/T_R - 1/T_P), with z_i standard normal, independent of every transistor parameter and between devices.
- To first order the threshold error is dx = (G(theta)/dG) zeta_i, the gain-error form of S1, for both nodes and for the nonlinear reads (the conductance factor multiplies the PCM current at any voltage).
- Per level this adds (G(theta)/dG)^2 sigma_zeta^2 to the mean square of each bound. Every stored S4q error column is the maximum over the two bounds of the rms over the encoding's levels, and both bounds receive the same term, so

  e' = sqrt(e^2 + T_enc^2),  T_enc = 15 sigma_zeta rms_levels(G/dG),  sigma_zeta = (sigma_Ea / k) |1/T_R - 1/T_P|,

  with G = 2.5 + 20 theta uS, 16 levels for the W15 columns and 15 for the W14 columns.
- T_enc is zero where P and R have the same temperature. It does not change the clipping (which happens at verify) or the energy.

## What is done
1. **Grid.** sigma_Ea = 0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0 and 15 meV (15 meV: the literature value).
2. **Selections.** For every sigma, in increasing order, the S4q selections of the scenarios C (programmed at 27 C, read at -40, 27 and 85 C) and G (programmed and read at any of the three temperatures), for all S4q groups (W14 linear and nonlinear, W15 linear and nine nonlinear reads; 0.1, 0.2 and 0.3 LSB):
   - the S4q Selector on the errors e', unchanged: U at 1.10 g r*, M and Mplus at g r* within U's E';
   - clipping as S4q: model cutoff, Monte Carlo of threshold-verify programming in the band, with the stored records or new records with the S4q seeds;
   - the same selections with the clipping model alone (reported).
3. **Budgets.** At most 60 new Monte Carlo cell-points and 6000 new energy rows over the whole run. A sigma whose selection would exceed a budget stops with status budget_exceeded; its decided groups are reported and its pending groups are not decided; the next sigma continues with the records so far.
4. **Output.** For each sigma, scenario and group: status, U, M and Mplus with areas, ratios, binding pair, e' / limit and the PCM term at the binding pair.

## Predictions (analytic, before the run)
The PCM term alone reaches the limit at sigma_crit = limit / (15 rms_levels |1/T_R - 1/T_P| / k), at the scenario's worst pair (C: 27 -> -40 C; G: -40 <-> 85 C). Above it no row can meet the limit; below it the CMOS part keeps sqrt(limit^2 - T^2).

| sigma_crit (meV) | M, g = 1.00 | U, 1.10 |
|---|---|---|
| C, W14, 0.2 / 0.3 LSB | 1.82 / 2.74 | 2.01 / 3.01 |
| C, W15, 0.2 / 0.3 LSB | 1.72 / 2.58 | 1.90 / 2.84 |
| G, W14, 0.2 / 0.3 LSB | 1.17 / 1.75 | 1.28 / 1.92 |
| G, W15, 0.2 / 0.3 LSB | 1.10 / 1.65 | 1.21 / 1.82 |

Supply-node rows (g = 0.91) reach it 9 % earlier. The selections lose their last design before sigma_crit where the remaining CMOS budget is below the smallest error in the space. At 15 meV no 0.2 or 0.3 LSB group can have a design.

## Checks (gate)
- **R1t**: sigma 0 reproduces the S4q selections of C and G: status, U, M and Mplus of every group, with Monte Carlo.
- **R2t** (independent check, `experiments/S4t_independent/s4t_independent_check.py`, written from this protocol and the S4q file formats without reading `S4t_pcm_temperature.py`): T_enc recomputed for every temperature pair and column type; e' recomputed from the raw S4q space files for 500 sampled (row, pair, column) within 1e-12 relative.
- **R3t** (independent check): every decided U, M and Mplus at every sigma meets e' <= its limit at every error pair of its scenario, and its model clipping is at or below its family's cutoff, recomputed from the raw files.

The decisions are made only if R1t passes; they are final only if R2t and R3t pass.

## Criteria (0.2 and 0.3 LSB groups, Monte Carlo rule)
- **Q1t** (per scenario): DESIGNS_EXIST_UP_TO_<sigma>_<scn>, with <sigma> the largest grid value up to which every group has a U and an M; NO_DESIGN_AT_0_<scn> if sigma 0 already fails.
- **Q2t** (per scenario): ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_<scn> if at every sigma up to the Q1t value every group has M/U <= 0.80, except groups that already exceed 0.80 at sigma 0. Otherwise ADVANTAGE_FAILS_<scn>_<sigma:group:ratio,...>.
- **Q3t** (15 meV): NO_DESIGN_AT_LITERATURE_SPREAD_<scn> if no group has a U and an M; otherwise DESIGNS_AT_LITERATURE_SPREAD_<scn>_<groups>.
- **Q4t** (reported): per group, the largest sigma with a U and an M, against the predicted sigma_crit.
- **Reported**: the model-only selections; the 0.1 LSB groups; Mplus; the PCM term's share of the limit at each binding pair; new energies and Monte Carlo records.

## Not modelled
- Temperature dependence of the drift exponent.
- A level dependence of the mean Ea at the supply node (its single supply cannot follow it; the supply-node results are optimistic).
- Replica noise; a correlation of Ea with the conductance within a level.
- Device-pool confirmation of the new selections (S4q, S4r did it at sigma 0).
- The S4r follow-up exclusion.

## Record (after the freeze)

### Run
- Frozen 2026-12-07 06:09 JST: config a05a06d6, S4t_pcm_temperature.py 19b66cb6, protocol 771ebeb8; the S4q files as in S4q. All seven run_info files of the smoke and main runs carry the same 79 hashes.
- Before the freeze, the code was run once on the smoke settings in a scratch folder outside the repository (same result as the smoke run of record).
- Smoke run results/S4t_20261207_0609_smoke (sigma 0 and 1 meV, two groups, no new Monte Carlo): R1t passed; sigma 1 stopped at the Monte Carlo budget of the smoke settings as expected, so its labels are not interpreted.
- Main run results/S4t_20261207_0611, in two segments on the same folder:
  - Segment 1, 06:11:37-08:10: sigma 0, 0.25 and 0.5 decided. The background process reached its 2-hour limit in the first Monte Carlo round of sigma 0.75; no selections.json was written.
  - Segment 2 started at 15:22:50 (run_info_select_152250.json; a line in run.log marks it). It found the stored energies and Monte Carlo records and repeated sigma 0-0.5 without new jobs (1 s each), then decided sigma 0.75-15.
  - elapsed_s in selections.json counts from the segment-2 start.
  - In total 87 new energy rows and 212 new Monte Carlo records at 26 new cell-points (budget 60); no energy conflict, no duplicate record; no sigma reached a budget.
- Decide 16:29:40 (decision.json, table.json). Independent check 2026-12-07 on the main run (independent_check.json).

### Checks
- R1t passes: sigma 0 reproduces the S4q selections of C and G (72 selections; status, U, M and Mplus).
- R2t passes:
  - T_enc per meV: 27 <-> -40 C 0.10967 / 0.11607 LSB (15 / 16 levels); -40 <-> 85 C 0.17147 / 0.18148; 27 <-> 85 C 0.06180 / 0.06541.
  - e' recomputed in two ways for 500 sampled (row, pair, column) at the ten sigmas: largest relative deviation 4.0e-16.
- R3t passes: 724 decided selections, 2132 roles; the largest relative deviation of e'/limit from the stored binding value is 2.5e-16; no role above its limit or its clipping cutoff.
- With a sigma relabelled in a scratch copy, R3t reported 62 failures (fault test of the check).

### Decisions (0.2 and 0.3 LSB groups, Monte Carlo rule)
- Q1t_C DESIGNS_EXIST_UP_TO_1.5_C. Q1t_G DESIGNS_EXIST_UP_TO_0.75_G.
- Q2t_C ADVANTAGE_FAILS_C_1.25:W14|linear|0.2:0.846,1.5:W14|linear|0.2:0.846 (the W14 nonlinear group, same cells, also 0.846; the group that fails at sigma 0 is excluded by the rule). Q2t_G ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_G.
- Q3t_C NO_DESIGN_AT_LITERATURE_SPREAD_C. Q3t_G NO_DESIGN_AT_LITERATURE_SPREAD_G.
- Q4t, largest sigma with a U and an M, against the predicted sigma_crit (M, g = 1.00):
  - C: 1.5 meV at 0.2 LSB (sigma_crit 1.72-1.82); 2.0 meV at 0.3 LSB (2.58-2.74).
  - G: 1.0 meV at 0.2 LSB for W14 and 0.75 meV for W15 (1.10-1.17); 1.5 meV at 0.3 LSB (1.65-1.75).
  - 0.1 LSB (reported): C 0.5 meV; G only at sigma 0, two groups.

### Reported
- M/U of the 24 groups per scenario at 0.2 and 0.3 LSB:

| sigma_Ea (meV) | C, 0.2 LSB | C, 0.3 LSB | G, 0.2 LSB | G, 0.3 LSB |
|---|---|---|---|---|
| 0 | 0.469-0.956 (11/12 <= 0.80) | 0.689-0.705 | 0.304-0.500 | 0.381-0.516 |
| 0.25 | 0.453-0.956 (11/12) | 0.689-0.705 | 0.339-0.464 | 0.381-0.516 |
| 0.5 | 0.439-0.944 (11/12) | 0.689-0.705 | 0.321-0.552 | 0.381-0.500 |
| 0.75 | 0.399-0.557 | 0.689-0.705 | 0.396-0.524 | 0.345-0.489 |
| 1.0 | 0.542-0.557 | 0.689-0.692 | W14 0.813; W15 no M (U 83.0 um^2) | 0.386-0.478 |
| 1.25 | 0.542-0.846 (10/12) | 0.641-0.694 | no U | 0.331-0.497 |
| 1.5 | 0.767-0.846 (10/12) | 0.692-0.694 | no U | W14 0.456; W15 1.191 |
| 2.0 | no U | 0.623-0.697 | no U | no U |
| 3.0, 15 | no U | no U | no U | no U |

- Share of the M limit taken by the PCM term at M's binding pair: G 0.2 LSB 0.21-0.23 (0.25 meV) to 0.86 (1.0 meV); G 0.3 LSB 0.86-0.91 at 1.5 meV; C 0.2 LSB 0.82-0.87 at 1.5 meV.
- Where the PCM term takes more than about 0.8 of the limit, the co-design loses its advantage:
  - G at 0.2 LSB and 1.0 meV: W15 has a U (83.0 um^2) but no M; W14 0.813.
  - G at 0.3 LSB and 1.5 meV: W15 1.191 (M 59.4, U 49.8 um^2).
  - C at 0.2 LSB, 1.25 and 1.5 meV: W14 0.846.
  - The baseline's 10 % wider limit (1.10 g r*) is then the larger share of the remaining CMOS budget.
- The failing group of S4q (C, W14 nonlinear, 0.2 LSB, 0.956 at sigma 0) is 0.557 at 0.75 and 1.0 meV, where the PCM term makes the baseline larger, and 0.846 at 1.25 and 1.5 meV.
- The model-only selections give the same picture: C 23/24 groups <= 0.80 at 0-0.5 meV, 24/24 at 0.75-1.0, 22/24 at 1.25-1.5, 12/12 at 2.0; G 24/24 at 0-0.75 meV, 12/14 at 1.0, 12/12 at 1.25, 2/12 at 1.5.
- Post hoc (analytic): only sigma_Ea |1/T_R - 1/T_P| enters the PCM term, so at the literature spread of 15 meV the PCM term equals it at the largest sigma with designs when |1/T_R - 1/T_P| is 15 times smaller than in this grid.
  - C at 0.2 / 0.3 LSB: about 8-9 / 11-12 K between programming and read temperature around 27 C (1.5 and 2.0 meV over 27 -> -40 C).
  - G at 0.2 / 0.3 LSB: about 7 / 13-14 K (0.75 and 1.5 meV over -40 <-> 85 C).
  - The CMOS part at such small spans is smaller than at the grid's temperatures, so these spans are lower bounds.

### Limitations (as in the protocol)
- The level dependence of the mean Ea is not modelled at the supply node; all co-design cells selected here are at the input remap, and the supply-node baselines are therefore favoured.
- No device-pool confirmation of the new selections.
- No temperature dependence of the drift exponent.

### After the run (post hoc, not part of the plan)
- Tolerance to the spread at equal area (`S4t_posthoc_isoarea.py`, `posthoc_isoarea.json`):
  - For each group, the baseline of record U0 (sigma 0) sets the area and energy E'.
  - Candidates are the co-design cells that S4t selected at any sigma (all with the S4q clipping rule) that fit in that area and energy; the one tolerating the largest spread is taken.
  - Tolerance is continuous: the largest sigma_Ea with sqrt(e_p^2 + (sigma t_p)^2) <= limit at every error pair of the scenario.
  - U0 is evaluated at its own limit (1.10 g r*).
- Results at 0.2 and 0.3 LSB:
  - The co-design cell tolerates the larger spread in 38 of 48 groups: C 0.2 LSB 12/12 (1.17-5.6 times), G 0.2 LSB 12/12 (2.2-7.3), G 0.3 LSB 12/12 (2.3-4.9), C 0.3 LSB 2/12 (2.5 times for W14; the ten W15 groups 0.85 times, U0 2.37 meV against 2.00 meV).
  - Its area is 0.50-0.99 of U0's.
  - At 0.1 LSB: 14/14 groups (1.2-3.0 times).
- In temperature, at the literature spread of 15 meV:
  - The co-design cells allow about 7-9 K (0.2 LSB) and 11-13 K (0.3 LSB) between programming and read temperature around 27 C, cold side.
  - The baselines allow 0.9-4.1 K (0.2 LSB) and 2.8-13 K (0.3 LSB).
  - The CMOS errors are kept at the grid's temperatures, so these spans are lower bounds.
- Baseline nodes: 9 of the 62 U0 cells (0.1-0.3 LSB, both scenarios, groups with U and M at sigma 0) are at the supply node, which cannot follow a level dependence of the mean Ea; that dependence is not modelled.
