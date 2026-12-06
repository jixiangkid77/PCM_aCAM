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
