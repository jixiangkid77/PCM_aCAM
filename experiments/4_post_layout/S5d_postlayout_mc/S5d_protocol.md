# S5d protocol: Monte Carlo of the extracted cells against the two-point model, and the match-line decision at the DC bound

Frozen before the smoke run. Plan: `experiments/S5d_config.json`; code: `experiments/S5d_mc.py`, with `S5_pex.py` (extraction, mismatch subcircuit) and `S5a_postlayout_ppa.py` (cell-level characterization, match-line method). Inputs, read only:
- S4v Part B (run `results/S4v_20261208_1431`): the group, its U and M and their binding pairs and drift factor;
- S4s / S4x: the layouts;
- the S4q models (`S4q_noniso.pair_values`) for the model values.

## Why
- The error models and their prospective validation use device-level sweeps of merged devices.
- The drawn cells differ from that in three ways:
  - devices are split into fingers (another model bin);
  - every device of the cell has mismatch at the same time;
  - the cell carries its layout parasitics.
- S5d repeats the threshold-verify Monte Carlo on the extracted cells of one final group and compares:
  - the full-cell DC bound error with the model;
  - the match-line decision at the DC bound with the DC bound itself.

## Design
- Group C W15|v1_b+0|0.2 (programmed at 27 C, 0.2 LSB):
  - U = U|dac_remap|0.3|48|INV_Sn2|2.9098|1.0392;
  - M = M|dac_remap|0.2|8|INV_Sn2|0.84|2 (S4x layout x03).
- Pairs: the S4v binding pair of each cell, each cell at both pairs (4 cases), a = a(1y) (the S4v range maximum of both):
  - U: ff 27 -> 85 C at 1.62 V;
  - M: sf 27 -> 85 C at 1.98 V.
- Instances: 100 plus the nominal instance, seed [2026, 12, 9, 5] (the dev runs used [2026, 12, 8, 5]).
  - One standard-normal draw per role (div_x, div_y, pd_lo, pd_up, inv_n, inv_p) and per parameter (vth0, toxe, voff, nfactor).
  - The fingers of a role share the draw divided by sqrt(fingers), so the PDK's slope / sqrt(l w) gives the shift of the merged device.
  - The same instance at P and R and in both pairs.
- Per instance, in the extracted cell:
  - switching points at P and at R (cell-level sweeps, as the S5a characterization);
  - threshold verify at P per level (G unbounded: no programming window);
  - read at R with a G, the nominal supplies and input map of R;
  - the bound of each branch from a data-line sweep of +-2 LSB around theta (2001 points), converted to the input by the inverse nominal map;
  - error = bound - theta in LSB.
- Model: per-level rms of the linear read from S4q pair_values, both branches. Monte Carlo: per-level rms over instances (including the mean), then the rms over levels, per branch.
- Transient (20 instances per case):
  - the match-line decision of the mismatched cell at its DC bound +- 0.02 and +- 0.05 LSB, each branch alone (lower: Y at VDD; upper: X at 0);
  - lumped line C_ML,row - C_ML,cell of the nominal cell (S5a method);
  - t_s from the nominal cell at V_sw,nom(R) in the same netlist;
  - mismatch if V_ML < VDD / 2 at t_s. Expected: outside the bound mismatch, inside match.

## Known before the freeze
- Program checks in a scratch folder outside the repository, each cell at its own pair.
- First run (4 instances, device-level characterization of the references): the nominal V_Y* of x03 differed from the merged-device value by 33 mV, because its inverter nMOS is drawn as two fingers (another model bin). The references are therefore taken from the extracted nominal cell (the S5a characterization was changed the same way); the merged-device values are reported.
- Second run (40 instances, final code):
  - R1d and R2d passed; Monte Carlo / model:
    - U (c41): lower 0.183 / 0.197, upper 0.168 / 0.203 LSB;
    - M (x03): lower 0.173 / 0.177, upper 0.147 / 0.182 LSB.
  - The lower branches agree. The upper Monte Carlo is 0.81-0.83 of the model, outside 15 % with 40 instances (sampling error about 11 %).
  - The criterion Q3d (model not below the Monte Carlo) was added after this run.
  - Transient decisions: 256 of 256 agree at 0.02 and at 0.05 LSB (2 instances per case).
  - A case with 40 instances took 255 s. The frozen runs use a new seed, so no main-run instance was seen before the freeze.

## Checks
- **R1d**: for the nominal instance, the switching points from the S5d sweeps equal the S5a characterization of the same cell within 1 mV at P and R, and a nominal read at P with a = 1 has every bound within 0.001 LSB of theta.
- **R2d**: at least 99 % of the instance-levels per (case, branch) have their bound inside the sweep window; the others are reported and excluded.
- **R3d** (independent check, `experiments/S5d_independent/s5d_independent_check.py`, written from this protocol and the plan without reading `S5d_mc.py`): instances 0-4, levels 0, 7 and 15, both branches, both cells at their own pair. The bound errors are re-simulated with its own netlists from the stored subcircuits and draws, within 0.002 LSB.

Decisions only if R1d and R2d pass; final only if R3d passes.

## Criteria
- **Q1d**: MODEL_AGREES_<n>/8, (cell, pair, branch) whose Monte Carlo rms over levels lies within max(15 %, 0.02 LSB) of the model (the tolerance of the prospective validation).
- **Q2d**: DECISION_AGREES_AT_<delta>_<k>/<K> for delta = 0.02 and 0.05 LSB.
- **Q3d**: MODEL_CONSERVATIVE_<n>/8, (cell, pair, branch) whose Monte Carlo rms is at most the model's plus max(15 %, 0.02 LSB): a sign-off model may overestimate, not underestimate.
- **Reported**:
  - per-level rms (Monte Carlo and model) and Monte Carlo means;
  - cell-level against merged-device switching points;
  - bounds outside the window;
  - decisions per level and branch.

## Not modelled
- The programming window (clipping); PCM programming noise and read noise; the PCM activation-energy spread.
- Wire resistance.
- Monte Carlo of the settling (S5a is nominal).
- Other groups.

## Record (after the freeze)

### Run
- Frozen at commit 40141a0; independent check at commit 44c9102, written without reading `S5d_mc.py`, `S5a_postlayout_ppa.py` or `S5_pex.py`.
- The draw layout (instances x 6 roles x 4 parameters in the role and key order of the plan, instance 0 nominal) was given to the checker in writing. It is the layout the plan's text describes.
- Smoke run `results/S5d_20261209_0142_smoke` (4 instances, the own pairs): R1d and R2d pass; decisions 256/256 at both deltas.
- Main run `results/S5d_20261209_0145` (01:45-02:57 JST, one worker): 4 cases with 100 instances, 80 transient jobs.

### Checks
- R1d passes:
  - the nominal switching points from the S5d sweeps equal the S5a characterization within 1.1e-16 V;
  - the nominal read at P with a = 1 is within 4.4e-5 LSB of theta.
- R2d passes: every bound found inside its window (100 %).
- R3d passes (independent_check.json): 60 values, largest deviation 3.3e-5 LSB (tolerance 0.002).

### Decisions
- Q1d: MODEL_AGREES_8/8. Monte Carlo / model rms over levels (LSB):

| cell | pair | lower | upper |
|---|---|---|---|
| U (c41) | ff 27->85 C, 1.62 V | 0.192 / 0.197 (0.98) | 0.205 / 0.203 (1.01) |
| U (c41) | sf 27->85 C, 1.98 V | 0.193 / 0.198 (0.98) | 0.204 / 0.202 (1.01) |
| M (x03) | ff 27->85 C, 1.62 V | 0.175 / 0.174 (1.01) | 0.190 / 0.180 (1.06) |
| M (x03) | sf 27->85 C, 1.98 V | 0.178 / 0.177 (1.00) | 0.193 / 0.182 (1.06) |

- Q2d: DECISION_AGREES_AT_0.02_5120/5120 and DECISION_AGREES_AT_0.05_5120/5120.
- Q3d: MODEL_CONSERVATIVE_8/8.

### Reported
- Per level, the Monte Carlo rms is within 7.1 % of the model at every level.
- Monte Carlo means are at most 0.046 LSB in magnitude.
- The 40-instance dev run (other seed) had the upper branch at 0.81-0.83 of the model. With 100 new instances it is 1.01-1.06, so the dev deviation was sampling.

### Limitations
- As in the protocol; one group, one drift factor.

### Later note (2026-12-11)
- The two cells of this step are also S5f cells, with the same binding pairs. They are 2 of the 51 S5f cells; no supply-node cell and no record that binds at a = 1 is covered.
