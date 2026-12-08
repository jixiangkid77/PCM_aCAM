# S5b protocol: first-order settling model from a DC operating point and small-signal poles, validated against S5a

Frozen together with S5a, before the S5a smoke run. Plan: `experiments/S5b_config.json`; code: `experiments/S5b_delay_model.py`; it reuses the S5a settings, netlists and extracted subcircuits through `S5a_postlayout_ppa.py`.

## Why
- The selection flow uses DC models only. If delay is to enter the selection, it needs a cost that does not require a transient per candidate.
- S5b predicts the settling time of each cell from:
  - one DC operating-point run;
  - three small-signal runs (driving-point impedance of X, Y and Z).
- It tests the prediction against the S5a transients, which it does not read until the predictions are written and hashed.

## Model
- Per level j (both bounds at j), at input theta, with the S5a settings (programming at P, read at R, drift factor a at the cell's node):
  - tau_n = 1 / (2 pi f3), f3 the -3 dB frequency of the driving-point impedance of node n (AC current into n, all sources held), for n = X, Y, Z;
  - dV0_n = |V_n(x_prev) - V_n(theta)| and h_n = |V_n(theta + 0.01 LSB) - V_n(theta - 0.01 LSB)| / 2, from DC;
  - t_n = tau_n ln(dV0_n / h_n) (0 if dV0_n <= h_n).
- Lower branch t_lo = t_X; upper branch t_up = max(t_Y, t_Z). Cell: the largest over levels, x_prev in {0, 1} and branches.
- Predict phase: writes predict.jsonl and its SHA-256 before the validate phase reads the S5a results.

## Known before the freeze
- Development on the S5a dev run (two cells, c03 and c29, at tt, both drift ends), in a scratch folder outside the repository.
- First form: one pole of the transfer DL -> node, on X and Z.
  - It missed the upper branch: Z stays at the rail while Y moves, and the inverter output then has its own slow pole.
  - About 10 of 64 poles were not found, because of feed-through.
- Second form: Y in place of Z. It underestimated U at high levels, where the inverter output pole dominates.
- Final form (above): driving-point poles of X, Y and Z, upper = max(t_Y, t_Z).
  - Predicted / S5a cell maxima 0.71-0.98 (4 of 4 within 1.5); the predicted and S5a settling-time ranking of M and U agree.
  - With t_up = t_Y + t_Z instead of the maximum: 1.23-1.77 (3 of 4).
  - After S5a moved to cell-level references (final code): 0.89-1.08, 4 of 4, ranking agrees.
- The lower node X settles 5-50 times later than t_X in S5a, because the upper output Z couples into X while Z moves. The model does not contain this coupling; in the dev run X settled before Z, so the cell maximum was set by Z.

## Checks
- **R1b**: the settings reproduce S5a: at theta the lower node equals V_sw(R) within 0.001 LSB in every job; the jobs (cells, conditions, drift factors) are those of S5a.
- **R2b**: every pole found inside the sweep (1 kHz-100 GHz); the low-frequency impedance flat within 1 % over the first decade.

Decisions only if R1b and R2b pass.

## Criteria
- **Q1b**: MODEL_WITHIN_FACTOR_1.5_<n>/<N>, (cell, condition, drift) with 1/1.5 <= predicted / S5a settling maximum <= 1.5.
- **Q2b**: RANK_AGREES_<n>/<m>, pairs whose S5a M/U settling ratio (largest over conditions and drift) lies outside [0.9, 1.1], and whose predicted ratio is on the same side of 1.
- **Reported**:
  - per case (level, x_prev, branch) the predicted and S5a times;
  - the ratio distribution;
  - the case that sets each maximum in the model and in S5a.

## Use
- Delay-constrained re-selection is done only by an amendment, and only if S5a shows a co-design cell slower than its baseline.
- Q1b and Q2b say whether this model may serve as the delay cost of such a selection.

## Not modelled
- Capacitive coupling between the branches inside the cell.
- Slewing.
- Programming of the two bounds at different levels.

## Record (after the freeze)

### Run
- Frozen at commit 40141a0 with S5a.
- Predictions `results/S5b_20261209_0131`, written and hashed before the S5a results were read (192 jobs).
- Validation: R1b passed and R2b failed. Every pole was found, but the low-frequency impedance fell by up to 2.2 % over the first decade, because the slow baseline poles at ss -40 C lie near 50 kHz.
  - Labels if the gate had passed: 177/192 within 1.5, ranking 14/15.
- Amendment 1 (`experiments/S5b_amendment_1.json`, commit 5841cb6): sweep from 10 Hz, everything else unchanged.
  - Predictions repeated in `results/S5b_20261209_0300` (written and hashed before validation).
  - The S5a results, including amendment 1 of S5a, were known at that point; the model and rule were not changed.

### Checks (amendment 1)
- R1b passes: lower node at theta within 4.9e-5 LSB of V_sw(R) in every job; same jobs as S5a.
- R2b passes.

### Decisions
- Q1b: MODEL_WITHIN_FACTOR_1.5_179/192 (predicted / S5a settling maximum 0.58-2.25, median 0.96).
- Q2b: RANK_AGREES_14/15.

### Reported
- All 13 misses are baseline cells:
  - 8 over-predictions at tt and ff, 1.54-2.25 (mostly the level-0 upper case);
  - 5 under-predictions, 0.58-0.66 (three of them at ss -40 C, level 14).
- Every co-design cell is within 1.5.
- The disagreeing pair is p06 (S5a M/U 0.84, predicted 1.06).
- The model reproduces the microsecond settling of the cold slow corner, from the inverter-output pole of Z (tau 1-3 us).

### Use
- The model qualifies as a first-order delay cost: 93 % of the maxima within 1.5, and the M/U direction right in 14 of 15 pairs.
- A delay-constrained re-selection is not part of this record; see S5a for the pairs where the co-design is slower.
