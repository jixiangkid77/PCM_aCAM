# P0 protocol: re-exposure-aware co-design probe

Frozen before the first full run. Machine-readable plan: `experiments/P0_config.json`; code: `experiments/P0_codesign_probe.py`.

## Question
The laws tell me which device each compensation node re-exposes: the input remap the divider (its change of relative current mismatch between I and aI), the supply node the pull-down (sigma_delta / D). If the node, the divider geometry, the pull-down size and D are chosen together with the laws as the cost model, does a one-year error target cost clearly less area than the usual remedy, uniform upsizing of the matching-critical devices, without spending more search energy?

## Design space
- M (co-design): divider W {0.42, 0.84, 1.68} um x L {0.15, 0.5, 1, 2, 4, 8} um; pull-down area factor k {1, 2, 4, 8, 16} at constant W/L; D {0.15, 0.2, 0.3} V; node {input remap, supply}. 270 designs x 2 nodes.
- B2 (uniform upsizing): divider and pull-down both scaled to W = 0.42 sqrt(k), L = 0.15 sqrt(k), k in {1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64}; D = 0.2 V; better node at each k.
- Reported only: B1 (minimum size), B2D (B2 with D free), B3 (node and D only, minimum size).
- tt, 27 C; lower-bound branch; uniform drift a(1 y) = 0.497 with perfect tracking; PDK mismatch in both devices.
- Feasibility: the E2 rule (nominal bound at 30 uS <= 1.75 V, input map finite on [-0.12, 1]); supply node also V_sw + D/a <= 1.75 V.

## Metrics
- Error: predicted rms after one year (law_predict.predict, setting pdk).
- Area (decision): layout proxy (L + 0.58)(W + 0.26) um^2 summed over divider and pull-down. Gate area and +1 / +3 um^2 overhead reported.
- Energy: static (mean bound current x V_SL x 331.1 ns, after one year, node-specific) plus data-line C_ox W L (1 V)^2, C_ox = 8.3 fF/um^2.

## Decision
- Targets r* = 0.1, 0.2, 0.3 LSB.
- For each target: B2 point = smallest-area B2 design meeting r*; M point = smallest-area M design meeting r* with energy <= that of the B2 point.
- GO1: M saves >= 30 % primary area at all three targets (a target that B2 cannot meet counts for M only if M meets it).
- GO2: the three M points (distinct designs) pass a 300-instance Monte Carlo check with the frozen E2 procedure (seed 20261125, stream 1): prediction for the chosen node within max(15 %, 0.02 LSB); all E2 checks C1-C7 pass. The B2 point at 0.2 LSB is simulated as a secondary check.
- GO = GO1 and GO2. NO-GO: the co-design is not claimed as a contribution; the paper keeps the analysis framing.

## Limitations stated in advance
- Area and energy are proxies, not layouts; the pull-down capacitance on node X (settling) and the PCM voltage are reported but not constrained.
- Lower branch only; one corner and temperature; uniform drift, no PCM noise. These are covered by later experiments (S1-S6), not by P0.

## Record (added after the run; the plan above is unchanged)
- Two pre-result corrections of experiments/P0_codesign_probe.py: the first two predict runs stopped while writing JSON (numpy bool and float types); the values were cast to Python types and the incomplete run folders were deleted. P0_config.json was not changed (sha256 b4daeae4...). Final code sha256 beb41425...
- Predict phase: results/P0_20261125_0024 (2026-11-25 00:24-00:25 JST, 49 s, 1239 device sweeps, 270 co-design points x 2 nodes).
- Monte Carlo: results/P0mc_predict_20261125_0025 and results/P0mc_20261125_0025 (00:25-00:28 JST), E2 checks C1-C7 passed.
- Decision: results/P0_20261125_0024/decision.json -> GO1 true (savings 67.5 / 40.8 / 35.7 % at 0.1 / 0.2 / 0.3 LSB), GO2 true (chosen-node deviations -4.1 / -3.8 / -4.4 %), GO.
- Observed after the run (not a criterion): all eight predictions are 2-11 % below the Monte Carlo rms; the M point for 0.1 LSB reaches 0.102 LSB in Monte Carlo. A design margin of about 5 % on the target is needed when the predictor is used for sizing.
