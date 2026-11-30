# P0d protocol: bias of the laws with a large Monte Carlo sample

Frozen before the Monte Carlo run. Plan: `experiments/P0d_config.json`; code: `experiments/P0d_predictor_bias.py`.

## Why
P0c ended WEAK by its frozen rule: the law-based co-design met every target in Monte Carlo (K1) and beat both the static-proxy designer (K3) and the Monte Carlo-in-the-loop designer (K4), but at 0.1 LSB it used 66 % more area than the Monte Carlo optimum (K2). The cause was the 5 % guard band, which I had set from the P0 draw, where the laws read low; in the P0c draw they read high. All conditions of one run share the same instances, so the sign of the deviation follows the draw. A 2000-instance sample separates a real bias from this noise.

## Plan
- Six designs (the three Monte Carlo optimum points of P0c, which are also the frozen P0 co-design points; the guarded 0.1 LSB point; a supply-node design with a large pull-down; the minimum-size design), both nodes, 2000 instances, new draws (stream 3), frozen E2 procedure.
- Bias b = pred/MC - 1; pooled over designs; 95 % bootstrap interval with the same resample of instances for all designs.
- Guard rule: no guard band if the interval of the pooled remap bias reaches -3 % or above; otherwise guard = 1 + lower end of that interval.
- The P0c decision is then re-evaluated with this guard, labelled as a second evaluation; the frozen P0c verdict (WEAK) is reported unchanged.

## Record (added after the run; the plan above is unchanged)
- plan results/P0d_20261125_0116; Monte Carlo results/P0dmc_predict_20261125_0116 and results/P0dmc_20261125_0116 (6 conditions x 2000 instances, 01:16-01:38 JST); E2 checks C1-C7 passed.
- Pooled bias: input remap +2.00 % [-1.22, +5.44]; supply -5.49 % [-9.29, -1.81].
- Guard band by the rule: 1.000 (no guard for the input remap).
- Second evaluation of P0c with this guard: the co-design point equals the Monte Carlo optimum O at 0.1, 0.2 and 0.3 LSB (area ratio 1.000); D1-D3 meet their targets at the upper end of the 95 % interval (0.0996, 0.1879, 0.2766 LSB).
- Observed (not part of the rule): the supply law reads 3-8 % low in all six designs; a supply-node design needs a guard of about 0.91 (1 + lower end of the pooled supply interval). None of the co-design points uses the supply node.
- Note: the bootstrap rms in analysis.json uses all finite pairs of the saved error arrays; compare.csv uses the valid pairs; they differ by at most 0.5 % here.
