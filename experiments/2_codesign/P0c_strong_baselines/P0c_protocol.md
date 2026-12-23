# P0c protocol: the co-design against the strongest baselines

Frozen before stage 1. Machine-readable plan: `experiments/P0c_config.json`; code: `experiments/P0c_strong_baselines.py`.

## Why
P0 compared the co-design with uniform upsizing, which is a weak opponent: a designer who knows analog matching would use long dividers anyway (Kinget 2005), and a careful designer would search with Monte Carlo. A post hoc check (results/P0_posthoc_static_20261125_0035) showed that the static mismatch ranks the divider geometries almost like the re-exposed error (rank correlation 0.95) but converts to it with a factor that varies about tenfold. P0c asks whether the laws still matter against these designers, and how far the law-based choice is from the Monte Carlo optimum.

## Contenders (same space, feasibility, area and energy models and energy cap as P0)
- Mg: law-based co-design with a 5 % guard band (predicted rms <= 0.95 r*).
- B4, static-proxy designer: same search and guard band, but the error is a static-mismatch proxy calibrated once on the minimum-size design with Monte Carlo (remap: absorbed input-referred divider mismatch; supply: sigma_delta/D).
- B5, Monte Carlo-in-the-loop designer: every design of two heuristic sub-spaces simulated (remap with W = 0.42 um, L 0.15-8 um, minimum pull-down; supply with minimum divider, pull-down x1-x16; D 0.15/0.2/0.3 in both), smallest passing design chosen.
- O, Monte Carlo reference optimum: smallest passing design among everything simulated, including every design smaller than Mg that the laws predict within 1.25 r*.

## Criteria
- K1: Mg meets r* in Monte Carlo at 0.1, 0.2 and 0.3 LSB.
- K2: A(Mg) <= 1.10 A(O) at all targets.
- K3: B4 misses r* by > 10 % or needs >= 20 % more area at one target or more, and never meets r* with >= 10 % less area than Mg.
- K4: A(Mg) <= A(B5) at all targets; Monte Carlo cost of B5 reported.
- STRONG = K1-K4; PARTIAL = K1 and K2 only (claim: same designs as a Monte Carlo search without the loop); WEAK = K1 or K2 fails (revise guard band or claim first).

## Limitations stated in advance
- O is a reference optimum within the simulated set, not over the whole space; designs predicted above 1.25 r* are not simulated.
- Same proxies and single corner as P0; corners, temperature and the upper branch follow in P0b.

## Record (added after the run; the plan above is unchanged)
- plan1 results/P0c_20261125_0046; stage 1 Monte Carlo results/P0c1_predict_20261125_0046 and results/P0c1_20261125_0046 (30 conditions); stage 2 results/P0c2_predict_20261125_0103 and results/P0c2_20261125_0104 (21 conditions); E2 checks C1-C7 passed in both.
- B4 calibration on B1: k_r 0.263 (Monte Carlo 0.812 LSB / absorbed 3.085 LSB), k_s 0.0054.
- Verdict by the frozen rule: WEAK (K1 pass, K2 fail at 0.1 LSB only: A(Mg) 5.53 vs A(O) 3.33 um^2; K3 pass: B4 misses all targets, Monte Carlo 0.178 / 0.363 / 0.486 LSB; K4 pass: B5 cannot reach 0.1 LSB in its sub-spaces, equal area at 0.2 (2.4 times the energy) and 0.3 LSB, 28 Monte Carlo conditions).
- Cause of the K2 failure: the 0.95 guard band. In this draw the laws read 1-11 % high, in the P0 draw 2-11 % low; the sign follows the shared draw. Followed up by P0d (2000 instances).
