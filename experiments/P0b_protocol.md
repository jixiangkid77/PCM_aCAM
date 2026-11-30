# P0b protocol: robustness of the re-exposure-aware co-design

Frozen before any Monte Carlo run. Plan: `experiments/P0b_config.json`; code: `experiments/P0b_codesign_robustness.py`.

## Why
P0, P0c and P0d established the co-design at tt, 27 C, on the lower-bound branch. A design method must hold over process corners and temperature, and on the other branch of the cell.

## Part A: lower-bound branch over PVT
- The P0 space at 3 corners (tt, ss, ff) x 3 temperatures (-40, 27, 85 C), same area and energy models; energy cap evaluated at tt.
- Guards from P0d: none for the input remap, 0.91 for the supply node.
- M_tt: the tt-only choice (as in P0). M_wc: worst-case co-design, the smallest design whose largest prediction over the 9 PVT points meets r*.
- Monte Carlo (E2 procedure, 1000 instances, stream 4): every M_wc design at all 9 points; every M_tt that differs from M_wc at its worst point.
- A1: predictions within max(10 %, 0.02 LSB) of Monte Carlo for at least 90 % of the M_wc pairs (both nodes). A2: every M_wc meets r* (Monte Carlo <= 1.05 r*) at all 9 points. A3 (reported): does M_tt miss r* at its worst point; area cost of M_wc.

## Part B: upper-bound branch at tt
- E3b circuit (divider, inverter, pull-down); space: divider W x L as in P0, D 0.15/0.2/0.3 V, inverter INV_S or INV_M, two nodes; area includes the inverter and the pull-down.
- M_up: smallest design with prediction (with the guards) <= r*. O_up: smallest design meeting r* in Monte Carlo among M_up and every smaller design predicted within 1.25 r*.
- Monte Carlo: E3b procedure, 1000 instances, stream 5.
- B1: every M_up meets r* and its prediction is within max(10 %, 0.02 LSB). B2: A(M_up) <= 1.10 A(O_up).

## Decision
ROBUST if A1, A2, B1, B2 pass and all Monte Carlo checks pass; otherwise the failing part is reported and the claim is restricted to what passed.

## Limitations stated in advance
- Upper branch only at tt, 27 C (the model subset with pfet_01v8 is tt only).
- Drift exponent independent of temperature (PCM temperature effects belong to S6).
- The gain-stage cell is not part of P0b.

## Record (added after the run; the plan above is unchanged)
- One pre-result correction of experiments/P0b_codesign_robustness.py: the first plan run stopped with a KeyError (the selection key used energy_fJ, the merged PVT table stores energy_tt); fixed, the incomplete run folder deleted, final code sha256 bc1e65b5...
- Plan results/P0b_20261125_1614 (16:14-16:19 JST; 9 PVT points x 540 rows, 33 s each).
- Part B Monte Carlo results/P0bB_predict_20261125_1619, results/P0bB_20261125_1619 (4 conditions x 1000 instances); part A Monte Carlo results/P0bA_predict_20261125_1626, results/P0bA_20261125_1626 (30 conditions x 1000 instances, started 16:26 after a launch error in my shell command; the configuration was the frozen one). All checks passed.
- Decision results/P0b_20261125_1614/decision.json: A1 52/54 pairs (96.3 %; the two misses are the unused input-remap node of the supply design at ss -40 C and ff 27 C), A2 pass, B1 pass, B2 pass -> ROBUST.
- A3: the tt-only designs miss r* at ff 85 C (Monte Carlo 0.137, 0.222, 0.357 LSB for 0.1, 0.2, 0.3); the worst-case designs cost 1.71, 1.00 and 1.24 times their area (0.2 LSB: same geometry, D 0.3 instead of 0.15).
