# S6h protocol: Monte Carlo of the extracted final cells of S6d

Plan: `experiments/S6h_config.json`; code: `experiments/S6h_postlayout_mc.py`, which runs `S6b_postlayout_mc.py` unchanged except for the supply rule (`S6_replica_rule.py`).

## What is done
- The step of S6b for the final cells of the selections of S6d: same instances (1 to 100 of the pools, plus the nominal cell), batches, verify, read, transients and statistics.
- At the supply node with a nonlinear read, the branch supplies of the netlists and the pool evaluation use the replica voltage V*, a s(V*) = s(D), of S6d.
- A case that S6b holds with the same cell, temperature pair, read law and column, at the input remap or with the linear read, is taken from there.

## Criteria
- **Q1h, Q2h.** As Q1b and Q2b of S6b, per selection, over all its final cells: cases with an extracted error within 5 % of that of the pools on the same instances, and cells whose budget with the extracted error stays within its limit. A cell without a case is not held. **Q3h**: match-line decisions at ± 0.02 and ± 0.05 LSB as in Q3b. The labels are written only if the gate passes and every final cell has a case.

## Checks
- R1b, R2b, R3b and R5b of S6b, on the new cases; the inputs of R5b include the sign-off rounds of the selections.
- **R4h.** Independent check (`experiments/S6h_independent/`), written without reading the code of this step or of S6b.

## Not modelled
- As in S6b. The replica loop is ideal.

## Record (after the freeze)
