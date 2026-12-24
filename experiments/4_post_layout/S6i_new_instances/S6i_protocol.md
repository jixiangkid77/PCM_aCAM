# S6i protocol: the final cells of S6d on new mismatch instances

Plan: `experiments/S6i_config.json`; code: `experiments/S6i_new_instances.py` (pool builder of S4q, evaluation of S5i, supply rule of S6d).

## Why
- From S5i on, a cell whose error in its device pool exceeds the budget is rejected, and the search takes the next one. All pools use the same 2000 draws. The pool that ends a search is then no longer an independent sample of the chosen cell, and its error is biased to the low side.

## What is done
- Every final cell gets pools of 2000 new instances (another base seed) at the temperature pair of its largest budget, for every column and target that a pair of the array choice uses. Error, compensation terms, drift factor and limit are those of the sign-off.

## Criteria (fixed before the run)
- **Q1i.** `HELD_<n>/<N>_CELLS`: cells whose budget on the new instances stays at or below its limit in all their uses. Reported with it: the cells whose 95 % interval (2000 resamples of the instances) lies above the limit, the largest budget, and the median ratio of new to old error for each design. A cell above its limit stays in the results and is named with the amount.

## Checks
- **R1i.** The evaluation on the old pools gives the stored sign-off errors (1e-9 LSB). R1q of S4q for every new pool.
- **R2i.** Independent check (`experiments/S6i_independent/`), written without reading the code of this step.

## Record (after the freeze)
