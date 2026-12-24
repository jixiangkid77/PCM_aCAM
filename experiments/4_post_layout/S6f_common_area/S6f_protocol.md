# S6f protocol: the area that both designs share

Plan: `experiments/S6f_config.json`; code: `experiments/S6f_common_area.py` (it uses the array decisions of S5h, S5t and S5x unchanged). No simulation: areas, pairs and searches of the selections.

## Why
- The selections compare the six transistors of a cell. A cell also needs transistors that carry the programming currents of its two PCM devices. The divider cannot carry them, so both designs need the same ones, and the same area in both cells brings the ratio closer to one.
- An array holds converters and amplifiers that do not depend on the cell. S5g and S5x counted the periphery that differs between the two compensation nodes and the replica devices; a common block was only reported as a margin.

## What is done
- **Cells.** A write area of 0, 1, 2, 3, 4.5 and 6 um2 is added to both cells. For every scenario and target: the groups with a ratio at or below 0.70, 0.75, 0.80, 0.85 and 0.90, against the smallest baseline and against a baseline at the same node. For the pairs of the array choice: the distribution of the ratio, the distinct cells and pairs, and the write area at which a pair comes to 0.80.
- **Arrays.** The decision of S5h (co-design at or below 0.80 of the cheapest baseline over the whole range of the periphery) for every data set with the write area in every cell, and the largest common block, per cell of the array, at which a robust decision stays robust.

## Criteria (fixed before the run)
- **Q1f.** `HELD_TO_<w>` per scenario and target with at least 9 of 12 groups at or below 0.80 against the smallest baseline (both of them where they tie, as Q2d of S6d) and without a write area: the largest write area of the list up to which at least 9 of 12 stay at or below 0.80. `NOT_AT_0` where fewer than 9 meet it without a write area.
- Everything else is reported.

## Checks
- **R1f.** On the selections of S5p, without a write area, the decisions are those of S5t.
- **R2f.** The ratio of every pair from the areas used here equals the stored one (relative 1e-9).
- **R3f.** Independent check (`experiments/S6f_independent/`), written without reading the code of this step.

## Not modelled
- A layout of the write transistors, and different programming schemes of the two designs. Sharing of write transistors between cells.

## Record (after the freeze)
