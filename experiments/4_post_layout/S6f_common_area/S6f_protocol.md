# S6f protocol: write path, and the area that both designs share

Plan: `experiments/S6f_config.json`; code: `experiments/S6f_common_area.py` (it uses the array decisions of S5h, S5t and S5x unchanged). Areas, pairs and searches of the selections; the only simulation is the drive current of single transistors.

## Why
- The selections compare the six transistors of a cell for the search. In a 6T2M cell the PCM of a branch is also programmed through its divider, with the data line at VDD (the write operation of the first 6T2M cell, Li et al., Nat. Commun. 11, 1638, 2020). A long, narrow divider delivers less current than a short, wide one. If the programming current is higher than the divider delivers, the cell needs a transistor in parallel, and the co-design cell needs it at a lower current than the baseline.
- With write transistors apart from the divider in both designs, the same area enters both cells and brings the ratio closer to one.
- An array holds converters and amplifiers that do not depend on the cell. S5g and S5x counted the periphery that differs between the two compensation nodes and the replica devices; a common block was only reported as a margin.

## What is done
- **Write path.** Current of the divider of every cell with the gate at VDD and VDD / 2 across it, at tt, 27 °C, 1.8 V and at ss, 85 °C, 1.62 V. For programming currents of 50, 100, 150, 200, 300, 400 and 600 uA per PCM device: where the divider delivers less, a transistor of L = 0.15 um (W from 0.42 um) in parallel adds the rest, for both devices of the cell. Its area is the footprint, (L + 0.58)(W + 0.26) um2, times 1.5, the ratio of drawn area to footprint of the co-design cells.
- **Common write area.** 0, 1, 2, 3, 4.5 and 6 um2 added to both cells.
- **Counts.** For both, for every scenario and target: the groups with a ratio at or below 0.70, 0.75, 0.80, 0.85 and 0.90, against the smallest baseline (the smallest with its added area) and against a baseline at the same node. For the pairs of the array choice: the distribution of the ratio, the distinct cells and pairs, and the common write area at which a pair comes to 0.80.
- **Arrays.** The decision of S5h (co-design at or below 0.80 of the cheapest baseline over the whole range of the periphery) for every data set with one shared table, with the common write area in every cell, and the largest common block, per cell of the array, at which a robust decision stays robust.
- The cells are those of S6d. A selection that knew the programming current could choose others.

## Criteria (fixed before the run)
- **Q1f.** `HELD_TO_<w>` per scenario and target: the largest common write area of the list up to which at least 9 of 12 groups stay at or below 0.80 against the smallest baseline (both of them where they tie, as Q2d of S6d). `NOT_HELD` where fewer than 9 meet it without a write area.
- **Q2f.** `HELD_TO_<I>` in the same way over the programming currents, per point of the drive current; `NOT_HELD` where fewer than 9 groups meet it at 50 uA.

## Checks
- **R1f.** On the selections of S5p, without a write area, the decisions are those of S5t.
- **R2f.** The ratio of every pair from the areas used here equals the stored one (relative 1e-9).
- **R3f.** Independent check (`experiments/S6f_independent/`), written without reading the code of this step.

## Known before the freeze
- Run on the pairs of S5p (form `each`): the dividers of the baselines deliver 305 to 410 uA at tt and those of the co-design cells 26 to 99 uA. With the write path up to 200 uA the median ratio of the pairs goes from 0.672 to 0.716 (tt) and 0.735 (ss), and the groups at or below 0.80 against the smallest baseline from 40 to 21 of 48: 19 groups have a ratio between 0.77 and 0.80.
- A first version of this protocol said that the divider cannot carry a programming current in either design. The independent check showed that this holds for the co-design cells only; the write path was added for that reason (2026-12-24, 20:40 JST, before the selections of S6d).

## Not modelled
- A layout of the write transistors; sharing of write transistors between cells; gates above VDD; the voltage that the PCM needs. The programming current of the PCM itself: the list spans the range, it does not state a value.

## Record (after the freeze)
