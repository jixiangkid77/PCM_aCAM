# S6f protocol: write path, and the area that both designs share

Plan: `experiments/S6f_config.json`; code: `experiments/S6f_common_area.py`, `experiments/S6f_write_cells.py` (placement of a cell with its write transistors, with the generator of S4s). It uses the array decisions of S5h, S5t and S5x unchanged. Areas, pairs and searches of the selections; the only simulation is the drive current of single transistors.

## Why
- The selections compare the six transistors of a cell for the search. In a 6T2M cell the PCM of a branch is also programmed through its divider, with the data line at VDD (the write operation of the first 6T2M cell, Li et al., Nat. Commun. 11, 1638, 2020). A long, narrow divider delivers less current than a short, wide one. If the programming current is higher than the divider delivers, the cell needs a transistor in parallel, and the co-design cell needs it at a lower current than the baseline.
- With write transistors apart from the divider in both designs, the same area enters both cells and brings the ratio closer to one.
- An array holds converters and amplifiers that do not depend on the cell. S5g and S5x counted the periphery that differs between the two compensation nodes and the replica devices; a common block was only reported as a margin.

## What is done
- **Write path.** Current of the divider of every cell with the gate at VDD and VDD / 2 across it, at tt, 27 °C, 1.8 V and at ss, 85 °C, 1.62 V. For programming currents of 50, 100, 150, 200, 300, 360, 400 and 600 uA per PCM device: where the divider delivers less, the cell gets the smaller of two areas, in both designs. (1) A transistor of L = 0.15 um in parallel for both devices, the smallest width of the list (from 0.42 um) that delivers the rest; it has a gate line of its own, because on the data line it would conduct during the search. (2) A wider divider, up to 1.5 times. This is a lower bound for the cell: its error is not signed off again.
- **Placement.** The cell is placed again, over all orders and folds, with the two write transistors as a fourth block of the nMOS band; the added area is the difference to the placement without them. In the generator every nMOS block stands on the ground rail (`row`). With `above`, they may also stand above another block, at any x of the 5 nm grid, with the pMOS at the positions of the generator; no such cell is routed, so the area of a drawn cell lies between the two.
- **Reference currents.** 360 and 400 uA, the RESET pulses on a 90 nm chip with mushroom cells of doped Ge2Sb2Te5 (Nandakumar et al., arXiv:2001.11773, methods), whose access transistors had 2.75 V at the gate. The write has to work at both points of the drive current. The other currents show the range.
- **Common write area.** 0, 1, 2, 3, 4.5 and 6 um2 added to both cells.
- **Counts.** For both, for every scenario and target: the groups with a ratio at or below 0.70, 0.75, 0.80, 0.85 and 0.90, against the smallest baseline (the smallest with its added area) and against a baseline at the same node. For the pairs of the array choice: the distribution of the ratio, the distinct cells and pairs, and the common write area at which a pair comes to 0.80.
- **Arrays.** The decision of S5h (co-design at or below 0.80 of the cheapest baseline over the whole range of the periphery) for every data set with one shared table, with the common write area and with the write path of every programming current in every cell, and the largest common block, per cell of the array, at which a robust decision stays robust.
- The cells are those of S6d. A selection that knew the programming current could choose others.

## Criteria (fixed before the run)
- **Q1f.** `HELD_TO_<w>` per scenario and target: the largest common write area of the list up to which at least 9 of 12 groups stay at or below 0.80 against the smallest baseline (both of them where they tie, as Q2d of S6d). `NOT_HELD` where fewer than 9 meet it without a write area.
- **Q2f.** `HELD_TO_<I>` in the same way over the programming currents, per point of the drive current and per placement; `NOT_HELD` where fewer than 9 groups meet it at 50 uA. The count at every current is given with it, because it does not fall steadily: between about 100 uA and the current at which the dividers of the baselines run out (about 350 uA at tt, 200 uA at ss) only the co-design cells need more area.

## Checks
- **R1f.** On the selections of S5p, without a write area, the decisions are those of S5t.
- **R2f.** The ratio of every pair from the areas used here equals the stored one (relative 1e-9).
- **R4f.** The placement without write transistors is the smallest placement of the layout search of every cell. The drawn cell is larger (reported) where that placement failed the design rules.
- **R3f.** Independent check (`experiments/S6f_independent/`), written without reading the code of this step.

## Known before the freeze
- Run on the pairs of S5p (form `each`): the dividers of the baselines deliver 305 to 410 uA at tt (179 to 236 uA at ss) and those of the co-design cells 26 to 99 uA (12 to 54 uA). With the write path at 150 uA and more the median ratio of the pairs is 0.67 to 0.73, and the groups at or below 0.80 against the smallest baseline are 21 of 48 (`row`) or 30 (`above`), 37 without it (ties count for both baselines). The groups that fall away had a ratio of 0.778 or 0.794 before.
- A first version of this protocol said that the divider cannot carry a programming current in either design. The independent check showed that this holds for the co-design cells only; the write path was added for that reason (2026-12-24, 20:40 JST, before the selections of S6d). The added area was first the footprint of the transistors times 1.5; a placement showed 1.3 to 5.2 um2 instead of 1.5 um2, so every cell is placed with them (2026-12-25, 00:30 JST). Baselines that miss a current by a few per cent had got two transistors, and write transistors above other blocks were not considered; both were added at 01:40 JST. All of this was before the selections of S6d.

## Not modelled
- The routing of the write transistors, their gate line and the capacitance that they add to X and Y; sharing of write transistors between cells; gates above VDD; the voltage that the PCM needs. The programming current of a device in this process: no value is known, the reference is that of another chip.

## Record (after the freeze)
