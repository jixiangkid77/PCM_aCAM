# S5c protocol: array-level area ratio of the final groups with the periphery that does not scale with the cell

Frozen before the run. Plan: `experiments/S5c_config.json`; code: `experiments/S5c_array.py`. Inputs, read only:
- S4x (run `results/S4x_20261208_1920`): the final C and G groups (selections signed off over the drift range) and their layout ratios;
- S4s (run `results/S4s_20261206_0117`) and S4x: cell layouts and areas;
- E6 (run `results/E6_20261024_1032`): the forest array sizes and the look-up-table area of the input remap (`overhead.csv`).

## Why
- The C and G area ratios are cell ratios. An array also has periphery that does not scale with the cell, which pulls the array ratio toward 1.
- The two compensation nodes do not need the same periphery: the input remap needs a rewritable look-up table from input codes to data-line codes; the supply node needs adjustable divider supplies instead.
- In several groups the baseline and the co-design use different nodes, so their periphery differs.

## Model
- Array of N cells, all of one design; cell area A = layout area of the clean cell (S4s/S4x `area_um2`; with taps reported).
- Periphery of a design: P = look-up-table area if its node is the input remap, else 0 (the adjustable supplies are not sized and counted as zero, which favours the supply node).
- Look-up table: the E6 size (2^8 entries x b_DL bits as sky130_fd_sc_hd__dfxtp_1 flip-flops), the smallest and largest E6 value. Two bounds on the number of copies:
  - shared: one table per array (inputs remapped one column at a time);
  - per feature column: one table per feature column (all columns remapped in parallel).
- r_eff = (N A_M + P_M) / (N A_U + P_U) for the five E6 datasets (N = mean rows x features).
- Periphery common to U and M (converters, drivers, sense amplifiers, precharge, replica read-out, control) is not sized. Its effect is reported through the break-even fraction: with P = f N A_U for both, r_eff <= 0.80 iff f <= f* = (0.80 - r) / 0.20.
- For groups with both designs at the input remap, the break-even array size N* = P / (f* A_U) for the shared table.

## Known before the freeze
- Program check: the code was run once in a scratch folder outside the repository. R1c and R2c passed.
  - The look-up table is 46.1-51.2 k um^2, against 19.5-52.7 um^2 per baseline cell.
  - In 3 C and 4 G groups the baseline uses the supply node and the co-design the input remap; for small arrays their array ratio exceeds 1.
  - With one table per feature column, no C group stays at or below 0.80 in any dataset.

## Checks
- **R1c**: the per-group ratio r from the cell areas equals the S4x layout_ratio within 1e-9.
- **R2c**: the cell counts and look-up-table areas are those of E6 overhead.csv (five datasets, two designs).
- **R3c** (independent check, `experiments/S5c_independent/s5c_independent_check.py`, written from this protocol and the plan without reading `S5c_array.py`): recomputes every r_eff, f* and N* within 1e-9 relative.

Decisions only if R1c and R2c pass; final only if R3c passes.

## Criteria
- **Q1c**: per set, table bound, table size and dataset, the number of groups with r_eff <= 0.80.
- **Q2c**: per set, the smallest f* over the groups with r <= 0.80: ARRAY_ADVANTAGE_UP_TO_f_<value>.
- **Reported**: per group r, r with taps, f*, N*, and r_eff for every dataset and bound; the share of the table in the U array.

## Not modelled
- Common periphery (only through f), the area of the adjustable supplies, an SRAM or computed remap instead of flip-flops, routing between cell and periphery, and energy and delay of the periphery.
- Arrays mixing designs, and re-selection with the periphery in the cost (a selection question, not done here).

## Record (after the freeze)

### Run
- Frozen at commit 40141a0; run `results/S5c_20261209_0025` (arithmetic on stored records only).
- Independent check written at commit 44c9102, without reading `S5c_array.py`.

### Checks
- R1c passes: the per-group ratio r equals the S4x layout ratio (largest deviation 0).
- R2c passes: five datasets and two table sizes from E6 overhead.csv.
- R3c passes (independent_check.json):
  - 48 groups and 5132 values compared, 1136 of them r, f*, N* and r_eff;
  - largest relative deviation 0;
  - the check failed as it should on a perturbed copy.

### Decisions
- Q1c (groups with r_eff <= 0.80; iris, wine, breast cancer, synthetic, digits; the two table sizes give the same counts except one G entry):

| set | table copies | iris | wine | breast cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | one shared table | 0/24 | 0/24 | 19/24 | 22/24 | 22/24 |
| C | one per feature column | 0/24 | 0/24 | 0/24 | 0/24 | 0/24 |
| G | one shared table | 9/24 | 20/24 | 22/24 | 24/24 | 24/24 |
| G | one per feature column | 0/24 | 0/24 | 0/24 | 11/24 | 9-10/24 |

- Q2c: ARRAY_ADVANTAGE_UP_TO_f_0.194 (C), ARRAY_ADVANTAGE_UP_TO_f_1.012 (G).

### Reported
- The flip-flop table is 46.1-51.2 k um^2, the area of about 900-2600 baseline cells.
- With both designs at the input remap and one shared table, the array ratio stays at or below 0.80 from N* cells:
  - C: 2.3 k-13.1 k cells;
  - G: 0.49 k-1.09 k cells.
- Mixed-node groups: in 3 C and 4 G groups the baseline uses the supply node and the co-design the input remap. Only the co-design then pays for a table, so for small arrays the array ratio exceeds 1 (iris: 2.7-6.0).
- Common periphery: the co-design keeps r_eff <= 0.80 while the common periphery is at most 0.194 (C) or 1.012 (G) times the baseline cell array.

### Limitations
- As in the protocol.
- The table is counted as flip-flops (an upper bound on its area); an SRAM or a computed remap would be smaller.
- The selection does not see the periphery. A periphery-aware selection would keep the baseline's node, or charge the table to the cost, in the mixed-node groups.

### Later note (2026-12-11)
- The limitation above calls the flip-flop table an upper bound. It is not: S5g builds the table with its write decoder and read multiplexer, and its interval (50.5-145.3 k um^2) lies above the flip-flop sum.
- The counts of Q1c are for the S4x cells, one table area and no area at the supply node. S5e and S5f repeat the selections; S5h gives the decisions that hold over the periphery intervals of S5g.
