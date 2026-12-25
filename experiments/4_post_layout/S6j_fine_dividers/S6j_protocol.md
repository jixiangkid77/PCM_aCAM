# S6j protocol: the co-design dividers in half steps, and the final selections

Plan: `experiments/S6j_config.json`; code: `experiments/S6j_space.py` (spaces, with the evaluation of `S6d_space.py`) and `experiments/S6d_selection.py` (selections, option `--fine`).

Inputs, read only: the spaces of S5m and S6d, and the records and pools of S5p and of the first selection of S6d.

## Why
- The two designs are sampled with different resolution. The baseline has 29 sizes, and from k = 16 up the area of its dividers grows by a factor of 1.1 to 1.25 from one to the next. The dividers of the co-design have W = 0.42, 0.84, 1.68 um and L = 0.5, 1, 2, 4, 8 um: one step in either doubles their area. Every search takes the smallest cell that meets the limit, so the co-design cell carries the larger rounding.
- It shows in the first selection of S6d (uniform baselines, form `each`; seen before this step was planned): in the groups G, W15, 0.2 LSB the baseline moves from 54.8 to 41.6 um2 with the replica rule, and the co-design cell stays at 42.6 um2, because the next smaller one of the grid (22.9 um2) misses the limit.
- The rounding belongs to neither design. With both sampled alike, the ratio of the areas is that of the designs.

## What is done
- **Spaces.** W = 0.42, 0.6, 0.84, 1.2, 1.68 um and L = 0.5, 0.7, 1, 1.4, 2, 2.8, 4, 5.6, 8 um: the old values and one between each two. Pull-down (k = 1, 2, 4, 8, 16), inverters, D and nodes stay; the pull-downs of the decoupled baselines have the same steps of 2. The step of the divider area is then about 1.4, still coarser than that of the baseline.
  - The new rows are evaluated as in S6d: replica rule at the supply node, two-point law at all pairs of -40, 27 and 85 °C, all corners and supplies, the same rule for dropping a row.
  - `screen` (config) leaves rows out before the run: those whose neighbours in the old grid all exceed 0.40 LSB at some corner and supply, and those with a footprint above 31 um2. 9000 rows, 1848 out for the footprint, 3119 for the error, 4033 to evaluate.
- **Selections.** The rule of S6d with the new rows added to the co-design family: baselines `uniform` and `decoupled`, each in the forms `each` and `life`. They take the place of the three selections of S6d that had not been started (S6d protocol, Amendment 1) and start from its records. The baselines do not depend on the co-design rows.
- The steps S6e to S6i take these selections.

## Criteria (fixed before the run)
- Q1d, Q2d and Q3d of S6d, unchanged, on the new selections.
- **Q1j.** For every group with a co-design cell in both, A(M fine) / A(M old) of the uniform selections of the form `each`: the median and the distribution. It is the rounding of the old grid.

## Checks
- **R1j.** For the new rows the two-point law at P = R equals the isothermal model in the linear columns (relative 1e-12).
- **R2j.** The screen: over the rows whose best neighbour lies between 0.32 and 0.40 LSB at a corner and supply, the smallest ratio of the error to that of the best neighbour; 0.40 LSB times the ratio is at least 0.33 LSB.
- **R3j.** In the selections, every baseline of the uniform form `each` is that of S6d, unless the pools of the run excluded it.
- **R4j.** Independent check (`experiments/S6d_independent/`, with the new rows).
- Reported: every chosen cell whose footprint comes within 10 % of the limit of the screen.
- Two workers, segments of at most 114 min.

## Amendment 1 (2026-12-25, 15:05 JST; with 14 of the 15 corners of the first run, before any selection with the new rows)
- **R2j fails.** The error of a new row can lie lower than expected under that of its best neighbour: at the input remap it has a minimum in L that can fall between two old lengths. The smallest ratio in the first run is 0.79 for neighbours of 0.33 to 0.40 LSB and 0.61 over all rows. The screen of 0.40 LSB could therefore have left out rows that meet a limit.
- **Second run.** `S6j_space.py init --after <first run>` evaluates the rows between that screen and a wide one: neighbours up to 0.55 LSB (0.55 x 0.61 = 0.335) and footprints up to 45 um2, which covers searches that end without a cell although larger rows lie below the baseline. 1612 rows. The selections hold the rows of both runs. R2j is computed over both, for rows whose best neighbour lies above 0.33 LSB (`ratios_from` is no longer used).
- Of the rows left out for the error, those with no neighbour that counts at some corner (all clipped or without an operating point) stay out. The clipping of a row can be 0.8 of that of its lowest neighbour, which leaves 120 of them possible; the independent check recomputes all of these, and none can be used.
- The neighbours at the supply node have the values of S6d with the replica rule, and those of S5m where S6d left them out or dropped them.
- **Rejections.** A search may give up 24 cells for their post-layout records instead of 8, for both designs. With the finer dividers about three times as many rows lie ahead of a chosen cell.
- There is no half step between L = 0.15 and 0.5 um. No chosen cell of S5p or S6d has L below 1 um.

## Record (after the freeze)

### 2026-12-25: spaces
| run | rows | kept at every corner and supply | R1j (relative) | R2j | independent check |
|---|---|---|---|---|---|
| `results/S6j_space_20261225_0944` | 4033 | 2806 | 6.6e-16, 804,438 values: pass | 0.40 LSB x 0.793 = 0.317 LSB, below 0.33 LSB: **fails** | 3,873,344 values, 0 differ |
| `results/S6j_space_20261225_1505` (`--after` the first) | 1612 | 780 | 9.8e-16, 228,582 values: pass | over both runs: 0.55 LSB x 0.772 = 0.425 LSB: pass | 1,115,920 values, 0 differ |

- The failure of R2j in the first run stays on record; the second run closes the gap that it shows (Amendment 1). The selections read both runs, 3586 rows that keep an operating point and an error column everywhere, next to the co-design rows of the old grid.
- The independent check recomputes with sweeps of its own 180 kept, 102 dropped and 42 left-out rows of the first run and 180, 78 and 33 of the second; the largest deviation is 3.3e-7.
- The 120 rows that the ratios leave possible although no neighbour counts at some corner: 115 fail at sf, 1.98 V, 3 at ff, 1.98 V and 2 at ss, 1.62 V. None can be used.
- After the second run a note of the plan was corrected (smallest ratio over all rows 0.61, not 0.62). No value of the plan changed.
