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

### 2026-12-26: uniform baselines, form `each`: `results/S6d_uniform_each_20261225_1739` (confirmed 2026-12-26, 08:49 JST)
- Three rounds of 151 conditions: 5, 2 and 0 exceed their limit in the pools. All gates pass (R2p to R6p, R4d, R10p, the limits of the screens). R3j: 96 of 96 baselines are those of the first selection of S6d. R4j: 17,454,187 values, 0 differ.
- An earlier start of this selection at 17:11 JST was stopped after half an hour and is not kept: the limit of 24 rejections had not reached the search.
- **Q1d, Q2d** (in brackets: the first selection of S6d, with the old dividers):

| Scenario, target | Groups with an advantage | Array cases with a co-design cell | Pairs | Smallest baseline | One of two equal ones | Same node |
|---|---|---|---|---|---|---|
| C, 0.2 LSB | 3 of 12 (3) | 32 of 120 (32) | 6 (6) | 4 of 12 (4) | 4 (4) | 12 (12) |
| C, 0.3 LSB | 2 (2) | 41 (21) | 7 (5) | 3 (3) | 10 (10) | 10 (10) |
| G, 0.2 LSB | 3 (3) | 30 (30) | 5 (5) | 3 (3) | 3 (3) | 12 (12) |
| G, 0.3 LSB | 2 (1) | 23 (15) | 5 (4) | 3 (3) | 3 (3) | 12 (12) |

  All four classes stay REDUCED. The groups at A(M) / A(U) <= 0.80 stay 13 of 48 against the smallest baseline and 46 of 48 at the same node; the array cases with a co-design cell go from 98 to 126 of 480.
- **Q1j.** The co-design cells of the finer grid have 0.904 of the area of the old ones at the median of 55 searches with a cell in both (0.605 to 1.027 on layout areas; 10 are unchanged). The old grid had therefore cost the co-design about 10 % of its area.
- Same node: the ratios of the 52 pairs run from 0.38 to 1.02 with the median 0.607 (old dividers: 0.672, 49 pairs); 40 pairs are at or below 0.70, 50 at or below 0.80.
- Smallest baseline: 22 of 48 groups have a co-design cell (20), with ratios from 0.47 to 1.02 and the median 0.711 (0.786). Where two baselines have the smallest area, the smaller ratio is taken here; with the cell required against both, as in the counts of Q2d, the medians are 0.607 over 15 groups and 0.672 over 13. The others have no cell within the footprint of the baseline.
- **Why there is none.** The smallest baseline lies at the supply node in 28 groups and at both nodes in 7. Against a supply-node baseline a co-design cell at the input remap does not meet the leakage condition within a smaller footprint (40 of 46 searches). At the supply node 6 of 46 searches end with a cell, 35 end without one after rejections on the extracted cells, and 5 have no row within the limits. Of the 235 rejections 220 fail in settling time, search time and search energy together (82 of them in the leakage too), 9 in one or two of the four, and 6 have a layout that the generator cannot draw. The rejected cells would also save little: over the 52 different pairs of a baseline and a rejected cell the area ratio is 0.99 at the median (0.70 to 1.13), with 1.42 times the settling time and 1.2 times the search time and energy. At the supply node the long, narrow divider thus has no advantage that a looser delay condition would bring out.
- Two searches at the input remap (C, W14, 0.3 LSB, against a baseline of k = 16) stop at the limit of 24 rejections; every rejected cell settles later than the baseline (1.15 to 2.55 times) at 0.80 to 0.98 of its area. They count as having no cell.
- 15 different co-design cells are chosen, 9 of them with a size that the old grid did not have. No chosen footprint comes within 10 % of the 45 um2 of the screen.
- The rounding of the old dividers did not cause the change against S5p; it stands with the finer grid.

### 2026-12-27: uniform baselines, form `each`, static energy within 5 %: `results/S6d_uniform_each_20261226_1500` (S6d, amendment 2; confirmed 2026-12-27, 07:48 JST)
- Three rounds of 189, 188 and 188 conditions: 5, 3 and 0 exceed their limit in the pools. Of the eight, four belong to baselines at the supply node and four to co-design cells at the input remap; each was replaced by the search. All gates pass (R2p to R6p, R4d, R10p, the limits of the screens). R3j: 96 of 96 baselines are those of the first selection of S6d. R4j: 17,665,241 values, 0 differ.
- **Q1d, Q2d** (in brackets: the same selection with the strict rule, no static energy above that of the baseline):

| Scenario, target | Groups with an advantage | Array cases with a co-design cell | Pairs | Smallest baseline | One of two equal ones | Same node |
|---|---|---|---|---|---|---|
| C, 0.2 LSB | 12 of 12 (3) | 120 of 120 (32) | 15 (6) | 12 of 12 (4) | 12 (4) | 12 (12) |
| C, 0.3 LSB | 12 (2) | 120 (41) | 15 (7) | 12 (3) | 12 (10) | 12 (10) |
| G, 0.2 LSB | 11 (3) | 110 (30) | 13 (5) | 11 (3) | 11 (3) | 12 (12) |
| G, 0.3 LSB | 12 (2) | 120 (23) | 15 (5) | 12 (3) | 12 (3) | 12 (12) |

  All four classes are HOLDS (REDUCED). The groups at A(M) / A(U) <= 0.80 are 47 of 48 against the smallest baseline (13) and 48 of 48 at the same node (46). A co-design cell is chosen in 470 of 480 array cases (126).
- Smallest baseline: 47 groups have a co-design cell, with ratios from 0.47 to 0.78 and the median 0.593 (strict: 22 groups, 0.47 to 1.02, 0.711); 0.642 with the cell required against both of two equal baselines, the convention of the counts. Same node: 89 pairs from 0.38 to 0.81 with the median 0.573; 78 are at or below 0.70, 87 at or below 0.80 (52 pairs, median 0.607).
- **The group without a cell** is G, W15, v2_b-0.5, 0.2 LSB. Its smallest baseline (supply, D 0.3 V, k 80, INV_Sn4, 49.4 um2) came in after the round 0 of the pools. The smallest co-design cell within the error limit has 0.596 of its area, 0.75 of its settling time and 0.85 of its search time and energy, and 1.053 of its leakage, where 1.05 is allowed. The other ten cells of the search fail as well. At the input remap the same group has a cell at 0.47.
- **The chosen pairs** (36 different ones), at the worst condition of each: settling time 0.16 to 0.90 of the baseline's (median 0.55), search time 0.36 to 0.94 (0.73), search energy 0.59 to 0.94 (0.78), leakage 1.01 to 1.05 (1.03). Static energy: 0.977 to 1.049, median 1.019; 26 of the 36 lie above 1. The new tolerance is thus used in most pairs, for 2 % at the median.
- **What decides now.** At the supply node 41 of 46 searches end with a cell (6), one ends without one after 11 rejections, 4 have no row within the limits. Of the 75 rejections there 65 fail in the leakage alone. At the input remap all 48 searches end with a cell (46); of the 56 rejections 30 fail in the leakage alone and 20 in the settling time alone. A supply-node baseline against a cell at the input remap: 6 of 46, as before.
- **Correction to the entry above.** It ends with the statement that the long, narrow divider has no advantage at the supply node. That holds for the cells that the strict rule had left in the search, not for the co-design: the smaller cells were out for a static energy a few per cent above that of the baseline before any of them was extracted.
- **Q1j** with this rule contains the effect of both the finer grid and the tolerance: 0.783 of the area of the old co-design cells at the median of 55 searches (0.605 to 1.027; 10 unchanged). The finer grid alone gives 0.904.
- 29 different co-design cells are chosen, 18 of them with a size that the old grid did not have; 27 baselines.
- **How much hangs on the two tolerances.** Groups at or below 0.80 that keep their chosen cell at a tighter limit (lower bounds: a search could end on another cell, as the 13 of the strict selection show):

| limit | 1.00 | 1.01 | 1.02 | 1.03 | 1.04 | 1.05 |
|---|---|---|---|---|---|---|
| static energy, uniform baselines: smallest / same node | 3 / 19 | 4 / 22 | 7 / 26 | 21 / 41 | 36 / 48 | 47 / 48 |
| leakage, uniform: smallest / same node | 0 / 0 | 0 / 0 | 2 / 8 | 6 / 15 | 27 / 40 | 47 / 48 |
| static energy, decoupled (run of 2026-12-28) | 26 / 32 | 34 / 37 | 34 / 37 | 34 / 37 | 34 / 37 | 34 / 37 |
| leakage, decoupled | 0 / 0 | 1 / 1 | 9 / 21 | 15 / 26 | 21 / 36 | 34 / 37 |

- **Static power after layout.** The search energy of the extracted cells divided by their search time, co-design over baseline at the worst condition, is 1.018 to 1.074 in the 30 pairs at the same node (median 1.046, all above 1), more than the model value of the static energy says. The co-design cells use less energy per search because they search faster, not because they draw less. Against the decoupled baselines the same ratio is 0.985 to 1.018 (median 0.999, 25 pairs).
- `sel/edl.json` (127 MB) is stored as `sel/edl.json.gz`; the README gives the command that restores it.

### 2026-12-28: decoupled baselines, form `each`, static energy within 5 %: `results/S6d_decoupled_each_20261227_0815` (confirmed 2026-12-28, 12:19 JST)
- The baselines of this selection may have a pull-down smaller than the one that belongs to their dividers (k = 1, 2, 4 to 64 at every size of the dividers). The co-design cells to choose from are those of the uniform selection.
- Three rounds of 165 conditions: 3, 1 and 0 exceed their limit in the pools (two baselines at the supply node, two co-design cells at the input remap); each was replaced by the search. All gates pass (R2p to R6p, R4d, R10p, the limits of the screens). R4j: 27,872,331 values, 0 differ.
- R10p met a cell for which the layout generator finds no place for the gate contact of the pMOS (k = 16, INV_M, 1.2 um x 2 um). It counts as not buildable, as a cell that fails the design rules, and the next one was taken: 6 of 6 cells fail on their records.
- **Q1d, Q2d** (in brackets: the uniform baselines with the same rule):

| Scenario, target | Groups with an advantage | Array cases with a co-design cell | Pairs | Smallest baseline | One of two equal ones | Same node |
|---|---|---|---|---|---|---|
| C, 0.2 LSB | 7 of 12 (12) | 112 of 120 (120) | 15 (15) | 8 of 12 (12) | 8 (12) | 10 (12) |
| C, 0.3 LSB | 7 (12) | 104 (120) | 13 (15) | 10 (12) | 10 (12) | 10 (12) |
| G, 0.2 LSB | 7 (11) | 77 (110) | 8 (13) | 7 (11) | 7 (11) | 7 (12) |
| G, 0.3 LSB | 7 (12) | 120 (120) | 15 (15) | 9 (12) | 9 (12) | 10 (12) |

  All four classes are REDUCED (uniform: HOLDS). At A(M) / A(U) <= 0.80 lie 34 of 48 groups against the smallest baseline (47) and 37 of 48 at the same node (48). A co-design cell is chosen in 413 of 480 array cases (470).
- Smallest baseline: 41 groups have a co-design cell, all smaller than the baseline, with ratios from 0.66 to 0.94 and the median 0.683 (uniform: 0.47 to 0.78, 0.593); 0.753 (0.642) with the cell required against both of two equal baselines, the convention of the counts. Same node: 69 pairs from 0.66 to 0.94 with the median 0.686; 37 are at or below 0.70, 55 at or below 0.80.
- **Q3d.** A(U decoupled) / A(U uniform) is 0.812 at the median of 94 baselines (0.707 to 0.965); 0.787 at the input remap, 0.850 at the supply node. The tie of the pull-down to the divider thus costs the uniform baseline about a fifth of its area. The chosen baselines have k = 1 to 32, most of them 4, where the uniform ones have 10 to 112.
- **What remains against the stronger baseline** is the shape of the dividers: at the median the co-design cell is still 25 to 32 % smaller (the two conventions above), and in 34 of 48 groups at least 20 %. The static energy hardly matters here: 26 of the 34 groups keep their cell with no static energy above that of the baseline, all 34 with 1 %.
- **The seven groups without a cell** are C, W14 (both reads) at 0.2 LSB and five of G, W15, nonlinear, at 0.2 LSB. In six of them the smallest baseline lies at the input remap (two different cells) and the search stopped at the limit of 24 rejections, with 52 and 71 rows inside the screen still open; the largest rejected cells have 0.92 and 0.69 of the area of the baseline. These groups are undecided, not shown to have no cell, and count as having none. The nearest miss in four of the six (G, W15, v1 and v0.6 with b = -0.5 and 0.5) is k = 2, INV_S, 1.2 um x 2 um: 0.562 of the area, 0.956 of the search time and 0.951 of the search energy, but 1.048 of the settling time. The settling time is part of the search time. Read with the search time, the search energy and the leakage alone, 45 of 48 groups would have a cell and 38 would lie at or below 0.80 (G, 0.2 LSB: 11 of 12). This is a reading of the stored records after the run, not the rule. In the seventh (v2_b-0.5) the baseline lies at the supply node, and the ten cells of the search fail.
- In all, 16 searches at the input remap stop at that limit; they concern four different baselines.
- **The chosen pairs** (29 different ones), at the worst condition of each: settling time 0.19 to 1.00 of the baseline's (median 0.91), search time 0.43 to 0.99 (0.94), search energy 0.74 to 0.98 (0.94), leakage 1.00 to 1.05 (1.03). Static energy: 0.979 to 1.020, median 0.995; 9 of the 29 lie above 1. These baselines are faster than the uniform ones (at the median 0.64 of the settling time, 0.76 of the search time, 0.80 of the search energy and 1.03 of the static energy, 94 pairs), so the delay decides the searches: 545 of the 605 rejections fail in settling time, search time or search energy and not in the leakage.
- 17 different co-design cells are chosen, 15 of them with a size that the old grid did not have; 34 baselines.

### 2026-12-28: uniform baselines, round after the layout (S6d, amendment 4): `results/S6d_uniform_each_20261228_1929` (follows `S6d_uniform_each_20261226_1500`; confirmed 2026-12-28, 20:37 JST)
- Round 3 starts from the last round of the first run, without the two cells that S6h finds above their limit: M dac_remap 0.2 k8 INV_Sn2 0.84/2.8 at ten conditions (1.024 to 1.030 of the limit with the extracted error) and U supply 0.3 k56 INV_Sn8 3.143/1.1225 at one (1.001). All other searches, records and pools are those of the first run.
- The searches end on M dac_remap 0.2 k8 INV_Sn4 0.84/2.8 (ten groups of G, W15, 0.2 LSB) and U supply 0.3 k64 INV_Sn4 3.36/1.2 (G, W15, v2_b+0.5, 0.2 LSB). 188 conditions, 11 of them new, none exceeds in the pools (new co-design cell 0.925 to 0.929 of the limit, new baseline 0.972). All gates pass. R4j: 17,677,835 values, 0 differ.
- **Labels and counts do not change**: all four classes HOLDS, 47 of 48 groups at or below 0.80 against the smallest baseline, 48 of 48 at the same node, 470 of 480 array cases with a co-design cell. The new co-design cell has 0.481 of the area of its baseline where the old one had 0.471; the median ratios stay 0.593 (0.642 against both of two equal baselines) and 0.573 at the same node.
- The chosen pairs (37 different ones), at the worst condition of each: settling time 0.16 to 0.90 of the baseline's (median 0.56), search time 0.36 to 0.94 (0.75), search energy 0.59 to 0.94 (0.78), leakage 1.01 to 1.05, static energy 0.963 to 1.049 (median 1.020, 27 above 1).
- The counts against the two tolerances are those of the table above within one group (static energy 1.03: 22; leakage 1.03: 8, at the same node 21).
- S6h on the typical pairs of this selection (`S6h_20261228_2046`): all 13 cells within their limit after extraction, the new co-design cell at 0.958. S6e, S6g and S6i ran on the typical pairs of the first run; seven of the eight have the same cells here.

### 2026-12-30: decoupled baselines, round after the layout (S6d, amendment 4): `results/S6d_decoupled_each_20261230_0208` (follows `S6d_decoupled_each_20261227_0815`; confirmed 2026-12-30, 03:00 JST)
- Round 3 starts from the last round of the first run, without the one cell that S6h finds above its limit among all 39 (`S6h_20261228_2019`): the baseline U supply 0.2 k16 INV_Sn4 3.36/1.2 (G, W15, v0.6_b+0.5, 0.3 LSB; 1.012 of the limit with the extracted error). All other searches, records and pools are those of the first run.
- The search ends on U supply 0.2 k8 INV_Sn4 3.7566/1.3416 (1.0000 of the limit on the pools, just within it; two new pools, 164 conditions, one evaluated, none exceeds). Its drawn area is 0.2 % smaller (37.09 against 37.18 um2). At some conditions it settles in 0.79 and searches in 0.80 of the time of the cell it replaces (at none more than 2 % slower), and the six co-design cells of the search at the supply node are slower than it at their worst condition: the pair supply/supply of this group is lost (before: M supply 0.2 k16 INV_Sn4 1.68/2, now 1.25 times the settling time). The group keeps its co-design cell at the input remap, at 0.661 of the area of its smallest baseline.
- **Labels and counts of the groups do not change**: all four classes REDUCED, 34 of 48 groups at or below 0.80 against the smallest baseline, 37 of 48 at the same node, 41 of 48 with a co-design cell; median ratios 0.683 (0.753 against both of two equal baselines). Pairs 50 instead of 51; array cases with a co-design cell 406 of 480 instead of 413 (G, 0.3 LSB: 113 of 120 instead of 120).
- All gates pass; the check of the screen repeats 6 of 6. R4j: 27,887,723 values, 0 differ.
- S6h on every final cell of this selection (`S6h_20261230_0322`): 37 of 37 cells within their limit after extraction. The new baseline is in no pair and was not simulated after extraction; the smallest baseline of its group is the one at the input remap.

### 2026-12-30: uniform baselines, second round after the layout (S6d, amendment 4): `results/S6d_uniform_each_20261230_0305` (follows `S6d_uniform_each_20261228_1929`; confirmed 2026-12-30, 04:17 JST)
- Round 4 starts from the last round of the run before, without the three cells that S6h finds above their limit among all 47 (`S6h_20261229_1349`): M dac_remap 0.3 k2 INV_Sn4 0.84/2 at two conditions (1.018 of the limit with the extracted error), U supply 0.15 k112 INV_Sn12 4.4449/1.5875 (1.002) and U supply 0.3 k40 INV_Sn4 2.6563/0.9487 (1.001) at one each. All other searches, records and pools are those of the runs before.
- The searches end on three cells, all in G:

| group | left out | new cell | drawn area (um2), old and new | budget on the pools, over the limit |
|---|---|---|---|---|
| W15, v1_b-0.5 and v0.6_b+0.5, 0.2 LSB | M dac_remap 0.3 k2 INV_Sn4 0.84/2 | M dac_remap 0.3 k4 INV_S 1.2/2 | 21.96, 23.66 | 0.938, 0.940 |
| W15, v0.6_b+0.5, 0.2 LSB | U supply 0.15 k112 INV_Sn12 4.4449/1.5875 | U supply 0.15 k128 INV_Sn12 4.7518/1.6971 | 65.39, 71.51 | 0.976 |
| W15, v1_b+0.5, 0.3 LSB | U supply 0.3 k40 INV_Sn4 2.6563/0.9487 | U supply 0.3 k48 INV_Sn2 2.9098/1.0392 | 33.35, 34.05 | 0.979 |

- 188 conditions, four of them new, four new pools, none exceeds. All gates pass; the check of the screen repeats 6 of 6. R4j: 17,691,719 values, 0 differ. (The check had taken the exclusions after the layout from one round only; it now follows the chain of rounds.)
- **Labels and counts do not change**: all four classes HOLDS, 47 of 48 groups at or below 0.80 against the smallest baseline, 48 of 48 at the same node, 470 of 480 array cases with a co-design cell. The smallest baseline of the group W15, v1_b+0.5, 0.3 LSB is now the one at the input remap, against which the co-design cell has 0.526 of the area (0.593 before). Median ratios: 0.587 against the smallest baseline (0.593 before), 0.642 against both of two equal baselines, 0.573 over the 89 pairs at the same node (unchanged).
- S6h on every final cell of this selection (`S6h_20261230_0429`): 47 of 47 cells within their limit after extraction. This selection and `S6d_decoupled_each_20261230_0208` are the final ones; S6e, S6f, S6g and S6i take their pairs from them.

### 2027-01-01: uniform baselines, form `life` (S6d, amendment 5): `results/S6d_uniform_life_20270101_0237` and, after the layout, `results/S6d_uniform_life_20270101_1235` (final; confirmed 2027-01-01, 12:37 JST)
- The run starts with the records and the 51 exclusions of `S6d_uniform_each_20261230_0305`. Three rounds of 221 conditions: three and one exceed in the pools (M dac_remap 0.3 k4 INV_Sn2 0.84/2 and INV_S 0.84/2, G, 0.2 LSB), then none. Two new layouts, 40 new pools.
- S6h on every final cell (`S6h_20270101_0809`) finds one cell of 54 above its limit: M dac_remap 0.3 k2 INV_Sn4 0.84/2 at four conditions of G, W15, 0.2 LSB (1.017 to 1.019 of the limit with the extracted error). The form `each` had already left it out at two other conditions for the same reason. Round 3 without it ends on M dac_remap 0.3 k4 INV_S 1.2/2 in these four groups. `S6h_20270101_1252`: 54 of 54 cells within their limit.
- All gates pass. R3j: all 96 baselines are those of the form `each`. R4j: 17,682,177 and 17,686,661 values, 0 differ.
- **Against the form `each`, search by search** (same baselines): 76 searches end on the same co-design cell, 19 on a smaller one, 41 find a cell only here, 52 find none in either form. None ends on a larger one, as the bound of amendment 3 says.

| | form `each` | form `life` |
|---|---|---|
| Groups at or below 0.80, smallest baseline | 47 of 48 | 48 of 48 |
| Groups at or below 0.80, same node | 48 | 48 |
| Array cases with a co-design cell | 470 of 480 | 480 |
| Median ratio, smallest baseline (both of two equal ones) | 0.587 (0.642) | 0.569 (0.569) |
| Median ratio, same node, per group | 0.526 | 0.526 |
| Pairs of the array choice | 58 | 68 |

- **What the stricter form costs.** One group, ten array cases, and 0.02 to 0.07 in the median ratio. The ratio of a group changes in 20 of 48. It changes almost only where a co-design cell at the input remap meets a baseline at the supply node: 40 of the 41 searches that find a cell only here are of this kind. At the same node the two forms give the same median.
- **What the form `life` lets through.** 29 of its 68 pairs exceed the leakage condition of the form `each`: at one of the two drift ends the co-design cell leaks up to 1.74 times as much as its baseline, while its larger weight over the life stays within 1.05. Whether the forests notice it is a question for S6g.
- The chosen pairs, at the worst condition of each: settling time 0.12 to 0.90 of the baseline's (median 0.49), search time 0.31 to 0.94 (0.67), search energy 0.52 to 0.94 (0.69), static energy 0.47 to 1.049 (1.021).
- The 40 pools of `S6d_uniform_life_20270101_0237/pools` are the same files as those of the final folder.

### 2027-01-02: decoupled baselines, form `life` (S6d, amendment 5): `results/S6d_decoupled_life_20270101_0723` and, after the layout, `results/S6d_decoupled_life_20270102_0742` (final; confirmed 2027-01-02, 09:17 JST)
- The run starts with the records and the 33 exclusions of `S6d_decoupled_each_20261230_0208`. Three rounds of 187 conditions: four and four exceed in the pools (M dac_remap 0.3 k4 INV_S 0.84/2, then INV_Sn2 0.84/2; G, W15, 0.2 LSB), then none. 22 new layouts, four new pools.
- S6h on every final cell (`S6h_20270102_0431`) finds two baselines above their limit: U supply 0.2 k8 INV_Sn4 3.7566/1.3416 (1.007) and U supply 0.3 k8 INV_Sn4 3.7566/1.3416 (1.010). Round 3 without them ends on U supply 0.15 k16 INV_Sn12 2.9098/1.0392 and U supply 0.3 k16 INV_Sn4 3.7566/1.3416 (188 conditions, three new layouts, four new pools, none exceeds). The pairs of these two groups change (the first now has M supply 0.15 k16 INV_Sn4 0.84/2 at the supply node), their number does not. No label and no count of groups changes. `S6h_20270102_0932`: 46 of 46 cells within their limit.
- All gates pass. The check of the screen repeats 6 of 6 in both runs. R4j: 27,957,552 and 27,969,593 values, 0 differ. R3j: the baselines are those of the form `each` except for these two; the final selection of that form, `S6d_decoupled_each_20270102_0922` below, has the same 96.
- **Against the form `each`, search by search** (final selections, same baselines): 64 searches end on the same co-design cell, 10 on a smaller one, 38 find a cell only here, 76 find none in either form. None ends on a larger one. (`decision_s6d.json` of the run compares with `S6d_decoupled_each_20261230_0208`; its four searches with another baseline are those of the two groups above.)

| | form `each` | form `life` |
|---|---|---|
| Groups at or below 0.80, smallest baseline | 34 of 48 | 38 of 48 |
| Groups with a co-design cell, smallest baseline | 41 | 42 |
| Groups at or below 0.80, same node | 37 | 39 |
| Array cases with a co-design cell | 413 of 480 | 454 |
| Median ratio, smallest baseline (both of two equal ones) | 0.683 (0.753) | 0.680 (0.683) |
| Median ratio, same node, per group | 0.680 | 0.668 |
| Classes (C 0.2, C 0.3, G 0.2, G 0.3 LSB) | REDUCED in all four | HOLDS, REDUCED, REDUCED, HOLDS |
| Pairs of the array choice | 51 | 63 |

- **What the stricter form costs.** Four groups, 41 array cases, and a class in two of four cases. The median ratio hardly moves, up to 0.07 where both of two equal baselines count. All 38 searches that find a cell only here have the co-design cell at the input remap and the baseline at the supply node, as with uniform baselines.
- **What stays in both forms.** Six groups have no co-design cell against their smallest baseline (C, W14, both reads, 0.2 LSB; G, W15, four read conditions, 0.2 LSB). That baseline is at the input remap each time, with a pull-down of its own size, and the 24 candidates that the search tests fail on delay alone. The leakage condition does not decide there. Of the 26 array cases without a co-design cell, 19 come from these baselines and seven from the supply node (C, 0.3 LSB).
- **What the form `life` lets through.** 22 of its 63 pairs exceed the leakage condition of the form `each`, up to 1.67 times the leakage of the baseline at one of the two drift ends. The forests on these pairs are a run of S6g.
- The chosen pairs, at the worst condition of each: settling time 0.19 to 0.996 of the baseline's (median 0.89), search time 0.43 to 0.99 (0.88), search energy 0.70 to 0.98 (0.88), static energy 0.46 to 1.009 (0.99).

### 2027-01-02: decoupled baselines, form `each`, the round of amendment 6 of S6d: `results/S6d_decoupled_each_20270102_0922` (follows `S6d_decoupled_each_20261230_0208`; final; confirmed 2027-01-02, 12:57 JST)
- Round 4 leaves out the two baselines that `S6h_20270102_0431` finds above their limit, and repeats their searches (165 conditions, three new layouts, four new pools, none exceeds). Cells and pools were searched and simulated here again, apart from the run of the form `life`, and the new baselines are the same: U supply 0.15 k16 INV_Sn12 2.9098/1.0392 (G, W15, v0.6_b+0.5, 0.3 LSB) and U supply 0.3 k16 INV_Sn4 3.7566/1.3416 (G, W15, v2_b-0.5, 0.2 LSB).
- The first group gets co-design cells at both nodes against its supply baseline; the arrays choose M supply 0.15 k16 INV_Sn4 0.84/2 (0.683 of the cell area, settling time at most 0.91 of the baseline's). The pair that the round of 2026-12-30 had lost in this group is back in another form. The second group has no co-design cell against its new supply baseline either.
- **Counts:** pairs 51 instead of 50, array cases with a co-design cell 413 of 480 instead of 406 (G, 0.3 LSB: 120 of 120 instead of 113), groups of the array choice with an advantage at G, 0.3 LSB 8 of 12 instead of 7. **Unchanged:** all four classes REDUCED, 34 of 48 groups at or below 0.80 against the smallest baseline and 37 of 48 at the same node, 41 of 48 with a co-design cell, median ratios 0.683 (0.753 against both of two equal baselines) and 0.680 at the same node.
- All gates pass; the check of the screen repeats 6 of 6. R4j: 27,906,204 values, 0 differ.
- S6h on every chosen pair (`S6h_20270102_1321`): 39 of 39 cells within their limit.
- Baselines that no co-design cell stands against are in no pair and stay outside S6h (amendment 6).
