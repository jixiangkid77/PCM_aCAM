# S6d protocol: the final selection with a replica supply rule, one guard, and a baseline with a pull-down of its own

Plan: `experiments/S6d_config.json`; code: `experiments/S6d_space.py` (spaces) and `experiments/S6d_selection.py` (selections; it runs the code of S5p, with S5n, S5i and S5f behind it).

Inputs, read only: the spaces of `results/S5m_20261211_2201`, and the records, pools and selections of `results/S5p_each_20261216_1142`.

## Why
Three choices of the earlier selections favour or burden one side of the comparison without being part of the question.
1. **Supply rule.** At the supply node every selection since S4h read a nonlinear PCM with the linear rule V_PCM = D / a. E3a had already shown that a sinh read then over-compensates and that a replica loop, V* with a s(V*) = s(D), removes most of it; S4j listed the replica rule as still needed. 40 of the 48 groups have a nonlinear read. In them the supply-node cells of both designs, mostly baselines, carry an error that the compensation can avoid.
2. **Guard.** The limit of a supply-node cell is multiplied by 0.91, a bias of the isothermal model measured on six tt designs in S4, and the pool sign-off divides the measured pool error by it as well. In the stored sign-offs of S5i, S5n, S5p and S5u the two-point model over the pools lies between 0.964 and 1.035 at the supply node (more than 2000 values, median 1.00) and between 0.966 and 1.042 at the input remap (more than 4000 values, median 1.00). A guard for one node only has no ground there, and none belongs on a measured error.
3. **Pull-down of the baseline.** Uniform upsizing ties the pull-down to the dividers. The pull-downs are 30 to 44 % of the baseline's transistor footprint in the final pairs. How much of the area difference comes from this tie and how much from the shape of the dividers has not been measured.

## What is done
- **Spaces** (`S6d_space.py`). The rows of S5m with three changes:
  - supply rows: the nonlinear columns with the replica rule, V_PCM = V*(D, a, V0,ref), for a replica at 12.5 uS, in the same two-point law (at P = R and at all pairs); all other values are kept;
  - added baseline rows (`decoupled`): dividers of the baseline at its 29 values of k, pull-down at a smaller k of 1, 2, 4, 8, 16, 32 or 64, with the inverters, D and nodes of the baseline;
  - a row is dropped when every one of its error columns exceeds 1.10 x 0.3 LSB in at least one of three reads (programmed at 27 °C, read at 27, -40 and 85 °C), or its clipping exceeds the cutoff of its family at 27 °C, at any corner and supply: it can then enter no group of C or G. A row without an operating point at one of the three temperatures is dropped as well, as since S4q: the data-line voltage at 30 uS, and at the supply node V_sp + D / a, must stay 0.05 V below VDD (S4j). The second limit keeps the linear D / a, which lies above V*; it alone excludes only co-design rows with the inverter INV_M at fs, 1.62 V and 85 °C. In the selections a supply row that is left out or dropped keeps its linear columns of S5m, and a dropped row also the nonlinear ones of the corners evaluated before the drop. Rows that were dropped, or left out for their error or clipping, fail every search. The 33 baselines left out for their footprint alone stay candidates of the linear searches.
  - `screen` (config) leaves rows out before the run, from the stored values of S5m at all corners and supplies (for a decoupled row those at which its baseline is not clipped): supply rows clipped at some corner; rows whose linear error in S5m (for a decoupled row that of the baseline with the same dividers) is so large that no column can come to the 0.33 LSB above; and rows larger than the largest baselines of S5p. The limits are separate for the read at 27 °C and for the reads at -40 and 85 °C: there the nominal error of the upper branch can offset part of a nonlinear one. R7d tests the ratios behind the limits on the rows of the run. The footprint limit is tested by the selections: it can matter only if a chosen cell reaches it or a search ends without a cell. 1457 supply rows and 6397 decoupled rows remain.
  - The screen was added on 2026-12-24 at 15:21 JST, after the first 200 rows had shown the time per row, with one limit for all reads. At 16:07 JST, after 1668 rows (871 at one corner, 797 at another), the ratio behind that limit was found too low for the reads at 85 °C. The limits above replace it. They add 199 rows and remove none; the rows evaluated by then are kept. Of the results only the ratios of R7d and the linear and nonlinear errors next to the limits were read.
- **Selections** (`S6d_selection.py`). The rule of S5p at 0.2 and 0.3 LSB, with its clipping sign-off, energy cap, drift range, compensation budget, post-layout conditions on delay, energy, leakage and footprint, and pool sign-off with follow-up selections. Two changes: the replica rule everywhere (range evaluation, budget, pools), and a guard of 1.0 at both nodes.
  - `uniform`: baselines as in S5p.
  - `decoupled`: baselines from the uniform and the decoupled rows.
  - Both in the form `each` of the leakage condition, then in the form `life`.
  - Starting records: those of S5p. Values that depend on a changed rule (range, budget and pool values of supply rows) are not taken over. Exclusions of S5p for input-remap cells are kept (same pools, same rule); those for supply-node cells are dropped.
- The cells of the new selections go through the forests, the row leakage and the Monte Carlo of the extracted cells in the steps after this one.

## Criteria (fixed before the run)
Per scenario and target (12 groups each), as in S5p, on layout areas:
- **Q1d.** The class HOLDS, REDUCED or LOST of Q1p for the pairs of the array choice, for `uniform` and for `decoupled`.
- **Q2d.** (Convention added on 2026-12-24 at 18:20 JST, before any selection: where the smallest baselines of the two nodes have the same area, a group counts only if the co-design cells against both of them are at or below the limit. The count of S5p, which takes one of them, is printed next to it.) The number of groups with a chosen co-design cell at A(M) / A(U) <= 0.80 against the smallest baseline of the group and against a baseline at the same node, for `uniform` and for `decoupled`. Reported with it: the counts at 0.70, 0.75, 0.85 and 0.90, the distribution of the ratios, and the number of distinct cell pairs of the array choice.
- **Q3d.** For every group and node with a baseline in both selections: A(U decoupled) / A(U uniform). Its median is the part of the area of the baseline that the tie costs.
- What the outcomes mean:
  - `uniform` replaces S5p as the statement on the uniformly upsized baseline. Where a count falls, the difference is the effect of the linear rule and the guard, and the earlier number is no longer used.
  - `decoupled` says what remains against a baseline that differs from the co-design in the shape of the dividers only. If most groups stay at or below 0.80, the long, narrow divider alone carries the area result. If not, the result of `uniform` stands for uniform upsizing, and the share of the pull-down is stated next to it.

## Checks
- **R1d.** The linear columns of the supply rows recomputed with the space equal those of S5m (relative 1e-12), at every combo, pair and temperature.
- **R2d.** For the added rows the two-point law at P = R equals the isothermal model in the linear columns (relative 1e-12).
- **R7d.** The screen: over the rows of the run whose linear error lies between 0.8 of a limit and the limit, the smallest ratio of any error column to the linear one at the supply node, per D and kind of read, and the smallest ratio of a decoupled row to its baseline. The limit times both ratios is at least 0.33 LSB. The ratios fall further above the limits, so R3d also recomputes rows that were left out.
- **R3d.** Independent check of the spaces and selections (`experiments/S6d_independent/`), written without reading the code of this step: the replica rule and the two-point values of seeded rows from own device sweeps; the order of the rule, the conditions and the labels from the stored records.
- **R4d.** Every baseline search at the input remap in `uniform` gives the cell of S5p (its rule and records are unchanged).
- **R5d.** The gates of S5p that do not refer to its own spaces: nominal points of the pools, model against pools, records of new cells, screen of the leakage model (R2p to R5p, R10p, R11p).
- **R6d.** The pool evaluation with the replica rule equals the stored one for the linear read and for every input-remap cell.

## Known before the freeze
- A smoke of the space code at ff, 1.98 V with 7 rows (14:39 JST; folder not kept): R1d and R2d within 6e-16. The supply baseline D 0.3 V, k 28, INV_Sn4 has 0.187 LSB with the level-14 nonlinear read at this corner, against 0.198 LSB with the linear read. A baseline with the dividers of k 48 and a pull-down of k 8 (D 0.3 V, input remap, INV_Sn2) has 0.202 LSB at this corner and 18.7 um2 of footprint.
- From the stored pools of S5p, at one pair per cell: with the replica rule the supply-node baselines of the linear groups stay within their limits for the three reads with beta = 0.
- With the pull-down of its co-design partner, and without looking at its error, the baseline would have 0.72 of its footprint at the median of the 52 pairs, and the footprint ratio of the pairs would go from 0.54 to 0.75.

## Not modelled
- What S5p lists. The replica loop is ideal: replica of nominal curvature at 12.5 uS, no offset of the loop beyond the replica and converter terms of the budget.
- The supply-converter term of the budget keeps the linear law, a / (2 D) per step. For the strongest nonlinear read (D 0.3 V, V0,ref 0.6 V, one year) a step of the replica voltage weighs up to 1.4 times more; this is at most 0.3 % of a limit.

## Amendment 1 (2026-12-25, 09:45 JST; after the choices of the first selection, before its pools were complete)
- The first selection (`uniform`, form `each`) is completed as planned. It shows what the replica rule and the single guard change against S5p.
- The other three (`uniform` in the form `life`, `decoupled` in both forms) are made with the co-design dividers in half steps (S6j). Reason: the baseline is sampled in steps of 1.1 to 1.25 in divider area and the co-design in steps of 2, and with the smaller baselines of the replica rule this rounding decides groups (G, W15, 0.2 LSB: 41.6 um2 against 42.6 um2, the next smaller co-design cell has 22.9 um2). The first selection is repeated with the finer dividers as well, so that all four have the same grid.
- Criteria and checks stay.

## Amendment 2 (2026-12-26, 15:00 JST; after the uniform selection of the form `each` with the finer dividers, before any selection with the rule below)
- **What was found.** A co-design cell may not exceed the static energy of its baseline at all (S4: E'(M) <= E'(U), a model value over 331.1 ns). At the supply node this rule, and not the error limit, decides most searches. In the group C, W15, linear, 0.2 LSB, 94 co-design cells at the supply node meet the error limit with a smaller footprint than the baseline (D 0.3 V, k 24, INV_Sn4). 66 of them are out for the static energy alone, by 0.2 to 3.4 % (median 1.4 %). In G, W15, linear, 0.2 LSB it is 53 cells, by 0.1 to 5.0 %. At the same D the static energies of all cells lie this close together: they differ only through the switching points.
- **Two of these cells, extracted** (D 0.3 V, INV_Sn4, W 0.84 um, L 1 um, against the baseline above): with k 8 the area is 0.74 of the baseline's, the settling time 0.91, the search time 0.85 and the search energy 0.85; with k 16 the values are 0.79, 0.95, 0.95 and 0.95 (a trial extraction whose record is not kept; the record of k 8 is that of S5e). Both meet the leakage condition. Both had been out for a static energy 1.3 and 0.4 % above that of the baseline.
- **Also seen before this amendment.** With the ratio 1.05 the outcome of the strict selection is no longer right in 39 of the 46 searches between supply-node cells, in 34 of the 48 at the input remap and in 6 of the 46 from a supply-node baseline to a cell at the input remap. No outcome of these was known.
- **Why the rule changes.** It dates from the steps before the layouts, when the static energy was the only energy at hand. Since S5e a co-design cell must not exceed the search energy of its baseline on the extracted cells, at every condition. The leakage, the other static quantity, has had a tolerance of 5 % since S5p.
- **New rule.** The static energy of a co-design cell may be up to 1.05 of that of its baseline (`--static-energy tolerance`). Everything else stays: error limits, clipping, drift range, budget, pools, leakage within 5 %, and settling time, search time and search energy of the extracted cells not above those of the baseline (ratio 1.00).
- **Runs.** All four selections are made with the new rule and start from the records at hand. The baselines do not depend on it (R3j). The uniform selection of the form `each` with the strict rule, `results/S6d_uniform_each_20261225_1739`, stays on record, and its counts are given next to those of the new rule. The decoupled selection that had begun with the strict rule is stopped; its records of the baselines are used.
- **Reported with it:** the static energy of every chosen co-design cell over that of its baseline.

## Amendment 3 (2026-12-28, 10:25 JST; with the first selection of amendment 2 confirmed and the second in its pools)
- **The two selections of the form `life` are not run.** Their outcome is bounded by those of the form `each`. For the leakage weights w of a cell at the two drift ends 0 and 1 of a condition, max(w_M0, w_M1) / max(w_U0, w_U1) <= max(w_M0 / w_U0, w_M1 / w_U1): the larger weight of the co-design cell belongs to one drift end, and the weight of the baseline at that end is not above its larger one. A co-design cell that meets the condition in the form `each` thus meets it in the form `life`. The baselines do not depend on the leakage. In every search the smallest cell that passes the conditions is therefore, in the form `life`, not larger than in the form `each`, as long as the pools reject no further cell and the limit of 24 rejections is not what ends the search.
- The counts against the baselines are given for the form `each`, the stricter one.

## Amendment 4 (2026-12-28, 19:30 JST; after S6h on the typical pairs of the uniform selection, before the round)
- **One more round after the layout.** S6h finds two of 13 cells above their limit once the error of the extracted cell takes the place of that of the pools (a co-design cell by 3.0 %, a baseline by 0.1 %). They are treated like cells that exceed in the pools: excluded at every condition of the last round where the budget with the ratio of S6h exceeds the limit (ten conditions of the co-design cell, one of the baseline), and the searches concerned are repeated (`follow-up`, then `advance`, in a folder of its own). The rule takes cells of both designs and any amount above the limit.
- The new cells go through the pools as before and through the step of S6h. The selection of the first run stays in the repository.
- The rounds cover the cells that S6h has simulated, not the others.
- 2026-12-30: S6h now covers every final cell (its amendment 2). Three baselines and one co-design cell were above their limit, both selections got a further round, and every cell in the pairs of the final selections `S6d_uniform_each_20261230_0305` and `S6d_decoupled_each_20261230_0208` is within its limit after extraction (records in S6j and S6h). Amendment 6 adds one more round for the decoupled selection.

## Amendment 5 (2027-01-01, 02:37 JST; after S6g on every final cell, before the two selections)
- **The two selections of the form `life` are run after all.** The bound of amendment 3 says that they cannot end on larger co-design cells; it does not say how much area the stricter form costs. The form `each` stays the one behind the counts, and `life` is given next to it.
- Rule, spaces, energy ratio, criteria and checks are those of the final selections (amendment 2). Each run starts with the records of the final selections of the form `each`.
- **It also starts with their exclusions** (`--exclusions-from`, same kind of baselines). An exclusion says that a cell exceeds its limit at a condition, in the pools or after extraction (S6h). That does not depend on the form of the leakage condition.
- New cells go through the pools and then through S6h; cells above their limit there lead to a further round as in amendment 4.
- **R3j** compares every baseline, uniform and decoupled, with that of the final selection of the form `each`. The searches are compared with it one by one (`against_form_each` in `decision_s6d.json`): with the same baseline no search may end on a larger footprint, unless the pools of the run excluded the cell or the search ended at the limit of 24 rejections.
- Seen before the two selections: a smoke of the changed code on one group (W15, V0,ref 1.0 V, beta 0, 0.3 LSB, with small pools; folder not kept). It ended on the baselines of the form `each` and on no larger co-design cell. Against the two supply-node baselines it found cells at the input remap, where the form `each` has none.

## Amendment 6 (2027-01-02, 09:22 JST; after S6h on the decoupled selection of the form `life`, before the round)
- S6h on `S6d_decoupled_life_20270101_0723` (`S6h_20270102_0431`) finds two baselines above their limit after extraction: U supply 0.2 k8 INV_Sn4 3.7566/1.3416 (G, W15, v0.6_b+0.5, 0.3 LSB; 1.007 of the limit) and U supply 0.3 k8 INV_Sn4 3.7566/1.3416 (G, W15, v2_b-0.5, 0.2 LSB; 1.010).
- **Both are also baselines of `S6d_decoupled_each_20261230_0208`.** No co-design cell stands against them there, so they are in no pair and S6h had not simulated them. The arrays that choose them count as cases without a co-design cell. An exclusion does not depend on the form of the leakage condition (amendment 5), and the rule of amendment 4 covers every cell that S6h has simulated: the selection of the form `each` gets the same round (`follow-up` with this run of S6h).
- Seen before the round: in the form `life` the first of the two searches ends on U supply 0.15 k16 INV_Sn12 2.9098/1.0392, and M supply 0.15 k16 INV_Sn4 0.84/2 is chosen against it, with 0.99 to 1.00 of its leakage. That pair would meet the form `each` too. Before the round that brought the first of the two baselines in, this group had a pair at the supply node as well.
- Pairs that are new in the form `each` go through S6e to S6i as the others. Baselines without a co-design cell remain outside S6h: if one of them were above its limit, its place would go to the next baseline in the order of the area.
- The uniform selections contain neither cell.

## Record

### Spaces: `results/S6d_space_20261224_1608` (2026-12-24, 16:08 to 2026-12-25, 03:38 JST)
- 7854 rows (1457 supply rows of S5m, 6397 decoupled baselines) at 15 corners and supplies; 5314 meet the rule for keeping a row everywhere (1216 and 4098).
- R1d: largest relative difference 2.6e-15 over 1,017,678 values. R2d: 9.8e-16 over 1,123,866 values.
- R7d: the replica rule puts the smallest error column down to 0.82 (read at 27 °C) and 0.72 (other reads) of the linear one, a decoupled row lies at 0.995 of its baseline or higher. The smallest error that the screen can have left out is 0.348 LSB, above the 0.33 LSB asked for.
- R3d, part A: 6,509,246 values, 0 differ.

### First selection: `results/S6d_uniform_each_20261225_0338` (uniform baselines, form `each`; confirmed 2026-12-25, 10:57 JST)
- Three rounds of 148 conditions: 5, 2 and 0 exceeded their limit in the pools. All gates pass (R2p to R6p, R4d with 48 of 48 baselines at the input remap as in S5p, R10p, the footprint limits). R3d, part B: 8,626,406 values, 0 differ.
- **Q1d.** Against S5p, form `each`:

| Scenario, target | Groups with an advantage | Array cases with a co-design cell | Pairs |
|---|---|---|---|
| C, 0.2 LSB | 3 of 12 (S5p 8) | 32 of 120 (86) | 6 (14) |
| C, 0.3 LSB | 2 (5) | 21 (61) | 5 (10) |
| G, 0.2 LSB | 3 (8) | 30 (84) | 5 (11) |
| G, 0.3 LSB | 1 (10) | 15 (100) | 4 (17) |

  All four classes are REDUCED.
- **Q2d.** Groups at A(M) / A(U) <= 0.80: 13 of 48 against the smallest baseline (S5p, same convention: 37), 46 of 48 against the baseline at the same node (47).

| Scenario, target | Smallest baseline | One of two equal ones | Same node |
|---|---|---|---|
| C, 0.2 LSB | 4 of 12 | 4 | 12 |
| C, 0.3 LSB | 3 | 10 | 10 |
| G, 0.2 LSB | 3 | 3 | 12 |
| G, 0.3 LSB | 3 | 3 | 12 |

- **Where the change comes from.** The baselines at the input remap are those of S5p. At the supply node the replica rule and the guard of 1.0 make the baseline smaller: in the 31 groups that had one before, its area falls to 0.71 of the old one (median; 0.26 to 1.01), and 15 more groups now have one. The smallest baseline of a group lies at the supply node in 28 groups instead of 7.
- **Co-design against the supply-node baselines** (46 searches per node). Cells at the input remap: 6 chosen; in the other 40 no cell with a smaller footprint meets the leakage condition. Cells at the supply node: 3 chosen, 30 searches end after rejections on the post-layout records (delay or energy), 10 have no row within the error limit, 3 none within the leakage condition.
- The linear rule at the supply node had made the nonlinear baselines too large, and with it the advantage of the co-design in S5p. The numbers of S5p against the smallest baseline and in the arrays are no longer used. The comparison at the same node stands.
- With half steps in the co-design dividers: S6j.
