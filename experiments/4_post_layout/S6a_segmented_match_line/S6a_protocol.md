# S6a protocol: match-line leakage in the sensing with a segmented match line

Plan: `experiments/S6a_config.json`; code: `experiments/S6a_segmented_rows.py`. It uses the code of S5r (`experiments/S5r_row_leakage.py`, with the S5j code and the E4 row model behind it), unchanged.

Inputs, read only: the confirmed S5r main run `results/S5r_20261217_0952` (plan, job files, decision, independent check), the pools and read-point instruments it names, and the cell areas of the S5p run `results/S5p_each_20261216_1142`.

## Why
- S5r put the leakage of the match line into the sensing. Every final cell then loses accuracy against ideal sensing (0.5 to 4.8 pp right after programming), and in 18 of the 52 pairs of the form `each` the co-design cell is shown to pay over 0.25 pp more for the leakage than its baseline.
- S5w showed that a tighter limit on the leakage weight removes these pairs only together with most of the area result, and does not lower the cost of the leakage itself.
- The leakage of a row adds up over the bounds on one match line. A row divided into segments, each with its own sense amplifier, adds up fewer bounds. This step measures what that does to the cost of the leakage and to the difference between the two designs, on the cells as they are.

## Definitions
- **Row and segments.** A row has N cells, one per feature f = 0..N-1, and 2N pull-downs. A division of the row assigns every cell to a segment. Segment g has m_g cells and 2 m_g pull-downs.
  - `row`: one segment, the undivided match line of S5r.
  - `m16`, `m8`, `m4`: feature f in segment floor(f / m), m = 16, 8, 4. The last segment can be smaller.
  - `m8i`: feature f in segment f mod ceil(N / 8) (interleaved). Reported only; it shows whether the result depends on which features share a segment.
- **Rule of a segment.** The weights of the pull-downs (current over the current of the nominal pull-down at V_sw, both at 0.75 VDD) are those of S5r. For a row that matches under ideal sensing, S_g is the sum of the weights of the bounds in segment g plus w0 for each of its other pull-downs, S_g = sum of w over the n_g bounds in g + (2 m_g - n_g) w0. The segment reads a mismatch if S_g >= 1 + (2 m_g - 1) w0. The row is read as a match if no segment reads a mismatch. For one segment this is the rule of S5r.
- **Sensing premise.** As in S5r, per segment: each segment is sensed when a reference segment of the same design, the same number of cells and the same lumped capacitance crosses VDD / 2.
- **Two readings**, as in S5r: `static`, every weight as it is; `nu`, every analog upper bound at w0. They bracket the leakage of the upper bounds.
- **Arms with a scaled threshold**: `m8_lo`, `m8_hi`, as `m8` static with the threshold of every segment times 0.95 and 1.05. Reported only.
- **Points**: the three conditions of S5r (tt 27 °C; ss 27 > -40 °C, 1.62 V; ff 27 > 85 °C, 1.98 V) at t0 and at one year, with the PCM statistics at s = 1: six points, the label points of S5r. The 300 units (5 datasets, 10 splits, 6 device seeds) and all draws are those of S5r.
- **Loss, cost, statistics**: as in S5r. Loss of an arm: accuracy of the ideal 4-bit CAM minus that of the arm, in pp. Cost of the leakage of a cell: its loss in an arm minus its loss with ideal sensing. Means over the datasets of the means over the splits; percentile intervals from 2000 resamples of the splits within each dataset, with the seed of S5r.
- **Reading of a pair** in a division, over the six points and both readings, as Q1r and Q2r of S5r: Q1 `different` if the interval of loss(M) - loss(U) lies outside ±0.5 pp at any of them, `equal` if inside at all, else `open`; Q2 `above` if the interval of cost(M) - cost(U) lies above 0.25 pp at any of them, `at_most` if at or below at all, else `open`. A pair **fails by the leakage** if at any of them Q2 is `above`, or Q1 is `different` with a positive mean although the two cells are not `different` with a positive mean under ideal sensing.
- **Area of the amplifiers.** No sense amplifier is designed. With an area A per segment, the same in both designs, the area ratio of a full segment of m cells is (m A_M + A) / (m A_U + A), with the layout areas A_U and A_M of the pair. It reaches 0.80 at A = m (0.80 A_U - A_M) / 0.20. Reported per pair, and as the number of pairs at or below 0.80 for A = 0, 10, 25, 50 and 100 um2. Drivers, precharge, reference segments and the logic that joins the segments are in A or not counted.

## What is done
- 52 pairs of the form `each` (43 distinct in cells and read law, 85 cells with their read law), three conditions: 255 jobs. Two workers, segments of the run of at most 70 min.
- Transients of 6 jobs (R4s), then the jobs, then `decide`.
- Smoke: 2 pairs, 3 datasets, 12 units, one transient job; its labels are not read.

## Criteria (fixed before the run)
- **Q1s.** Per scenario and target and for m16, m8 and m4: `NO_PAIR_FAILS` if no pair fails by the leakage, else `PAIRS_FAIL_<n>`. And the largest segment (16, then 8, then 4 cells) at which no pair of any scenario and target fails, or `NONE`.
- **Q2s.** For `row`, m16, m8 and m4: the largest number, over the six points and both readings, of the 85 cells whose cost is shown above 1.0 pp (the level that E4 called first-order).
- What the outcomes mean:
  - A size without a failing pair: with segments of that size the co-design cells of S5p are not shown to pay over 0.25 pp more for the leakage than their baselines, under the sensing premise and at these three conditions. An `open` pair is not shown either way and is counted.
  - Q2s does not compare the designs. It tells whether the leakage is still a first-order cost of the array.
  - The area result of S5p is per cell. With segments it holds together with the amplifier areas reported here; where the ratio passes 0.80 at a small A, the area advantage of that pair does not survive the division, and this is stated wherever the size is recommended.

## Checks
- **R0s.** S5r passed its gate and its independent check; the criteria, the bootstrap and the tie dataset are those of S5r; the totals are 52, 43, 85, 255; the cells of every pair are those of the chosen slot of S5p.
- **R1s.** In every job the arms `is`, `row` and `row_nu` give the counts that S5r stored for the same units, times and setting (correct and changed predictions, and removed pairs), and the pool and instrument have the hashes of S5r.
- **R2s.** The readings of the undivided row computed here (Q1, Q2, failing by the leakage, and every mean and interval) equal those in the decision of S5r within 1e-9 pp for all 52 pairs.
- **R3s.** Independent check (`experiments/S6a_independent/s6a_independent_check.py`), written without reading `S6a_segmented_rows.py`: from the pools and instruments, with the independent weights of the S5r check, the counts of every arm of seeded jobs and units; from the stored counts, every mean, interval, reading, label and area.
- **R4s.** Transients in SPICE: one job per condition and family (U, M) by seeded choice; full segments of 8 and of 4 cells of the breast cancer and digits forests, at t0 and at one year; every analog bound of the segment with its PCM, divider, inverter and pull-down and their mismatch, the other pull-downs with the gate at 0 V, the reference segment in the same netlist. Per size, plain cases (the analog upper bounds hold less than 2 % of S; at least 24): crossing time within 0.05 in ln of t_s (1 + (2m - 1) w0) / S in at least 90 % and a median within 0.02; the others between the predictions of the two readings, within 0.05, in at least 90 %.
- **R5s.** The input files are unchanged at the end.

The labels are written only if R0s, R1s, R2s, R4s and R5s pass, and stand only if R3s passes.

## Known before the freeze
- **Pilot** (2026-12-23, scratch code on the S5r functions; its undivided row gave the stored counts of S5r): two of the 18 pairs that fail in S5r, at ff 85 °C, t0, static weights, all 300 units. These numbers led to this step.

| pair (U node>M node) | quantity (pp) | row | 32 cells | 16 | 8 | 4 |
|---|---|---|---|---|---|---|
| C W15 v1_b+0 0.3, supply>supply | cost of U | 4.18 | 4.04 | 2.38 | 1.13 | 0.56 |
| | cost of M | 4.78 | 4.61 | 2.67 | 1.24 | 0.61 |
| | cost of M - cost of U | 0.60 | 0.57 | 0.29 | 0.11 | 0.04 |
| G W15 v0.6_b+0 0.2, dac_remap>dac_remap | cost of U | 2.57 | 2.48 | 1.47 | 0.71 | 0.44 |
| | cost of M | 3.08 | 2.96 | 1.70 | 0.79 | 0.45 |
| | cost of M - cost of U | 0.51 | 0.48 | 0.23 | 0.08 | 0.02 |

  So I expect no failing pair at 8 and at 4 cells, and possibly some at 16. The iris rows have 4 cells and the pilot shows what follows: their cost (about 1 pp in these cells) is not lowered by any of these divisions.
- **Development runs** (2026-12-24, 01:19 to 01:27 JST; folders not kept in the repository): a smoke run (12 jobs, R0s, R1s and R5s pass) and the first segment of a main run (the 6 transient jobs and 5 of the 255 jobs; R1s passes in all five; no pair was complete and nothing was read from them). A job takes 75 to 92 s with two at a time.
- The transients of that main run are those of the frozen plan (same seed): 168 cases per size, 114 and 111 plain ones, all within 0.05 in ln (medians +0.007 and +0.006, largest 0.037 and 0.039), 54 and 57 others, all between the two predictions; SPICE and the rule on the same side of the threshold in 332 of 336 cases.
- The segment sums of 2 cells and 3 forests (up to 400 matched rows each, every division, both readings) equal a sum over the single pull-downs written separately, within 1e-12.
- Changed after the smoke: the least number of plain cases of R4s does not apply to a smoke run; the readings at amplifier areas of 0 to 100 um2 were added.

## Not modelled
- What S5r lists under Not modelled (offset and timing error of the amplifier, mismatch of the reference, settling, precharge, line resistance, post-layout parasitics in the forests).
- The sense amplifiers, the reference segments and the logic that joins the segments: no circuit, no layout; their energy and delay. The static energy of the dividers, over 98 % of a search in S5a, does not depend on the division.
- A new selection of cells for a segmented row. The relaxed targets (0.4 and 0.6 LSB).

## Record (after the freeze)

### Run
- Frozen at commit e17bdb9 (2026-12-24 01:28 JST), pushed before the smoke run. Independent check and smoke at commit 306c3f3; no amendment.
- Smoke `results/S6a_20261224_0128_smoke`: gate pass; R3s 25536 values, none differs. Its labels are not read.
- Main run `results/S6a_20261224_0129` (01:29 to 05:21 JST): the 6 transient jobs and 255 jobs in three segments with two workers, no failed task, no restart of a job.

### Checks
- **R0s, R5s** pass.
- **R1s**: 255 jobs, 1224000 values of the undivided row and of ideal sensing equal to those stored by S5r, none differs.
- **R2s**: the readings of the undivided row equal the decision of S5r for all 52 pairs, largest deviation 0.
- **R4s**: 168 cases per size (8 and 4 cells). Plain cases 114 and 111, all within 0.05 in ln, medians +0.007 and +0.006, largest 0.037 and 0.039; the 54 and 57 others all between the two predictions; the circuit and the rule on the same side of the threshold in 166 of 168 cases each.
- **R3s** (`independent_check.json`): 24 jobs with 10 units each from the pools (19440 counts), and every number of the decision from the stored counts; 2961307 values in all, none differs.

### Decisions
- **Q1s: `NO_PAIR_FAILS` for segments of 16, 8 and 4 cells in all four scenario and target cells.** The largest segment without a failing pair is 16 cells. With the undivided row 18 of the 52 pairs fail (3, 1, 9, 5 in C 0.2, C 0.3, G 0.2, G 0.3 LSB).
- **Q2s: cells with a cost shown above 1.0 pp at the worst of the six points: 75 of 85 undivided, 43 at 16 cells, 1 at 8 cells, 0 at 4 cells.**

| | row | 16 cells | 8 cells | 4 cells | 8 interleaved |
|---|---|---|---|---|---|
| pairs that fail by the leakage | 18 | 0 | 0 | 0 | 0 |
| Q2: at most 0.25 pp / open / above | 6 / 28 / 18 | 16 / 36 / 0 | 48 / 4 / 0 | 50 / 2 / 0 | 48 / 4 / 0 |
| Q1: equal / open / different | 34 / 10 / 8 | 45 / 0 / 7 | 45 / 0 / 7 | 50 / 2 / 0 | 45 / 3 / 4 |
| largest cost of M - cost of U, median and largest of the pairs (pp) | 0.32, 0.60 | 0.19, 0.29 | 0.09, 0.14 | 0.09, 0.17 | 0.10, 0.18 |
| the same for the 18 pairs that fail undivided | 0.46, 0.60 | 0.20, 0.29 | 0.11, 0.14 | 0.10, 0.17 | |
| cost of a cell at t0, over cells, conditions and both readings (pp) | 0.53-4.78 | 0.34-2.67 | 0.18-1.24 | 0.11-0.61 | |
| median cost at ff 85 °C, t0 / one year, static (pp) | 2.32 / 0.88 | 1.33 / 0.49 | 0.64 / 0.27 | 0.36 / 0.14 | 0.67 / 0.33 |

- The pairs that stay `different` in Q1 at 16 and 8 cells (7) are those in which the co-design cell loses less than its baseline; none of them has the cause leakage.
- At 16 cells most pairs are open in Q2: no pair is shown above 0.25 pp, and 16 are shown at or below it. At 8 cells 48 of 52 are shown at or below it.

### Reported
- **By dataset** (median cell, ff 85 °C, t0, static; row, 16, 8, 4 cells, pp): iris (4 cells per row) 0.74 at every size; wine (13) 0.93, 0.93, 0.22, 0.06; breast cancer (30) 0.36, 0.09, -0.08, -0.02; digits (64) 0.76, 0.20, 0.04, 0.04; synthetic (20) 8.42, 4.50, 2.05, 0.95. The mean over the datasets is carried by the synthetic set, and a row that fits into one segment gains nothing.
- **Which features share a segment** matters little: consecutive and interleaved segments of 8 cells give the same labels.
- **Threshold**: with the threshold of every segment 5 % lower or higher, the median cost at 8 cells (ff 85 °C, t0) is 0.84 or 0.51 pp instead of 0.64.
- **Amplifiers per row**: iris 1 at every size; at 16, 8, 4 cells wine 1, 2, 4; breast cancer 2, 4, 8; digits 4, 8, 16; synthetic 2, 3, 5.
- **Area**: number of the 52 pairs whose full segment stays at or below 0.80 with an amplifier area A per segment in both designs:

| A (um2) | 16 cells | 8 cells | 4 cells |
|---|---|---|---|
| 0 | 52 | 52 | 52 |
| 10 | 51 | 44 | 44 |
| 25 | 44 | 44 | 34 |
| 50 | 44 | 34 | 34 |
| 100 | 34 | 34 | 15 |

  The area at which a pair reaches 0.80 is 7.7 to 4955 um2 at 16 cells (median 349), half of it at 8 and a quarter at 4 cells. The pairs that pass 0.80 first are those with a cell ratio just below it. The last segment of a row can be smaller (breast cancer 6 cells, synthetic 4 at 8 cells per segment) and then carries the same A over fewer cells; counted over whole rows, computed for this Record from the stored areas, the numbers at 8 cells are the same as in the table for wine, breast cancer, digits and synthetic at 25, 50 and 100 um2.

### Reading
- The cost of the row leakage, for both designs, and the excess of the co-design cells over their baselines are properties of the undivided match line, not of the cells alone: with 16 cells per sense amplifier no pair is shown to pay over 0.25 pp more than its baseline, and with 8 cells the cost is shown above 1.0 pp in 1 of the 85 cells.
- The price is one sense amplifier, reference and precharge per segment, in both designs. It is not designed here. The area result of S5p holds for the cells; with segments it depends on A as in the table.
- The statement holds under the sensing premise of S5r and at its three conditions.
- No label of S5p, S5q, S5r or S5w changes. S5r stays the statement for the undivided row.
