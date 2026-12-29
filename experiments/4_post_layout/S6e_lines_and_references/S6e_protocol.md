# S6e protocol: supply and ground lines of a row, and the temperature tracking of the references

Plan: `experiments/S6e_config.json`; code: `experiments/S6e_lines_references.py`, `experiments/S6_final_cells.py` (pairs, sign-off conditions, extraction). They use `S5_pex.py`, `S5a_postlayout_ppa.py` (nominal characterization) and `S5d_mc.py` (netlist header, input map), all unchanged.

Inputs, read only: the chosen pairs, sign-off conditions and layouts of the selections of S6d.

## Why
- The selections, the forests and the Monte Carlo use ideal supplies: V_SL, VDD and ground are the same at every cell of a row. The branches of a cell conduct during a search (microamperes per cell), so the lines drop, and the bound moves with the potential of the source lines, of the ground and of VDD.
- The input map and the branch supplies come from a nominal cell at the temperature of the read. A replica at another place of the chip can have another temperature.
- A baseline and a co-design cell differ in both: in the current that they draw, in the width over which the line runs, and in the shift of their bounds per millivolt and per kelvin.

## What is done
- **Cells and conditions.** Every distinct pair of cells of the array choice, with the read law and encoding of its use with the largest budget (the larger one of its two cells), at the temperature pair of its sign-off (`signoff`) and at the three conditions of S5r (tt 27 °C, 1.8 V; ss, 27 > -40 °C, 1.62 V; ff, 27 > 85 °C, 1.98 V), without drift and at the drift factor of one year. The two cells of a pair are compared at the same condition; at `signoff` each has its own.
- **Sensitivities.** Nominal extracted cell. The conductances of levels 0 to 15 are those verified at P; V0 of the nonlinear read is that of the programmed level. Both bounds at R from data-line sweeps of ± 1 LSB (1001 points): with all lines at their nominal potentials; with one line 1 mV off (SL_lo, SL_hi, VDD lower, ground higher); and with the input map and the branch supplies of a cell at R + 1 K. The shift is in LSB, of the encoded input. The wells follow the rails to which the drawn taps tie them: the n-well VDD, the p-well ground. At the supply node with a nonlinear read the branch supplies hold the replica voltage V* of S6d.
- **Currents.** The same cell with the match line at ground: currents out of SL_lo, SL_hi and VDD and into ground, on 31 inputs, for every level of one branch with the other branch unconstrained. An unconstrained lower bound is stored at 0.1 uS and does not drift, an unconstrained upper bound at 40 uS (S6c) and drifts.
- **Lines.** The SL lines are met3, 0.30 um wide, one of each per row; the ground and VDD rails are met1, 0.30 um wide, shared by two mirrored rows. Two corners of the metal: `typical` with the sheet resistances of the technology file and the drawn widths, and `high` with the high-resistance corner of the design kit (per cell + 18 % for met1, + 34 % for met3); temperature coefficients of the metal resistors of the design kit from 30 °C. The length per cell is the cell width and its share of the tap columns (0.70 um at least every 30 um). Every line is tied to a stiff strap at both ends of a section of 4, 8, 16, 32 or 64 cells.
- **Rows.** Forest rows of the five data sets with their test inputs (3 splits, 40 rows and their 40 mirrored neighbours, 40 inputs; `default_rng([seed, data set, split])`), levels on the 4 bit grid. Drops from the cell currents at nominal potentials, by superposition; the shift of a bound is the sum of drop times sensitivity over the four lines. The level 15 of an encoding that ends at level 14 is digital and left out of the statistics.
- **Reported.** Per cell, condition and section length: the rms and the largest shift over the constrained bounds, rows and inputs of a data set; the part of the rms that changes with the input at a fixed row and cell; the rms change of a shift over the year; the largest ground drop; the current of a row.

## Criteria (fixed before the run)
- **Q1e.** `LINES_HELD_<n>` for the baselines and for the co-design cells: the longest section, in cells, at which the rms shift stays at or below 0.05 LSB for every cell of the family, at every condition, at both corners of the metal, in all data sets and at both drift times, and at every shorter section; `LINES_NOT_HELD_4` if the shortest one fails. 0.05 LSB adds 3 % to an error of 0.2 LSB in the root of the sum of squares. Reported with it, per condition and over the distinct pairs: the ratio U to M of the rms at equal section length, and the longest section of each cell in cells and micrometres; the label at each corner of the metal alone.
- **Q2e.** The temperature error of the references at which the rms shift over the levels reaches 0.05 LSB, per cell and condition, and its ratio U to M over the distinct pairs.

## Checks
- **R1e.** Shifts for a line 5 mV off equal five times those for 1 mV within 5 %, or 0.02 LSB where the shift is small, without drift and at one year (four cases). The sweeps of the 5 mV runs are ± 2.5 LSB; a bound outside them fails the check.
- **R2e.** Two mirrored rows of 32 cells solved as one circuit, extracted cells and resistive lines, with the levels and an input of a test sample: every drop within 10 % of the largest drop of its line or 0.05 mV (four cases). The superposition ignores that a drop reduces the current. Typical metal.
- **R3e.** Independent check (`experiments/S6e_independent/`), written without reading the code of this step.
- Two workers, segments of at most 70 min.
- Corrected on 2026-12-24 at 20:40 JST, before the main run, after the independent check of the smoke run: V0 of the read had followed the drifted conductance, the p-well had stayed at 0 V, the tap columns and the temperature of the metal were left out, and every cell was read at its own sign-off pair only. At 23:50 JST: the high-resistance corner of the metal, and the wider sweep of R1e, which had left out the bounds beyond ± 1 LSB.

## Amendment 1 (2026-12-28, 10:25 JST; before any run on the selections of S6d)
- To limit the run time, the run takes one pair per scenario, target and node of the baseline instead of every chosen pair (`--pairs typical`): the two cells that most groups of that slot choose together, in the group where the larger of their two sign-off budgets is largest. Ties go to the smaller area ratio. The rule uses the stored selection only.
- Selection: `results/S6d_uniform_each_20261226_1500`. The rule gives eight pairs with 13 different cells. They stand for 33 of the 58 chosen pairs of groups and cells. In a slot at the input remap all groups choose the same two cells; at the supply node four to six of 10 to 12 do.
- The independent check derives the pairs with its own version of the rule (`S6d_independent/typical_pairs.py`).
- Q1e and Q2e are over these cells and pairs.

## Amendment 2 (2026-12-29, 13:55 JST; after the runs on the typical pairs)
- **Every chosen pair of both final selections** (`--pairs all`): `results/S6d_uniform_each_20261228_1929` and `results/S6d_decoupled_each_20261227_0815`, with their later rounds (S6d, amendment 4) where cells exceed their limit. The labels are then over all final cells; those over the typical pairs stay in the Record as a first sample.
- Results of the earlier runs are used again where cell, read law, conditions, pools and settings are the same.

## Not modelled
- The straps themselves and their area: met4 is free above the cells. Vias, and the resistance inside a cell. The data lines carry no static current. Transient drops of the match-line discharge.
- In the drawn array the ground rail and the VDD rail of a row are shared with two different neighbours; here one neighbour shares both. The body current and the discharge of the match line.
- Gradients inside a row, and the temperature dependence of the PCM read (S5k).

## Record (after the freeze)

### 2026-12-28: `results/S6e_20261228_1023` (typical pairs of `S6d_uniform_each_20261226_1500`; run 2026-12-28, 18:23 to 19:15 JST)
- Eight pairs with 13 cells, seven of the pairs different; 56 cases. R1e (5 mV against five times 1 mV): largest deviation 0.030 LSB, within the limits of the plan; R2e (two rows of 32 cells as one circuit) passes in the four cases tested. R3e: 165,748 values, 0 differ; eight cases and all line tests simulated again.
- **Q1e: `LINES_HELD_8`** for the baselines and for the co-design cells, at both corners of the metal. With a strap every eight cells the rms shift stays at or below 0.034 LSB (baselines) and 0.022 LSB (co-design), at every condition, data set and drift time.
- At equal section length the lines shift the bounds of a baseline about three times as much as those of its co-design cell (median of the seven pairs over the four conditions 2.84 to 3.35, all pairs 1.6 to 6.9). The step from 8 to 16 cells is larger than this advantage in part of the cells only: five of the seven co-design cells hold a section of 16 cells at every condition and at both corners, a sixth one at the typical corner of the metal, and none of the six baselines does. The label is that of the worst cell (M supply 0.3 k8 INV_Sn4 1.68/2).
- **Q2e.** The error of the reference temperature that costs 0.05 LSB is at least 0.35 K for the baselines and 0.69 K for the co-design cells (0.35 to 1.07 K and 0.69 to 2.75 K over cells and conditions). The median ratio of a pair is 2.4 to 3.2 in favour of the co-design; in one pair at the pair of its sign-off temperatures it is 0.86.
- For the sections of eight cells of a segmented match line (S6a, S6g) a strap at every segment boundary is thus enough for both designs.
