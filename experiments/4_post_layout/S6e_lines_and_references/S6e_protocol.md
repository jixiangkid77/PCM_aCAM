# S6e protocol: supply and ground lines of a row, and the temperature tracking of the references

Plan: `experiments/S6e_config.json`; code: `experiments/S6e_lines_references.py`, `experiments/S6_final_cells.py` (pairs, sign-off conditions, extraction). They use `S5_pex.py`, `S5a_postlayout_ppa.py` (nominal characterization) and `S5d_mc.py` (netlist header, input map), all unchanged.

Inputs, read only: the chosen pairs, sign-off conditions and layouts of the selections of S6d.

## Why
- The selections, the forests and the Monte Carlo use ideal supplies: V_SL, VDD and ground are the same at every cell of a row. The branches of a cell conduct during a search (microamperes per cell), so the lines drop, and the bound moves with the potential of the source lines, of the ground and of VDD.
- The input map and the branch supplies come from a nominal cell at the temperature of the read. A replica at another place of the chip can have another temperature.
- A baseline and a co-design cell differ in both: in the current that they draw, in the width over which the line runs, and in the shift of their bounds per millivolt and per kelvin.

## What is done
- **Cells and conditions.** Every distinct cell, temperature pair and read law of the chosen pairs, at the condition of the sign-off (programmed at P, read at R), without drift and at the drift factor of one year.
- **Sensitivities.** Nominal extracted cell. The conductances of levels 0 to 15 are those verified at P. Both bounds at R from data-line sweeps of ± 1 LSB (1001 points): with all lines at their nominal potentials; with one line 1 mV off (SL_lo, SL_hi, VDD lower, ground higher); and with the input map and the branch supplies of a cell at R + 1 K. The shift is in LSB, of the encoded input.
- **Currents.** The same cell with the match line at ground: currents out of SL_lo, SL_hi and VDD and into ground, on 31 inputs, for every level of one branch with the other branch unconstrained. An unconstrained lower bound is stored at 0.1 uS, an unconstrained upper bound at 40 uS (S6c).
- **Rows.** Forest rows of the five data sets with their test inputs (3 splits, 40 rows and their 40 mirrored neighbours, 40 inputs), levels on the 4 bit grid of the encoding. The SL lines are met3, 0.30 um wide, one of each per row; the ground and VDD rails are met1, 0.30 um wide, shared by two mirrored rows (sheet resistances of the PDK). Every line is tied to a stiff strap at both ends of a section of 4, 8, 16, 32 or 64 cells. Drops from the cell currents at nominal potentials, by superposition; the shift of a bound is the sum of drop times sensitivity over the four lines.
- **Reported.** Per cell and section length: the rms and the largest shift over the constrained bounds, rows and inputs of a data set; the part of the rms that changes with the input at a fixed row and cell (the rest could be programmed away); the largest ground drop; the current of a row.

## Criteria (fixed before the run)
- **Q1e.** `LINES_HELD_<n>` for the baselines and for the co-design cells: the longest section, in cells, at which the rms shift stays at or below 0.05 LSB for every cell of the family, in all data sets and at both drift times, and at every shorter section. 0.05 LSB adds 3 % to an error of 0.2 LSB in the root of the sum of squares. Reported with it: the ratio U to M of the rms at equal section length, and of the longest section in micrometres.
- **Q2e.** The temperature error of the references at which the rms shift over the levels reaches 0.05 LSB, per cell, and its ratio U to M.

## Checks
- **R1e.** Shifts for a line 5 mV off equal five times those for 1 mV within 5 %, or 0.02 LSB where the shift is small (four cases).
- **R2e.** Two mirrored rows of 32 cells solved as one circuit, extracted cells and resistive lines, with the levels and an input of a test sample: every drop within 10 % of the largest drop of its line (four cases). The superposition ignores that a drop reduces the current.
- **R3e.** Independent check (`experiments/S6e_independent/`), written without reading the code of this step.
- Two workers, segments of at most 70 min.

## Not modelled
- The straps themselves and their area: met4 is free above the cells. Vias, and the resistance inside a cell. The data lines carry no static current. Transient drops of the match-line discharge.
- Gradients inside a row, and the temperature dependence of the PCM read (S5k).

## Record (after the freeze)
