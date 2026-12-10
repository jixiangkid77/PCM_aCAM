# S5g protocol: bounds of the node-specific periphery

Frozen before the smoke run. Plan: `experiments/S5g_config.json`; code: `experiments/S5g_periphery.py`.

Inputs, read only:
- `third_party/sky130_fd_sc_hd_lef_s5g`: LEF outlines of sky130_fd_sc_hd cells (source and SHA-256 in its manifest);
- `third_party/sky130_ef_ip_rdac3v_8bit_lef`: LEF outline of a published 8-bit resistor-ladder DAC layout;
- `results/E6_20261024_1032/overhead.csv`: the E6 table sizes and the number of adjustable supplies.

## Why
- S5c, S5e and S5f count the periphery that differs between the two compensation nodes as:
  - input remap: a rewritable table of 2^8 entries, as the area of its flip-flops only (S5f: 40 999 um^2 with 8 bits);
  - supply node: zero.
- Neither is a bound.
  - The flip-flop sum leaves out the write decoder, the read multiplexer, the buffers and the placement density.
  - The supply node needs two adjustable supplies (E6: each branch type has its own V_SL) and a fixed input map.
- S5e post hoc 1 showed that the array decisions of small arrays depend on these areas.
- This plan gives each node-specific block an interval with a stated origin. S5h then asks which array decisions hold over the whole box.

## Blocks
- **T: rewritable table** (input remap; one per array or one per feature column). 256 entries x 8 bits, write port (address a[7:0], data d[7:0], enable) and read port (address ra[7:0], data r[7:0]).
  - Structure of both variants:
    - 8 inverters for the write address;
    - two 4-to-16 predecoders of and4 cells (32 cells) on a[3:0] and a[7:4];
    - 256 and3 cells (low predecode, high predecode, write enable), one per word;
    - 2048 storage cells;
    - per output bit a 256-to-1 multiplexer of mux4 cells in four levels (64 + 16 + 4 + 1 = 85), selects ra[1:0], ra[3:2], ra[5:4], ra[7:6]: 680 cells.
  - **T_lo**: storage in dlxtp_1 latches gated by the word's and3 output; no buffers; density 1 (the sum of the cell outlines).
  - **T_hi**: storage in dfxtp_1 flip-flops; one dlclkp_1 clock gate per word (gate: the word's and3 output); buf_1 trees on every net with more than 4 loads; density 0.5 (area = cell sum / 0.5).
  - Buffer rule: a net with n loads and n > F gets ceil(n / F) buffers, and the net that drives those buffers is treated the same way; F = 4. Loads are the input pins of the cells listed above (buffers excluded).
- **M0: fixed input map** (supply node; one per array or one per feature column).
  - Lower bound 0: the map is built into the taps of the data-line DAC (assumption A8 of the S5f audit; not designed here).
  - **M0_hi**: a ROM as the read multiplexer of T (680 mux4 cells with constant inputs) with the T_hi buffer rule on its select nets, density 0.5.
- **S: supply-line DACs** (supply node; per array). E6 counts two adjustable supplies per cell set.
  - Lower bound 0: the two supplies come from outside the array (pins or a shared reference).
  - **S_hi**: 2 supplies x 2^(10-8) x the outline of the 8-bit ladder DAC (84.615 x 156.255 um). The factor 4 scales a resistor string from 8 to the 10 bits of the S1 reference setting by its number of codes.
- The box of S5h is T in [T_lo, T_hi], M0 in [0, M0_hi], S in [0, S_hi].

## What the intervals are, and are not
- T_lo and T_hi are areas of two concrete standard-cell netlists of the same function, both simulated (R1g). They are not bounds of every possible table. A custom memory array could be smaller than T_lo, and a table with timing closure and routing congestion could be larger than T_hi.
- The density 0.5 is a common placement target, not a measured result. No placement or routing is done.
- The DAC outline belongs to a layout that its repository calls a design example, with 3.3 V devices. No silicon result is known for it. S_hi is an anchor, not an upper bound of every 10-bit DAC that meets the S1 accuracy.
- S5h therefore also reports, per decision, the largest S and the largest T at which it holds, so that other areas can be read off.

## Checks
- **R1g.** Gate-level simulation of the two table netlists, on the same instance list that is counted (zero delay; a write is one enable pulse for T_lo and one clock edge for T_hi):
  - a random word is written to every address and read back;
  - the complement is written to every address and read back, so every bit toggles;
  - for each of the 8 address bits k: every bit of word w is set to bit k of w, written and read back, and then the complement. Any two words then differ in every bit in some pass;
  - 64 random addresses are rewritten and all 256 read back;
  - a write of the complement with the enable low, at every address, changes nothing.
- **R2g.** Every LEF file has the SHA-256 of its manifest; every standard cell is 2.72 um high.
- **R3g.** The 2048 flip-flops of T_hi alone sum to the S5f table (40 999.3216 um^2), and 10/8 of that to the largest E6 table; E6 lists 2 adjustable supplies per cell set.
- **R4g.** Independent check, written from this protocol without reading `S5g_periphery.py`: cell counts, buffer counts, areas and the three intervals, from the LEF files.

The intervals are written only if R1g-R3g pass. They stand only if R4g passes.

## Known before the freeze
- The S5e post hoc 1 thresholds and the S5f array decisions.
- Dev runs in a scratch copy, before these files were final:
  - the intervals: T [50 528, 145 299] um^2, M0 [0, 39 097] um^2, S [0, 105 772] um^2; R1g-R3g passed;
  - the S5f table (40 999 um^2) lies below T_lo;
  - the first version of R1g missed mutations (two swapped multiplexer inputs; a word enable that ignores the write enable), because random words can agree by chance and only 64 addresses were tried with the enable low. The complement pass and the enable-low pass over all addresses were added. A second version still missed swaps of two multiplexer inputs whose words agree in that bit (13 and 9 of 300 random mutations per netlist), so the address-bit passes were added. With them, 150 of 150 random mutations per netlist were detected in the dev copy (one cell each: two inputs swapped, or one input of an and cell replaced by another, or an inverter input tied to the write enable).
  - the first plan had one supply-line DAC. E6 lists two adjustable supplies per cell set, so S_hi counts two.
- An earlier report gave the DAC outline as 15 770 um^2. That value is not in the repository and could not be traced. The pinned LEF gives 13 221.5 um^2, and only that is used.

## Not modelled
- Placement, routing, timing and power of the periphery.
- The logic that computes new table contents or new supply codes at an update, and the replica read-out.
- The regulators or drivers that carry the divider current. Both nodes need them; at the supply node the line voltage rises to D / a, so its drivers carry more current. They are not sized.
- Periphery common to both nodes (data-line DACs, sense amplifiers, precharge, control).

## Record (after the freeze)
