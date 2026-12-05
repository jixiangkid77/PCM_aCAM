# S4s protocol: sky130 layouts of the U and M cells of the decided groups

Frozen before the smoke run. The plan is `experiments/S4s_config.json`. The code is `experiments/S4s_layout.py` and the package `src/pcm_acam/sky130_layout/`:
- `geom.py`: rules, device blocks;
- `cell.py`: placement and assembly;
- `router.py`;
- `magic_io.py`: magic and netgen runs;
- `verify.py`, `search.py`, `plot.py`, `tech.py`.

The magic technology file is `third_party/sky130A_magic_tech_c9b68fa/` (open_pdks, 2020-12-30; see its manifest). The cells and their stored footprint ratios come from `results/S4r_20261204_1636/posthoc_area/area.json`; the device sizes come from `experiments/S4r_posthoc_area.py`.

## Why
Every co-design step counts the area of a 6T2M cell as the sum of its six transistor footprints, (L + 0.58)(W + 0.26) um^2 each.

After the S4r run, `S4r_posthoc_area.py` bounded with simple models how the ratios M/U of the selected cells move under a layout. For S4md, and for C and I25 at 0.3 LSB, the combined model (device spacing plus shared diffusion) put the ratios near or above 0.80. Only drawn layouts settle it.

## What is done
1. **Cells.** The U and the M of every group in `area.json`: 146 groups, 56 distinct cell keys. A key that differs from another only in its number format (for example 10.0 and 10) is laid out separately. W and L of each transistor come from `S4r_posthoc_area.devices()` and are snapped to the nearest 5 nm.
2. **Floorplan family** (the same for U and M):
   - Rails and rows: a met1 ground rail centred on the bottom edge and a met1 supply rail centred on the top edge. Rows are mirrored about both rails.
   - nMOS band: the five nMOS in one band, as three blocks bottom-aligned 0.235 um above the ground rail centre:
     - **D**, the dividers: `line1`-`line4` (one strip, both dividers with f fingers each, ground regions shared) or `stack` (two strips under one gate poly);
     - **N**, the inverter nMOS: 1-6 fingers;
     - **P**, the pull-downs: 1-4 fingers each, ML regions shared.
   - pMOS: in a full-width n-well row along the top edge, with 1 or 2 fingers.
   - Gate contacts: same-net gates of a block share a poly bar with one poly contact, over a region whose li does not go up. The pMOS gate contact is on a narrow tab, or on a bar for 2 fingers.
   - Variants also differ in the order of D, N and P, the position of the pMOS (left, centre, right) and its mirror image. A block variant whose finger width falls below 0.42 um is not drawable.
   - Fixed for every variant:
     - ML is a met1 rail across the cell; DL is a met2 rail down the cell.
     - SL_lo and SL_hi are met3 lines across the cell, over 0.40 um met2 landing pads at X and Y. The PCM devices themselves are not drawn: sky130 has no PCM layer.
     - Ground and supply straps are drawn straight to the rail centre lines.
     - There are no taps in the cell.
   - Details: `layout` in the config.
3. **Routing.** A gridded A* router on li, met1 and met2. Width and spacing hold by construction (Chebyshev distance to every shape of another net). Nets ML and DL are routed first, then X, Y and Z (the first of six orders that routes), then the PCM pads. Same-net gaps below the spacing rule are filled afterwards. Grid and costs: config.
4. **Search** (per cell, the same settings for U and M):
   - The drawable variants are sorted by the area of their device placement, which routing can only enlarge.
   - Each variant is routed with an extra pMOS height of 0, 0.2, 0.4, 0.8, 1.2 um until it routes; the routed layout is then verified.
   - The smallest verified layout is kept. The search stops when the next variant cannot be smaller, or after 40 routed variants.
5. **Verification** (both must pass):
   - **DRC**, with the magic deck of the technology file, flattened. Two arrays, each of four rows: normal, mirrored about the supply rail, normal, mirrored.
     - Abutment array: columns tap, cell, cell, tap; style `drc(fast)`. All rules except taps and latch-up.
     - Tap array: columns tap, cell, tap, cell, tap; style `drc(full)`. Adds n-well taps, contacted taps, and the 15 um latch-up distances.
     - Tap column: 0.70 um wide, with a p+ tap on the ground rail and an n+ tap in the n-well. ML and SL pass through.
   - **LVS**: magic extraction (`ext2spice lvs`) against a reference netlist with one instance per drawn finger, compared in netgen 1.5.133. Settings: source/drain permutation; W and L within 1 nm. Pass: "Circuits match uniquely".
6. **Area.** The cell pitch W x H of the kept layout. For every group, the layout ratio is A_M / A_U.

## Checks (gate)
- **R1**: `area.json` has 146 groups and 56 distinct cells. The footprint ratio rebuilt from `devices()` equals the stored ratio of every group within 1e-12.
- **R2**: magic is 8.3.105 and netgen 1.5.133. The technology file has the SHA-256 of the config and of the manifest.
- **R3**: the DRC of the abutment array finds at least one error when a li rectangle is planted 0.10 um from a li shape of X in the first verified layout.
- **R4**: LVS does not match the first verified layout against its reference with X and Y swapped at one divider.

The decisions are made only if R1-R4 pass.

## Criteria
- **Q1**: LAYOUTS_CLEAN if every one of the 56 cells has a verified layout. Otherwise LAYOUTS_MISSING_<cells>.
- **Q2** (per set, in the S4r order):
  - LAYOUT_SAME_SIDE if no group's ratio lies on the other side of 0.80 (<= 0.80 against > 0.80) in layout than in footprint.
  - Otherwise LAYOUT_CHANGES_SIDE_<n>, with the groups and both ratios.
  - Reported with the footprint and layout ranges and the counts <= 0.80.
- **Reported**:
  - Per cell: W, H, area, footprint, footprint / area, the variant, the variants routed and tried with their outcome, and the drawn against design W and L.
  - Per group: both ratios.
  - S1: the ratios with a tap column shared by n cells of a row, n = max(1, floor((30 - 0.70) / W)): area H (W + 0.70 / n).

## Known before the freeze
- The generator was developed on the S4md pair of the smoke run: U `dac_remap|0.3|10.0|INV_Sn2` and M `dac_remap|0.2|2.0|INV_S|0.42|2.0`. It was then tried on five more cells: U k256 `INV_Sn12` 6.72/2.4, M k8 `INV_Sx4` 1.68/8, M k4 `INV_Sn8` 1.68/8, U k24 `INV_Sn8` 2.0576/0.7348, and M k4 `INV_Sx2` 0.84/1. Each routed at the smallest pMOS height of its best variant and was DRC-clean in both arrays with an LVS match.
- Changes made during development after a DRC or LVS finding:
  - Ground and supply straps are drawn, not routed: mirrored vias off the rail centre line were 0.11 um apart.
  - The n+ tap of the tap column was moved: n-well enclosure at the array edge.
  - The router grid gained the pin centre lines and a bend cost: li width errors from wires 15-75 nm off a contact strip.
  - The arrays have four rows: n-well width at an outer edge.
  - The single tap column at each end became two DRC arrays: latch-up distance in wide cells.
  - A cell is now written from scratch every time: an earlier cell was loaded and painted over.
- One change was made for area, the same for both cells: the one-finger pMOS contact moved from a full-width bar to a tab, which lowered the pMOS row by 0.325 um. With it, the S4md pair went from 18.86 and 17.56 um^2 to 17.47 and 16.07 um^2.
- The device-placement areas of all 56 cells (the lower bounds of the search) were computed during development. If every cell routes and verifies at that area, the ratios per set are:

| Set | Groups | Footprint | <= 0.80 | Placement | <= 0.80 |
|---|---|---|---|---|---|
| S4md | 4 | 0.753-0.785 | 4 | 0.852-0.920 | 0 |
| S4me | 20 | 0.621 | 20 | 0.643 | 20 |
| I25 model | 24 | 0.601-0.761 | 24 | 0.648-0.876 | 23 |
| C | 24 | 0.469-0.956 | 23 | 0.565-1.029 | 23 |
| G | 24 | 0.304-0.516 | 24 | 0.403-0.597 | 24 |
| C 0.1 LSB | 12 | 0.389-0.525 | 12 | 0.469-0.607 | 12 |
| G 0.1 LSB | 2 | 0.470-0.521 | 2 | 0.580-0.636 | 2 |
| I25 0.1 LSB | 24 | 0.564-1.491 | 20 | 0.668-1.692 | 2 |
| I45 0.1 LSB | 12 | 0.543-2.130 | 10 | 0.628-2.257 | 1 |

  The run verifies these with drawn, checked layouts. The decisions are therefore largely known; what the run adds is that each area belongs to a layout that passes DRC and LVS.

## Limitations stated in advance
- One floorplan family and one router. A hand layout may pack differently, especially the long dividers and pMOS of M cells: in development their footprint / area was about 0.6-0.7, against 0.7-0.8 for U. The family and every setting are the same for U and M.
- No diffusion is shared between blocks (for example N and P ground regions). No butted taps.
- The DRC deck is the magic deck of December 2020. There is no foundry sign-off deck.
- The PCM devices are not drawn. A PCM element that needs more room than the cell offers above its transistors would set the area instead.
- Taps are outside the cell, in tap columns; S1 gives their share. Array periphery (drivers, sense) is not included.
- W and L are snapped to 5 nm. A device of f fingers can differ from its design width by up to f x 2.5 nm.

## Record (after the freeze)

### Amendment 1 (2026-12-05, after the first main run; no decision was made from that run)
- **First main run.** `results/S4s_20261205_2242`: all 56 cells got a verified layout, but the gate failed at R3, so the run made no decisions (`decided: false`).
- **Cause.** The control found no place to plant its rectangle in the first layout (c00). The frozen rule looked only to the left and right of li shapes of X, at their bottom edge, and every such place in c00 lay within 0.17 um of another li shape. A control that cannot plant its error says nothing about the DRC. The rule was too narrow; this is a fault of the control, not of the checks it tests.
- **Change.**
  - R3 plants a 0.17 um li square 0.10 um from the first li shape (in sorted order) that has room beside, above or below it, inside the cell, at least 0.17 um from every other li-plane shape.
  - R3 passes if the DRC of the abutment array reports li.3 in every layout.
  - R4 (X and Y swapped at one divider) likewise runs on every layout.
  - Both controls now cover every layout instead of the first one only, which is stronger than the frozen check.
- **Tried before the rerun.** The amended search was tried on the 56 layouts of the first run, rebuilt from their stored variants (W and H reproduced). It found a place in every one.
- **Known.** The first run printed its Q2 lines, the same as the device-placement areas listed above in every set. Nothing else in the plan, the code or the criteria changed, and the layouts are deterministic.
- **Rerun.** A smoke run and a main run with the amended script; the hashes are in their `run_info.json`.

### Run
- Amended smoke run `results/S4s_20261205_2250_smoke`, then the amended main run `results/S4s_20261205_2250` (2026-12-05 22:50-22:56 JST, 2 workers, 575 s of cell searches).
- R1-R4 pass. In all 56 layouts the controls found the planted li error (li.3) and rejected the planted swap.
- Every cell has the same variant, W and H as in the first main run.

### Decisions
- **Q1**: LAYOUTS_CLEAN. All 56 cells have a layout with zero DRC errors in both arrays and an LVS unique match.
- **Q2** (ratio M/U; counts are groups <= 0.80):

| Set | Groups | Footprint | <= 0.80 | Layout | <= 0.80 | Label |
|---|---|---|---|---|---|---|
| S4md | 4 | 0.753-0.785 | 4 | 0.852-0.920 | 0 | LAYOUT_CHANGES_SIDE_4 |
| S4me | 20 | 0.621 | 20 | 0.643 | 20 | LAYOUT_SAME_SIDE |
| I25 model | 24 | 0.601-0.761 | 24 | 0.648-0.876 | 23 | LAYOUT_CHANGES_SIDE_1 |
| C | 24 | 0.469-0.956 | 23 | 0.565-1.029 | 23 | LAYOUT_SAME_SIDE |
| G | 24 | 0.304-0.516 | 24 | 0.403-0.598 | 24 | LAYOUT_SAME_SIDE |
| C 0.1 LSB | 12 | 0.389-0.525 | 12 | 0.469-0.607 | 12 | LAYOUT_SAME_SIDE |
| G 0.1 LSB | 2 | 0.470-0.521 | 2 | 0.580-0.636 | 2 | LAYOUT_SAME_SIDE |
| I25 0.1 LSB | 24 | 0.564-1.491 | 20 | 0.668-1.692 | 2 | LAYOUT_CHANGES_SIDE_18 |
| I45 0.1 LSB | 12 | 0.543-2.130 | 10 | 0.628-2.257 | 1 | LAYOUT_CHANGES_SIDE_9 |

  The groups that change side:
  - S4md: all four.
  - I25 model: W14, nonlinear, 0.2 LSB (0.761 -> 0.876), the S4md pair of that point.
  - I25 0.1 LSB: the 18 W15 grid-read groups (0.768 -> 0.865).
  - I45 0.1 LSB: the 9 W15 grid-read groups (0.746 -> 0.830).

  Every change is from <= 0.80 to > 0.80.

### Reported
- **Cells.**
  - Area: U 17.47-113.97 um^2, M 14.88-69.15 um^2.
  - Footprint / area: U 0.673-0.827 (median 0.741), M 0.592-0.714 (median 0.624).
  - Every kept layout routed at the smallest pMOS height of its variant.
  - Variants: all U cells D line1; M cells D line1 or stack; N 1-4 fingers; P and the pMOS one finger.
  - Drawn against design: every length is exact, and every total width is within 5 nm (finger widths on the 5 nm grid).
- **Ratios.** Every ratio is higher in layout than in footprint, by 0.018-0.201 (a factor 1.025-1.327). By set: S4md +0.099 to +0.135, S4me +0.023, C +0.018 to +0.112, G +0.062 to +0.126, I25 model +0.047 to +0.115.
- **Pairs.**

| Group | U (cell, um^2) | M (cell, um^2) | Footprint ratio | Layout ratio |
|---|---|---|---|---|
| S4md linear, 0.2 LSB | c44, 17.47 | c14, 14.88 | 0.753 | 0.852 |
| S4md linear and nonlinear, 0.3 LSB | c35, 17.47 | c07, 16.07 | 0.785 | 0.920 |
| S4md nonlinear, 0.2 LSB | c33, 22.77 | c00, 19.95 | 0.761 | 0.876 |
| S4me | c39, 29.85 | c23, 19.20 | 0.621 | 0.643 |
| Failing C group | c29, 28.60 | c03, 29.44 | 0.956 | 1.029 |

- **C and G at 0.2-0.3 LSB.** 47 of 48 groups are <= 0.80 (0.403-0.765); the failing group is 1.029. C at 0.3 LSB: 0.710-0.765.
- **Isothermal 0.1 LSB (I25, I45).** No ratio changes its side of 1: those below 1 go from 0.543-0.768 to 0.628-0.865, those above from 1.242-2.130 to 1.408-2.257.
- **S1** (tap columns: 2-5 cells per column, widest cell 13.93 um). Ratios move by at most 0.007 (for example C 0.565-1.029 becomes 0.563-1.031), and no group changes side against its layout ratio.

### Implementation notes (no decision changes)
- **Cell c22** (M, remap, D 0.3 V, k4, INV_Sn2, 0.84/1) kept its third variant, 17.8352 um^2 (+0.16 %).
  - Its two smallest variants, 17.8068 um^2, failed the DRC with mcon.2: two mcons 0.08 um apart.
  - Cause: within one path, the router can place an mcon up and another down on a short met1 hop, because the via-spacing mask is renewed only between paths.
  - The DRC caught it and the frozen code was not changed. The ten G groups that use c22 would move by at most 0.001.
- The first main run (gate failed at R3) has the same layouts. It stays in `results/` as the record of amendment 1.

### Reading
- **Footprint against layout.** The transistor footprint understates small cells more than large ones. Rails, the n-well row, gate contacts and spacing add an area that does not scale with the devices: the footprint is 0.59-0.71 of the layout for the M cells and 0.67-0.83 for the U cells. Every ratio therefore rises in layout.
- **Level 15 not programmed (S4md, and the I25 W14 groups at 0.2 LSB).** At 0.2-0.3 LSB the co-design needs 0.85-0.92 of the baseline's area in these layouts, above 0.80.
- **All 16 levels programmed (S4me).** It needs 0.64.
- **Across temperatures (C and G at 0.2-0.3 LSB).** 47 of 48 groups stay at or below 0.80 (0.40-0.77). In the failing group the co-design cell becomes larger than the baseline (1.029).
- **0.1 LSB.** The isothermal grid-read groups move above 0.80 (0.83-0.87), and the linear-read groups stay above 1.
- **Scope.** These are the layouts of one generator, the same for both cells. A hand layout may pack the long devices of the M cells better than this family, which would lower the ratios. The numbers above are what this generator, checked by DRC and LVS, gives.
