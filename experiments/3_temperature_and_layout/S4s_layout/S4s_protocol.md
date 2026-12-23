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

### Audit of the amended run (two independent reviews; each finding checked)
- Review A (code, design rules, verification) and review B (blind recomputation, then interpretation) read the repository at commit 00eccfc and changed no file. B hashed its blind results (SHA-256 d2854e9b460c232dd32a4e9c69c151b660560df26e816fb315f8e9940078e593) before it opened the outputs of the run.
- Both reproduced every number of `decision.json`, `groups.json` and `cells.json` (B bit for bit). B also re-ran magic on all 56 layouts (abutment array with drc(fast) and drc(full), tap array with drc(full)): no error, and the re-extraction gave the stored netlists.
- Each finding was checked here, the checks with `experiments/S4s_posthoc_checks.py` (`results/S4s_20261205_2250/posthoc_checks`, commit 8a60491):

| Finding | Check | Effect on run 2250 |
|---|---|---|
| The LVS pass test is the text "Circuits match uniquely", which netgen also prints with property errors. The W and L tolerance `{w 0.001} {l 0.001}` is relative (0.1 %), not 1 nm as "What is done" 5, the config and `magic_io.py` say. | All 56 reports end with "Circuits match uniquely." and have no property error. In all 56 cells the extracted devices (model, W, L) equal the reference devices. | None |
| drc(fast) on the abutment array also leaves out the hole and wide-metal rules, not only taps and latch-up. | drc(full) on the 56 abutment arrays: no error. | None |
| The deck does not check the layers magic generates when it writes GDS: NPC, NSDM, PSDM, LVTN. | Own KLayout check (`sky130_layout/derived.py`) of these layers and the contact cuts against the SkyWater periphery rules, in the hierarchical and the flattened GDS of both arrays. 52 cells: no finding. c55: NPC spacing 0.176 um (npc.2, 0.27 um) in all four GDS. c17: an NSDM sliver 5 nm wide (n/psd.1) where the cell meets the n+ tap of the tap column, in the tap array, both GDS. c23 and c52: NPC 0.21 and 0.18 um apart across the boundary of two cells, in the hierarchical abutment array only. The flattened GDS merges them. Cuts: no finding. | Q1 holds for the deck, but c55 and c17 break these rules: amendment 2. |
| The Reading: "fixed overhead" does not explain why the six ratios above 1 also rise; "the I25 W14 groups at 0.2 LSB" is overstated; the 0.1 LSB bullet is incomplete; the Scope bullet is one-sided; the margins to 0.80 and the number of distinct cell pairs behind the side changes are missing. | Confirmed against the numbers. | Reading of amendment 2 |
| Amendment 1, "Known": the first run's Q2 lines equal the placement table in every set. G's upper end is 0.598 in both runs against 0.597 in the table (c22). | Confirmed. | None |
| "Every length is exact" holds against the length snapped to 5 nm. c54 (1.1225 um) is drawn 1.120 um, a tie rounded to even. | Confirmed. | None |
| The docstring of `verify.py` says "3 x 2 mirrored array" (the arrays have four rows). The config's `layout.rails` distances are between line centres. | Confirmed. | None |
| Via spacing within one routed path and diagonal notch fills hold through the DRC, not by construction (c22). | Already in the Record. | None |
| Latent: a one-finger pMOS tab assumes L >= 0.33 um (an assert). | Every pMOS here has L >= 4 um. | None |

### Amendment 2 (2026-12-06, after the audit; before any rerun)
- **Why.** Q1 states that every cell has a layout that is clean under the sky130 rules. The deck does not check the layers magic generates. Two kept layouts (c55, c17) break those rules in the flattened arrays, the same geometry the DRC checks. The frozen checks therefore did not establish what Q1 states. The LVS pass test and the DRC style of the abutment array are tightened at the same time; neither changed a result of run 2250.
- **Change.** Only the checks change. The plan, generator, router, search order, settings and criteria stay as they are.
  1. A layout passes only if, in addition, the layers magic generates and the contact cuts (`derived.py`, 28 rules) have no finding in the flattened GDS of both arrays.
  2. Both arrays use drc(full), and so does R3.
  3. LVS passes only if netgen's report ends with "Circuits match uniquely." without property errors, and the extracted devices (model, W, L) equal the reference devices.
  4. **R5** (control): in the stored layouts of run 2250 the check finds npc.2 in c55 (flattened GDS, both arrays), n/psd.1 in the tap array of c17 (flattened) and npc.2 in the hierarchical abutment array of c23. The decisions are made only if R1-R5 pass.
  5. **S2** (sensitivity; no decision): where a kept layout has findings in the hierarchical GDS only, the cell is searched again with the hierarchical GDS of both arrays also clean. S2 reports the group ratios with those areas.
  6. The run information records the name of the work directory, not its path.
- **Why the flattened GDS decides.** The DRC runs on the flattened arrays, and the flattened GDS is a mask that magic writes for these layouts. The hierarchical findings come from magic generating NPC cell by cell: two NPC regions of neighbouring cells that are closer than 0.27 um are merged in the flattened GDS, as npc.3 asks, but not in the hierarchical GDS. S2 shows what requiring the hierarchical GDS would change.
- **Known before the rerun.**
  - From the post hoc checks above: with the amended checks, the kept layouts of c55 and c17 fail and every other kept layout passes; c23 and c52 go to S2. Their next variants are not known.
  - A kept area can only grow, or the cell has no layout. Every smaller layout either failed a weaker check or has a lower bound above the old kept area.
  - c55 is the U of one G group (0.428), and c17 the M of two I25 0.1 LSB groups (1.408, 1.456). A larger c55 lowers that G ratio, and a larger c17 raises those two, so no decision can change unless a cell has no layout.
  - In S2: c23 is the M of 50 groups (S4me 0.643, C at 0.3 LSB 0.710, I25 model 0.648), and c52 is the U of two C groups (0.582). A larger c23 raises those ratios, and a larger c52 lowers them.
- **Rerun.** A smoke run and a main run of the amended script; the hashes are in their `run_info.json`. Run 2250 stays in `results/` as the record of this audit.

### Run (amendment 2)
- Smoke run `results/S4s_20261206_0007_smoke`, then the main run `results/S4s_20261206_0007` (2026-12-06 00:07-00:18 JST, 2 workers, 1069 s of cell searches and 48 s of S2 searches), with the code frozen in commit 2e1933c; the hashes in `run_info.json` are unchanged at the end of the run.
- R1-R5 pass. In all 56 layouts the controls found the planted li error (li.3, now with drc(full)) and rejected the planted swap; R5 found the three expected findings.
- 54 cells have the same variant, W and H as in run 2250. c55 and c17 failed with their two smallest variants and kept the third:
  - c55 (U, supply, 0.3 V, k64, INV_Sn8, 3.36/1.2): npc.2 in both arrays; 8.90 x 5.06 um became 8.91 x 5.06 um, 45.03 -> 45.08 um^2 (+0.11 %).
  - c17 (M, remap, 0.3 V, k2, INV_Sn8, 1.68/4): the NSDM sliver in the tap array; 13.93 x 3.12 um became 13.97 x 3.12 um, 43.46 -> 43.59 um^2 (+0.29 %).
- Every kept layout: no DRC error in either array (drc(full)), no finding in the flattened GDS, an LVS unique match without property errors, and the extracted devices equal to the reference devices.
- Findings in the hierarchical GDS remain in c23 and c52 only (npc.2 across the cell boundary of the abutment array); both went to S2.

### Decisions (amendment 2; the run of record)
- **Q1**: LAYOUTS_CLEAN.
- **Q2**: the same labels and the same groups that change side as in run 2250 (all from <= 0.80 to > 0.80):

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

  Three ratios differ from run 2250: G W15|linear|0.2 (c55) 0.4283 -> 0.4278, and the two I25 0.1 LSB W15|linear groups (c17) 1.4080 -> 1.4121 and 1.4560 -> 1.4602. No range, count or label changes.

### Reported (amendment 2)
- **Cells.**
  - Area: U 17.47-113.97 um^2, M 14.88-69.15 um^2. Footprint / area: U 0.673-0.827 (median 0.741), M 0.592-0.714 (median 0.624).
  - 53 cells have the smallest device-placement area of the family; c22, c17 and c55 kept their third variant. Every kept layout routed at the smallest pMOS height of its variant.
  - Variants: all U cells D line1; M cells D line1 or stack; N 1-4 fingers; P and the pMOS one finger.
  - Drawn against design: every length equals the design length snapped to 5 nm (c54: 1.1225 um, a tie, is drawn 1.120 um), and every total width is within 5 nm.
- **Ratios.** Every ratio is higher in layout than in footprint, by 0.018-0.201 (a factor 1.025-1.327), the six above 1 included. By set: S4md +0.099 to +0.135, S4me +0.023, I25 model +0.047 to +0.115, C +0.018 to +0.112, G +0.062 to +0.126, C 0.1 LSB +0.080 to +0.088, G 0.1 LSB +0.110 to +0.115, I25 0.1 LSB +0.097 to +0.201, I45 0.1 LSB +0.084 to +0.158.
- **Pairs.** As in run 2250: S4md linear 0.2 LSB c44/c14 17.47/14.88 um^2 (0.753 -> 0.852); S4md 0.3 LSB c35/c07 17.47/16.07 (0.785 -> 0.920); S4md nonlinear 0.2 LSB c33/c00 22.77/19.95 (0.761 -> 0.876); S4me c39/c23 29.85/19.20 (0.621 -> 0.643); the failing C group c29/c03 28.60/29.44 (0.956 -> 1.029).
- **C and G at 0.2-0.3 LSB.** 47 of 48 groups are <= 0.80 (0.403-0.765); the failing group is 1.029. C at 0.3 LSB: 0.710-0.765.
- **Isothermal 0.1 LSB (I25, I45).** No ratio changes its side of 1: those below 1 go from 0.543-0.768 to 0.628-0.865, those above from 1.242-2.130 to 1.412-2.257.
- **S1** (tap columns: 2-5 cells per column, widest cell 13.97 um). Ratios move by at most 0.0063, and no group changes side against its layout ratio.
- **S2** (hierarchical GDS also required). c23 (M) 19.20 -> 20.17 um^2 (+5.1 %, its fifth routed variant) and c52 (U) 27.64 -> 28.02 um^2 (+1.4 %, its third). 52 groups move: S4me 0.643 -> 0.676 (20 groups), I25 model 0.648 -> 0.681 (20), C at 0.3 LSB 0.710 -> 0.745 (10), C W14 and W15 linear 0.2 LSB 0.582 -> 0.574 (2). No group changes side of 0.80.
- **Side changes and margins.** The 32 groups that change side use 6 cell pairs. These are 5 distinct designs: c33/c00 and c34/c04 are the same cells, written with different number formats. The 27 changes at 0.1 LSB come from two pairs that share the M cell c06. The table gives the change of the M area, at a fixed U, that puts each pair on the other side of 0.80:

| Pair (M/U) | Groups | Layout ratio | Change of M |
|---|---|---|---|
| c11/c36 | I25 model W14 linear and nonlinear 0.3 LSB | 0.786 | +1.7 % |
| c06/c26 | I45 0.1 LSB, 9 W15 groups | 0.830 | -3.6 % |
| c15/c46 | C W14 linear 0.3 LSB, I25 model W14 linear 0.2 LSB | 0.765 | +4.6 % |
| c11/c37 | C W14 nonlinear 0.3 LSB | 0.761 | +5.1 % |
| c14/c44 | S4md linear 0.2 LSB | 0.852 | -6.1 % |
| c06/c27 | I25 0.1 LSB, 18 W15 groups | 0.865 | -7.5 % |
| c00/c33, c04/c34 | S4md and I25 model W14, nonlinear 0.2 LSB | 0.876 | -8.7 % |
| c23/c38 | C W15 0.3 LSB, 10 groups | 0.710 | +12.7 % |
| c07/c35 | S4md 0.3 LSB | 0.920 | -13.0 % |

### Reading (amendment 2; replaces the Reading of run 2250)
- **Footprint against layout.** The footprint is 0.59-0.71 of the layout area for the M cells and 0.67-0.83 for the U cells. Within each role larger cells pack better, but at equal area the M cells pack worse than the U cells in this family (near 29 um^2: U c29 0.721 against M c01 0.601 and c03 0.670; near 66-75 um^2: U c24 0.812 and c25 0.794 against M c02 0.670, c05 0.672 and c06 0.714). The layout ratio is the footprint ratio times the utilisation of U over that of M, so every ratio rises, by a factor 1.03-1.33, the six above 1 included. The run does not show which feature of the M cells costs the area; the limitation stated in advance pointed to their long dividers and pMOS.
- **Level 15 not programmed.** S4md (all four groups) and the I25 model W14 nonlinear 0.2 LSB group, which uses the same pair of designs as S4md nonlinear 0.2 LSB, rise to 0.85-0.92, above 0.80. The other three I25 model W14 groups stay at 0.765-0.786.
- **All 16 levels programmed (S4me).** 0.643 (S2: 0.676).
- **Across temperatures (C and G at 0.2-0.3 LSB).** 47 of 48 groups stay at or below 0.80 (0.403-0.765). In the failing group the co-design cell is larger than the baseline (1.029).
- **0.1 LSB.** The isothermal W15 grid-read groups move above 0.80 (I25 0.865, I45 0.830). The isothermal W14 nonlinear groups (I25 0.668, I45 0.628) and C and G at 0.1 LSB (0.469-0.636) stay at or below 0.80. The linear-read groups stay above 1.
- **Margins.** Several labels rest on a few per cent of one cell's area (table above). Some margins are smaller than the packing difference between U and M in this family (median utilisation 0.741 against 0.624).
- **Scope.**
  - Each area is an upper bound on the smallest layout of that cell that passes these checks, given by one generator. The ratio of two upper bounds can move either way: a denser layout of the M cells would lower the ratios, and a denser layout of the U cells would raise them.
  - 53 of the 56 areas equal the smallest device placement of the family. The run therefore shows that these placements route and pass the checks; it does not explore other layout styles.
  - The 32 side changes rest on five distinct designs, and one other layout of c06 would move 27 of them.
  - Not in these numbers: the PCM devices (not drawn; they could set the area of the smallest cells), parasitics (neither extracted nor simulated) and the array periphery.

### Audit of amendment 2 (two independent reviews; each finding checked)
- Review A2 (code, rules and verification of amendment 2) and review B2 (blind recomputation of run 0007, then interpretation) read commit c9f0c69 and changed no file.
- B2 hashed its blind results (SHA-256 7945d2b14a0b67c4fa3e2a39cc2775b26f293dfb534fccfab9bb26f224d960d9, 2026-12-06 00:32:26 JST) before it opened the outputs. It reproduced every area, ratio, count, label and list of the run bit for bit; the only difference is c54's design length, a tie it rounded up (1.125 um) and the generator to even (1.120 um), as stated above. It re-ran drc(full) on all 112 arrays (no error), extraction and LVS (56 unique matches without property errors, netlists identical) and its own check of part of the generated-layer rules (the findings of `derived.json`, nothing more).
- A2 found the 54 unchanged cells identical to run 2250 (layouts, GDS, netlists) and re-checked c17 and c55 with its own DRC script, its own raster check of the generated layers and LVS.
- While A2 was running, the working-tree copy of `derived.py` was changed for amendment 3 (01:11 JST). A2 reviewed the committed version that the runs used.

| Finding | Source | Check | Effect |
|---|---|---|---|
| `derived.py` does not check licon.13 (spacing, no overlap, of NPC to a licon on diff or tap, 0.09 um) or licon.9 (spacing, no overlap, of a poly licon to PSDM, 0.11 um), although both involve the layers amendment 2 set out to check. In the flattened GDS seven kept layouts break licon.13: c01, c03, c25 and c53 (the NPC bridge magic draws between two poly contacts overlaps a diffusion contact), c14 and c15 (0.046 um, corner to corner) and c52 (0.045 um, in the flattened abutment array only, where magic merges the NPC of two cells). A2 re-ran the search of its copy of the frozen code with licon.13 added: c14 and c15 become 15.82 um^2 (+6.3 %), which moves C W14\|linear\|0.3 and I25 model W14\|linear\|0.2 from 0.765 to 0.813. | A2 | Confirmed with my own check of all 56 kept layouts of both runs: licon.13 in exactly these seven cells (and in the old c55), licon.9 nowhere. | Amendment 3 |
| The docstring of `derived.py` implies that every rule of its tables on layers these cells have is checked. licon.4, 5a, 5c, 6, 7, 8, 8a, 9, 11, 13, 14, 16, 17, ct.4, m1.4, m1.5, via.4a, via.5a, m2.4 and m2.5 were not. | A2 | Confirmed. | Amendment 3 checks them. |
| lvtn.10 counts LVTN that only touches the n-well; the rule excludes coincident edges. No LVTN here is closer than 0.445 um to the n-well, and lvtn.10, n/psd.11 and lvtn.14 never apply in these layouts. | A2 | Confirmed. | Amendment 3: LVTN that overlaps the n-well. |
| `lvs_pass` accepts a report in which netgen altered the pin lists to match. All 56 reports say "Cell pin lists are equivalent." | A2 | Confirmed. | Amendment 3 requires that line. |
| R5 covers npc.2 and n/psd.1 only. | A2 | Confirmed. | Amendment 3 adds licon.13. |
| "An LVS unique match": 42 of the 56 reports first say "Netlists match with 1 symmetry" (identical parallel fingers); all end with "Circuits match uniquely.". "R5 found the three expected findings": four entries in three cells. The c17 sliver crosses the tap column 0.76 um below its n+ tap. | A2 | Confirmed. | Wording |
| The Reading says "The linear-read groups stay above 1". Only the isothermal ones do; the C and G linear-read groups at 0.1 LSB are 0.513-0.636. | B2 | Confirmed. | Reading of amendment 3 |
| "Within each role larger cells pack better" holds for U (rank correlation 0.95) and only weakly for M (0.53). "At equal area the M cells pack worse than the U cells" has an exception (M c23 0.687 against U c36 and c46 0.673). In all 35 pairs, however, the U cell packs better than its M cell. | B2 | Confirmed. | Reading of amendment 3 |
| Margins: "some" should be "all" (1.7-13.0 %, against a packing difference of 19 %). The table's cutoff (15 %) is not stated, and it writes pairs as M/U while the pairs bullet writes U/M. The smallest margin, +1.7 % of c11, is +0.27 um^2, about 45 nm of its height. | B2 | Confirmed. | Reading of amendment 3 |
| Scope: if the PCM devices, which are not drawn, set a common floor F to the cell area, ratios below 1 can only rise. F >= 15.58 um^2 (0.7 um^2 above the smallest M cell) moves c11/c36 and c15/c46 above 0.80; F >= 16.09 um^2 also moves c11/c37. | B2 | Confirmed. | Reading of amendment 3 |
| The Reading leaves out the 20 I25 model W15 groups (0.648; S2 0.681) where all levels are programmed. The S2 line "C at 0.3 LSB" covers only the ten C W15 0.3 LSB groups. "The six above 1 included" means six above 1 in footprint; seven are above 1 in layout. | B2 | Confirmed. | Reading of amendment 3 |
| The utilisation medians count number-format duplicates and identical layouts. Over the 27 distinct U and 19 distinct M layouts they are 0.766 and 0.647 (ratio 1.18 against 1.19). | B2 | Confirmed. | Reading of amendment 3 |
| "Why the flattened GDS decides" is one-sided: the hierarchical GDS is also a mask magic writes, and which one reaches a mask depends on whether the array is flattened first. The S2 layouts are not stored. | B2 | Confirmed. The rule was a choice frozen before the rerun; S2 shows the other choice. | Amendment 3 stores the S2 layouts. |
| `config_used.json` still describes drc(fast), a 1 nm tolerance and DRC plus LVS as "clean". | B2 | Confirmed. The amendments supersede these texts of the frozen config. | None |
| "One other layout of c06 would move 27 of them" needs c06 at least 7.5 % smaller; 3.6 % smaller moves the 9 I45 groups. | B2 | Confirmed. | Reading of amendment 3 |

### Amendment 3 (2026-12-06, after the audit of amendment 2; before any rerun)
- **Why.** Amendment 2 was to check the layers magic generates against the sky130 rules. `derived.py` left out licon.13 and licon.9, two rules on NPC and PSDM, and several rules on the contact cuts. Seven kept layouts break licon.13 in the flattened GDS, so the checks again did not establish what Q1 states.
- **Change.** Only the checks change.
  1. `derived.py` checks 50 rules: every rule of the npc, n/psd and lvtn tables, and every rule of the other tables that involves NPC, NSDM, PSDM or LVTN (licon.9, licon.13, poly.1b), as far as they apply to these cells; and the size, spacing and enclosure rules of the contact cuts and their spacing to gates and diffusion. Its docstring lists the rules, the rules not checked and why. lvtn.10 applies to LVTN that overlaps the n-well.
  2. LVS also requires "Cell pin lists are equivalent." in netgen's report.
  3. R5 also expects licon.13 in the flattened abutment arrays of c01, c14 and c52 of run 2250 (the same layouts as in run 0007).
  4. The S2 layouts are stored (`cells/<name>/S2/`).

  Nothing else changes.
- **Known before the rerun.**
  - With the 50 rules, the kept layouts of run 0007 have findings in the flattened GDS in exactly c01, c03, c14, c15, c25, c52 and c53, all licon.13 (my check of all 56 layouts of both runs). A test layout with one planted error per new rule was found by each rule.
  - A2's re-search with licon.13 added (its copy of the code of amendment 2): c14 and c15 15.82 um^2 (+6.3 %), c52 28.02 um^2 (+1.4 %, its S2 layout), c53 +0.14 %, c01 +0.13 %, c03 +0.12 %, c25 +0.09 %. If the rerun gives the same, C W14\|linear\|0.3 and I25 model W14\|linear\|0.2 move from 0.765 to 0.813: C becomes LAYOUT_CHANGES_SIDE_1 and I25 model LAYOUT_CHANGES_SIDE_2. S4md linear 0.2 LSB moves from 0.852 to 0.906; its label stays. These changes go against the co-design.
  - The rules were added because they apply to these layers, whatever their effect; the rerun decides.
- **Rerun.** A smoke run and a main run of the amended script; the hashes are in their `run_info.json`.

### Run (amendment 3)
- Smoke run `results/S4s_20261206_0116_smoke`, then the main run `results/S4s_20261206_0117` (2026-12-06 01:17-01:31 JST, 2 workers, 1426 s of cell searches and 45 s of S2 searches), with the code frozen in commit 1c36241; the hashes in `run_info.json` are unchanged at the end of the run. `config_used.json` is the frozen plan; the amendments supersede its descriptions of the checks.
- R1-R5 pass. In all 56 layouts the controls found the planted li error and rejected the planted swap; R5 found its seven expected entries in six cells.
- 49 cells have the same variant, W and H as in run 0007. Seven failed licon.13 with their earlier variants and kept a later one, with the areas that A2's re-search had found:

| Cell | Role | Run 0007 (um^2) | Run 0117 (um^2) | Change | Variants routed |
|---|---|---|---|---|---|
| c14, c15 | M | 14.88 | 15.82 (5.86 x 2.70 um) | +6.30 % | 11 |
| c52 | U | 27.64 | 28.02 (its S2 layout of run 0007) | +1.39 % | 3 |
| c53 | U | 30.87 | 30.91 | +0.14 % | 3 |
| c01 | M | 29.24 | 29.28 | +0.13 % | 5 |
| c03 | M | 29.44 | 29.48 | +0.12 % | 7 |
| c25 | U | 74.98 | 75.05 | +0.09 % | 5 |

- Every kept layout: no DRC error in either array (drc(full)), no finding of the 50 rules in the flattened GDS, an LVS result that ends with "Circuits match uniquely." without property errors and with equivalent pin lists, and the extracted devices equal to the reference devices.
- Findings in the hierarchical GDS remain in c23 only (npc.2 across the cell boundary of the abutment array). Its S2 layout is the same as in run 0007 (20.17 um^2) and is stored in `cells/c23/S2/`.

### Decisions (amendment 3; the run of record)
- **Q1**: LAYOUTS_CLEAN.
- **Q2** (ratio M/U; counts are groups <= 0.80):

| Set | Groups | Footprint | <= 0.80 | Layout | <= 0.80 | Label |
|---|---|---|---|---|---|---|
| S4md | 4 | 0.753-0.785 | 4 | 0.876-0.920 | 0 | LAYOUT_CHANGES_SIDE_4 |
| S4me | 20 | 0.621 | 20 | 0.643 | 20 | LAYOUT_SAME_SIDE |
| I25 model | 24 | 0.601-0.761 | 24 | 0.648-0.876 | 22 | LAYOUT_CHANGES_SIDE_2 |
| C | 24 | 0.469-0.956 | 23 | 0.565-1.031 | 22 | LAYOUT_CHANGES_SIDE_1 |
| G | 24 | 0.304-0.516 | 24 | 0.403-0.598 | 24 | LAYOUT_SAME_SIDE |
| C 0.1 LSB | 12 | 0.389-0.525 | 12 | 0.469-0.607 | 12 | LAYOUT_SAME_SIDE |
| G 0.1 LSB | 2 | 0.470-0.521 | 2 | 0.580-0.636 | 2 | LAYOUT_SAME_SIDE |
| I25 0.1 LSB | 24 | 0.564-1.491 | 20 | 0.668-1.692 | 2 | LAYOUT_CHANGES_SIDE_18 |
| I45 0.1 LSB | 12 | 0.543-2.130 | 10 | 0.628-2.257 | 1 | LAYOUT_CHANGES_SIDE_9 |

  - Against run 0007: I25 model W14|linear|0.2 and C W14|linear|0.3, both the pair c46/c15, move from 0.765 to 0.813 (footprint 0.705). I25 model becomes LAYOUT_CHANGES_SIDE_2 and C LAYOUT_CHANGES_SIDE_1. S4md linear 0.2 LSB moves from 0.852 to 0.906, inside its label.
  - The other ratios that changed move by at most 0.008: C W14 and W15 linear 0.2 LSB 0.582 -> 0.574, the failing C group 1.029 -> 1.031, G W14 nonlinear 0.2 LSB 0.566 -> 0.567, I45 0.1 LSB W14 nonlinear 0.628 -> 0.628, I25 0.1 LSB W15 linear (model) 1.412 -> 1.410.
  - Every change of side is from <= 0.80 to > 0.80.

### Reported (amendment 3)
- **Cells.**
  - Area: U 17.47-113.97 um^2, M 15.31-69.15 um^2.
  - Footprint / area: U 0.673-0.827, median 0.737 over the 32 U keys and 0.766 over the 27 distinct U layouts; M 0.584-0.714, median 0.624 over the 24 M keys and 0.647 over the 19 distinct M layouts.
  - 46 cells have the smallest device placement of the family. c01, c03, c14, c15, c17, c22, c25, c52, c53 and c55 kept a later variant. Every kept layout routed at the smallest pMOS height of its variant.
  - Variants and drawn against design: as in run 0007.
- **Ratios.** Every ratio is higher in layout than in footprint, by 0.018-0.201 (a factor 1.025-1.327); this includes the six groups above 1 in footprint (seven are above 1 in layout). By set: S4md +0.115 to +0.152, S4me +0.023, I25 model +0.047 to +0.115, C +0.018 to +0.108, G +0.062 to +0.127, C 0.1 LSB +0.080 to +0.088, G 0.1 LSB +0.110 to +0.115, I25 0.1 LSB +0.097 to +0.201, I45 0.1 LSB +0.084 to +0.158.
- **Pairs** (U/M, um^2, footprint -> layout ratio):
  - S4md linear 0.2 LSB: c44/c14, 17.47/15.82, 0.753 -> 0.906.
  - S4md 0.3 LSB: c35/c07, 17.47/16.07, 0.785 -> 0.920.
  - S4md nonlinear 0.2 LSB: c33/c00, 22.77/19.95, 0.761 -> 0.876.
  - S4me: c39/c23, 29.85/19.20, 0.621 -> 0.643.
  - C W14 linear 0.3 LSB and I25 model W14 linear 0.2 LSB: c46/c15, 19.47/15.82, 0.705 -> 0.813.
  - The failing C group: c29/c03, 28.60/29.48, 0.956 -> 1.031.
- **C and G at 0.2-0.3 LSB.** 46 of 48 groups are <= 0.80 (0.403-0.761). Above 0.80: C W14 linear 0.3 LSB (0.813) and the failing group (1.031). C at 0.3 LSB: 0.710-0.813.
- **Isothermal 0.1 LSB (I25, I45).** No ratio changes its side of 1: those below 1 go from 0.543-0.768 to 0.628-0.865, those above from 1.242-2.130 to 1.410-2.257.
- **S1** (tap columns: 2-5 cells per column, widest cell 13.97 um). Ratios move by at most 0.0063, and no group changes side against its layout ratio.
- **S2** (hierarchical GDS also required). c23 (M) 19.20 -> 20.17 um^2 (+5.1 %). 50 groups move: S4me 0.643 -> 0.676 (20 groups), I25 model W15 0.648 -> 0.681 (20), C W15 0.3 LSB 0.710 -> 0.745 (10). No group changes side.
- **Side changes and margins.** The 34 groups that change side use 7 cell pairs. These are 6 distinct designs: c33/c00 and c34/c04 are the same cells written with different number formats. 27 of the changes, all at 0.1 LSB, share the M cell c06. The table lists every pair within 15 % of 0.80: the change of the M area, at a fixed U, that puts the pair on the other side of 0.80.

| Pair (U/M) | Groups | Layout ratio | Change of M |
|---|---|---|---|
| c46/c15 | C W14 linear 0.3 LSB, I25 model W14 linear 0.2 LSB | 0.813 | -1.6 % |
| c36/c11 | I25 model W14 linear and nonlinear 0.3 LSB | 0.786 | +1.7 % |
| c26/c06 | I45 0.1 LSB, 9 W15 groups | 0.830 | -3.6 % |
| c37/c11 | C W14 nonlinear 0.3 LSB | 0.761 | +5.1 % |
| c27/c06 | I25 0.1 LSB, 18 W15 groups | 0.865 | -7.5 % |
| c33/c00, c34/c04 | S4md and I25 model W14, nonlinear 0.2 LSB | 0.876 | -8.7 % |
| c44/c14 | S4md linear 0.2 LSB | 0.906 | -11.7 % |
| c38/c23 | C W15 0.3 LSB, 10 groups | 0.710 | +12.7 % |
| c35/c07 | S4md 0.3 LSB | 0.920 | -13.0 % |

### Reading (amendment 3; replaces the Readings above)
- **Footprint against layout.** The footprint is 0.58-0.71 of the layout area for the M cells and 0.67-0.83 for the U cells. In all 35 pairs the U cell packs better than its M cell (median utilisation 0.737 against 0.624 over the cell keys, 0.766 against 0.647 over the distinct layouts). The layout ratio is the footprint ratio times the utilisation of U over that of M, so every ratio rises, by a factor 1.03-1.33, the groups above 1 included. Among the U cells larger cells pack better (rank correlation 0.95); among the M cells only weakly (0.62). At equal area the M cells mostly pack worse (near 29 um^2: U c29 0.721 against M c01 0.600 and c03 0.669), with exceptions (M c23 0.687 against U c36 and c46 0.673). The run does not show which feature of the M cells costs the area; the limitation stated in advance pointed to their long dividers and pMOS.
- **Level 15 not programmed.** S4md (all four groups) rises to 0.876-0.920, above 0.80. Of the four I25 model W14 groups, nonlinear 0.2 LSB (the same pair of designs as S4md nonlinear 0.2 LSB) rises to 0.876 and linear 0.2 LSB to 0.813; the two 0.3 LSB groups stay at 0.786.
- **All 16 levels programmed.** S4me 0.643 and I25 model W15 0.648 (S2: 0.676 and 0.681).
- **Across temperatures (C and G at 0.2-0.3 LSB).** 46 of 48 groups stay at or below 0.80 (0.403-0.761). Above 0.80 are C W14 linear 0.3 LSB (0.813) and the failing group, in which the co-design cell is larger than the baseline (1.031).
- **0.1 LSB.** The isothermal W15 grid-read groups move above 0.80 (I25 0.865, I45 0.830). The isothermal W14 nonlinear groups (I25 0.668, I45 0.628) and C and G at 0.1 LSB (0.469-0.636) stay at or below 0.80. The isothermal linear-read groups stay above 1 (1.410-2.257).
- **Margins.** Every margin in the table (1.6-13.0 %) is smaller than the packing difference between U and M in this family (19 % in median utilisation). The closest pairs are c46/c15, which would return to 0.80 with c15 1.6 % smaller (0.25 um^2), and c36/c11, which would cross 0.80 with c11 1.7 % larger (0.27 um^2, about 45 nm of its height). The check of the generated layers alone moved c15 by 6.3 %, and S2 moved c23 by 5.1 %. The labels near 0.80 are therefore not robust to a change of rules or of layout of that size.
- **Which GDS decides.** The hierarchical GDS is also a mask that magic writes; which one reaches a mask depends on whether the array is flattened before it is written. The flattened GDS deciding is a choice frozen before the run of amendment 2. S2 gives the other choice: c23 +5.1 %, no change of side.
- **Scope.**
  - Each area is an upper bound on the smallest layout of that cell that passes these checks, given by one generator. The ratio of two upper bounds can move either way: a denser layout of the M cells would lower the ratios, a denser layout of the U cells would raise them.
  - 46 of the 56 areas equal the smallest device placement of the family. The run shows that these placements route and pass the checks; it does not explore other layout styles.
  - The 34 side changes rest on six distinct designs. 27 of them share the M cell c06: c06 3.6 % smaller would move the 9 I45 groups back, 7.5 % smaller all 27.
  - The PCM devices are not drawn. If they set a common floor F to the cell area, ratios below 1 can only rise. F >= 15.58 um^2 (0.27 um^2 above the smallest cell, c11) moves c36/c11 above 0.80, and F >= 16.09 um^2 also c37/c11. No change of side found here can be undone this way.
  - Not in these numbers: parasitics (neither extracted nor simulated) and the array periphery. "Clean" means the 2020 magic deck in drc(full) and the 50 rules of `derived.py` on the flattened GDS, not a foundry sign-off deck.

### Audit of amendment 3 (two independent reviews; each finding checked)
- Review A3 (code and rules of amendment 3, and its own checks of the layouts of the run) and review B3 (blind recomputation of run 0117, then interpretation) read commit 4bfedce and changed no file. The reviews and their working files are not kept in the repository; neither is B2's blind file cited above.
- B3 hashed its blind results (SHA-256 47ec430ad04fc3745ef71be8213cb2ace114effebcc8ae0da7c855756eb39b8c, 2026-12-06 01:40:57 JST) before it opened the outputs. It reproduced every area, ratio, count, label and list of the run (largest difference 1.4e-14 um^2, float rounding). It found the layout and netlist files of the 49 unchanged cells identical to those of run 0007, and with its own geometry check it found licon.13 in the earlier layouts of the seven changed cells and not in the kept ones.
- A3 found all 50 values and texts of `derived.py` in agreement with the SkyWater periphery rules. Every new rule found its planted errors, and none reported a shape that lies exactly at its value, in test fragments and in the layouts of the run (thousands of shapes lie exactly at a value). On copies of the seven changed layouts and the S2 layout of c23, its own drc(full) and its own check of the 50 rules found nothing, and LVS matched. Over all 56 kept layouts, its DRC found no error and its rule check found only the known npc.2 of c23 in the hierarchical abutment array.

| Finding | Source | Check | Effect |
|---|---|---|---|
| The pin test of LVS does not see a pin on the wrong net. netgen prints "Cell pin lists are equivalent." also when it pairs pins of different names through the topology of their nets; it then marks the rows "**Mismatch**", and the report still ends with "Circuits match uniquely.". The layout netlist of c14 with X and Y swapped passes `lvs_pass`; `devices_equal` compares sizes only. | A3 | Confirmed: netgen with the setup of the run on the netlist of c14 with X and Y swapped gives two rows marked "**Mismatch**", equivalent pin lists and a unique match. | `S4s_posthoc_pins_cuts.py` (below): in all 57 stored reports every pin is paired with the pin of the same name. No result changes. |
| Nothing checks that every drawn contact area receives a cut. magic writes none, and gives no warning, where an area cannot hold one; the DRC, the extraction and LVS work on the drawn contact areas. licon.16 covers source/drain regions and taps only. | A3 | Confirmed. | `S4s_posthoc_pins_cuts.py`: in all 228 GDS every contact area holds a cut. No result changes. |
| licon.16 is checked on every diffusion region outside poly. The rule asks it of every source region ("source_diff") and every tap. The check is therefore stricter than the rule and could only reject a layout that the rule allows. | A3 | Confirmed with the rule text. No variant of run 0117 has a licon.16 finding: the rejected variants failed DRC, licon.13, npc.2, n/psd.1 or ct.2 (ct.2 only with DRC errors). | None |
| The test of the new rules with planted errors is not stored. | A3, B3 | Confirmed. It was run in a work folder that was not kept. | `S4s_rule_test.py` (below) tests all 50 rules. |
| The docstring of `derived.py` does not list every rule left unchecked: licon.11b-d, licon.1b/1c/2b-2d, via.1b/4b/4c/5b/5c, m1.4a, the copper rules, npc.3, n/psd.3, and licon.3/ct.3/via.3, of which the exact cut sizes cover the last three. None applies to these cells. licon.12 is a guideline (flag NC). lvtn.10 and poly.1b never apply here: no LVTN overlaps the n-well, no pfet is low-Vt, and LVTN is at least 0.625 um from every pfet. | A3 | Confirmed with the rule text and the 57 stored cell GDS. | None |
| c14 and c15 (pull-downs 0.42/0.15 um) are drawn 3.4 % larger than c11 and c20 (0.595/0.21 um), whose other devices are the same. The variant that c11 keeps (5.98 x 2.56 um) measures 5.86 x 2.54 um with the smaller pull-downs and breaks licon.13 (0.046 um), so the search keeps a later variant (5.86 x 2.70 um). With c11's area, c46/c15 would be 0.786. The C label and one of the two side changes of I25 model rest on this case. | B3 | Confirmed. Among all pairs of the 56 cells, this is the only case in which a cell whose eight device dimensions are all no larger than another cell's has the larger layout. It does not occur in run 0007, and no U cell is involved. | Reading below. The decisions stand: each area is the result of that cell's own search, as frozen. Taking the area of a cell with larger devices instead would be a rule made after the result. |
| "19 % in median utilisation" is the figure of run 0007. In run 0117 the medians differ by 18.2 % over the keys and 18.5 % over the distinct layouts. In the unit of the margins (change of the M area), M cells packed like U cells would be 15.4-15.6 % smaller. | B3, A3 | Confirmed. Every margin (at most 13.0 %) is still smaller. | Reading below |
| The Record compares the run only with run 0007, not with the placement table frozen before the smoke run. The run departs from that table in four sets: S4md (0.876-0.920 against 0.852-0.920), I25 model (22 groups <= 0.80 against 23), C (22 against 23, up to 1.031 against 1.029) and G (0.598 against 0.597, noted above). Each departure comes from a cell that kept a later variant (c14 and c15, c03, c22), and each goes against the co-design. | B3 | Confirmed: the smallest placement of every cell (in `cells.json`) reproduces the table. | None |
| A dry test of the driver of amendment 3 ran from 01:16:20 to 01:16:53, after the freeze commit, to try the storage of the S2 layouts. A test harness set two cells (c23, c39) and at most five routed variants in memory. The test is not in `results/` and decided nothing. Its `config_used.json` is the file on disk and does not show these settings. A similar test of the driver of amendment 2 ran before that freeze. | B3 | Confirmed. Its one result (c23 S2, 20.17 um^2) was known from run 0007. | None |
| Smaller points. "Within 15 % of 0.80" means a change of the M area of at most 15 % (layout ratios 0.696-0.941; the same pairs). c45 is a second exact tie of the 5 nm snap (1.5875 um, drawn 1.590 um under either rounding). Every width is within 5 nm of the snapped design width and within 6.6 nm of the unsnapped one (three fingers, c18 and c23). "(ratio 1.18 against 1.19)" divides rounded medians (1.185 and 1.188). The 49 unchanged cells have identical layout and netlist files, not only the same variant, W and H. The docstring of `verify.py` still says "amendment 2". | B3, A3 | Confirmed. | Wording |

- **Checks added after the audit** (they change no file of a run and make no decision):
  - `experiments/S4s_rule_test.py` (`results/S4s_rule_test_20261206_0215`). For each of the 50 rules, a fragment that meets the rule at its value gives no finding of that rule. Each fragment with one error of that rule gives a finding: 5 nm below the value, a forbidden overlap, or a shape outside the layer that must enclose it. Rules with one value for NSDM and PSDM are tested for both. All 50 rules pass (59 tests, 88 fragments with an error).
  - `experiments/S4s_posthoc_pins_cuts.py` (`posthoc_pins_cuts/` in this run). Its two controls fail as they must: the netlist of c00 with X and Y swapped passes the LVS test of the run but not the pin check, and a viali area of c00 cut to 0.15 um leaves four contact areas without a cut in both GDS of the abutment array. All 57 layouts pass both checks: every pin is paired with the pin of the same name, and every drawn contact area in the 228 GDS holds a cut, with every cut inside a contact area of its layer.

### Reading (after the audit of amendment 3; corrects the Reading of amendment 3)
- **Margins.** Every margin in the table (1.6-13.0 %) is smaller than the change of the M area that would make the M cells pack like the U cells (15-16 %, from the median utilisations). The table lists every pair whose M area would have to change by at most 15 % to cross 0.80.
- **The closest pair.** c46/c15 rests on the one case in which the generator is not monotone in the device sizes: c15 is drawn 3.4 % larger than c11, whose devices are the same except for larger pull-downs. With c11's area the pair would be 0.786: C would have no change of side and I25 model one, as in run 0007. The case goes against the co-design.
- **Scope.** "Clean" also means an LVS unique match in which every pin is paired with the pin of the same name (post hoc check) and the extracted devices equal the reference devices, and every drawn contact area holds a cut (post hoc check).
