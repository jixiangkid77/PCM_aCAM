# S4x protocol: layouts of the cells that the drift-range selections add

Frozen before the smoke run. Plan: `experiments/S4x_config.json`; code: `experiments/S4x_layout_new_cells.py`, which calls the frozen S4s generator, search and checks of amendment 3 unchanged (`experiments/S4s_layout.py`, its config and `src/pcm_acam/sky130_layout/`).

## Why
- S4v (run `results/S4v_20261208_1431`) changed the co-design cell of 24 C groups: 12 at 0.2 LSB and 12 at 0.1 LSB.
- Five of the new cells have no layout in S4s (run `results/S4s_20261206_0117`).
- This experiment draws them with the same generator and checks, and recomputes the layout ratios of the C and G groups (0.1-0.3 LSB) under the S4v selections.

## What is done
- Groups: the S4v Part B selections of C and G with a U and an M, in four sets:
  - C (0.2 and 0.3 LSB);
  - G (0.2 and 0.3 LSB);
  - C 0.1 LSB;
  - G 0.1 LSB.
- For G W14|nonlinear|0.2, the S4r follow-up U and M replace the S4q selection, as in S4r and S4s. S4v changed nothing in G, and the post hoc check of S4v (`posthoc_s4r_followup.json`) evaluates the follow-up cells over the drift range.
- Cells: every U and M of these groups. A cell laid out in S4s keeps its S4s layout and area. Each new cell is searched and verified as in S4s amendment 3:
  - DRC drc(full) on both arrays;
  - the 50 rules on the generated layers and the contact cuts in the flattened GDS;
  - LVS unique match without property errors, with equivalent pin lists and the extracted devices equal to the reference;
  - S2 where the hierarchical GDS has findings.
- The layout ratio of a group is A_M / A_U. S1 (tap columns) and S2 (hierarchical GDS) are as in S4s.

## Checks
- **R1x**:
  - the footprint ratio rebuilt from `devices()` equals the S4v ratio of every group within 1e-12;
  - exactly five cells are new;
  - every cell taken from S4s is clean there.
- **R2**: magic 8.3.105, netgen 1.5.133, and the technology file hash as in S4s.
- **R3, R4**: the controls of S4s, on every new layout.
- **R5**: the control of S4s amendment 3.

Decisions only if R1x, R2, R3, R4 and R5 pass.

## Criteria
- **Q1x**: LAYOUTS_CLEAN if every new cell has a verified layout. Otherwise LAYOUTS_MISSING_<cells>.
- **Q2x** (per set): LAYOUT_SAME_SIDE if no group's ratio lies on the other side of 0.80 in layout than in footprint. Otherwise LAYOUT_CHANGES_SIDE_<n>.
  - Reported with the footprint and layout ranges, the counts <= 0.80, S1 and S2.
- **Reported**: per new cell, W, H, area, footprint, utilisation and variant; per group, the footprint and layout ratios against S4s.

## Known before the freeze
- The S4v selections and footprint ratios:
  - C 0.2 LSB, W14 and W15 linear: 0.575. M is dac_remap 0.2 V k2 INV_S 0.84/2, and 0.3 V k2 INV_S 0.84/2. The latter was laid out in S4s as c21 (19.29 um^2).
  - C 0.2 LSB, the nine W15 nonlinear groups: 0.542. M is dac_remap 0.2 V k8 INV_Sn2 0.84/2.
  - C 0.1 LSB: 0.461, 0.760 and 1.245.
- The S4s layout ratios of the replaced groups (C 0.2 LSB): 0.565-0.582.

## Limitations
As S4s.

## Record (after the freeze)

### Run
- Frozen 2026-12-08 at commit 75f9efb.
- Before the freeze, the code was run on the smoke settings in a scratch folder outside the repository. A first attempt there stopped at R1x (seven new cells): the S4r follow-up of G W14|nonlinear|0.2 was missing from the plan. It was added before the freeze (config `s4r_followup`, What is done); the second attempt passed R1x with five new cells.
- Smoke run `results/S4x_20261208_1920_smoke` (one cell), then the main run `results/S4x_20261208_1920` (19:20-19:21 JST, 2 workers).

### Checks
- R1x passes: 62 groups, 34 cells, 5 new, the footprint ratios rebuilt within 1e-12.
- R2 passes: magic 8.3.105, netgen 1.5.133, technology file hash.
- R3, R4 pass on all five new layouts; R5 passes.

### Decisions
- Q1x: LAYOUTS_CLEAN. Each new cell kept the first variant it routed, at the smallest pMOS height: DRC drc(full) clean in both arrays, no finding of the 50 rules in the flattened GDS, and an LVS unique match. No hierarchical finding, so no S2 search.
- Q2x (ratio M/U; counts are groups <= 0.80):

| Set | Groups | Footprint | <= 0.80 | Layout | <= 0.80 | Label |
|---|---|---|---|---|---|---|
| C | 24 | 0.542-0.956 | 23 | 0.672-1.031 | 22 | LAYOUT_CHANGES_SIDE_1 (W14 linear 0.3 LSB, 0.705 -> 0.813, as in S4s) |
| G | 24 | 0.304-0.516 | 24 | 0.403-0.598 | 24 | LAYOUT_SAME_SIDE |
| C 0.1 LSB | 12 | 0.461-1.245 | 10 | 0.593-1.280 | 1 | LAYOUT_CHANGES_SIDE_9 (the nine W15 nonlinear groups, 0.760 -> 0.900) |
| G 0.1 LSB | 2 | 0.470-0.521 | 2 | 0.580-0.636 | 2 | LAYOUT_SAME_SIDE |

### Reported
- New cells:

| Cell | Key | Area (um^2) | Footprint / area |
|---|---|---|---|
| x00 | M dac_remap 0.15 V k4 INV_Sx8 1.68/8 | 75.76 | 0.771 |
| x01 | M dac_remap 0.15 V k8 INV_Sn4 1.68/8 | 64.39 | 0.669 |
| x02 | M dac_remap 0.2 V k2 INV_S 0.84/2 | 19.29 | 0.611 |
| x03 | M dac_remap 0.2 V k8 INV_Sn2 0.84/2 | 22.88 | 0.618 |
| x04 | M dac_remap 0.3 V k2 INV_S 1.68/4 | 38.77 | 0.616 |

- C at 0.2 LSB against S4s:
  - the nine W15 nonlinear groups move from 0.565 to 0.672;
  - W14 and W15 linear move from 0.574 to 0.688.
  - The 0.3 LSB groups and the failing group (1.031) are unchanged.
- S1 (tap columns): C 0.669-1.032, G 0.403-0.599; no group changes side against its layout ratio. S2 changes no side.

### Limitations
As S4s.
