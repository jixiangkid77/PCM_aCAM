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
