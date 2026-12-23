# S5x protocol: the array decisions of S5t with the replica group of the drift compensation counted

Plan: `experiments/S5x_config.json`; code: `experiments/S5x_replica_area.py`. The S5h functions (`S5h_robust.py`) and the S5t plan are used unchanged. No selection, no simulation and no forest is run.

Inputs, read only:
- the confirmed S5t main runs `results/S5t_each_20261218_0904` and `results/S5t_life_20261218_0904` (their stored array decisions `arrays/decision.json`, their plan `config_used.json`, their gate and independent checks);
- what those runs read: the final selections of S5p (`results/S5p_each_20261216_1142/sel/selections.json`, `results/S5p_life_20261216_1441/sel/selections.json`), the periphery box of S5g (`results/S5g_20261211_0031/periphery.json`), the array sizes of E6 (`results/E6_20261024_1032/overhead.csv`) and the layout areas (`cells.json` of the layout runs of the plan);
- `experiments/S1_config.json` (the reference setting of the compensation: 1024 replicas).

## Why
- S5h, S5l and S5t compare a baseline array with a co-design array as N cells plus the periphery that differs between the two compensation nodes. The periphery common to both nodes is listed there as not modelled.
- One part of it is not small against a small array: the compensation of S1 estimates the drift factor from 1024 replica devices. The iris array holds 1008 PCM devices, wine 3735, breast cancer 14 500.
- No replica read-out is designed in this work, so the area of the group is not known. This step asks how the array decisions of S5t move when the group is counted, under two ways of building it from cells and for a block of any area.

## Definitions (the cost of S5h, written out)
- **Case**: a scenario and group of the selections of one form (48), a dataset (5) and a table bound (2): 480 cases per form. A selection holds a baseline record per node (`U`, nodes `dac_remap`, `supply`) and co-design records `M` keyed `u>n` (the co-design cell at node n chosen against the baseline at node u). A record counts if it has a key `ks` and its status is not `unbuildable`. A node whose baseline record does not count has no region and is not compared with the other baseline.
- **Area** A of a design: the layout area (`area_um2`) of the cell whose name is its `ks`, in the `cells.json` files of the plan's layout runs (clean cells; the first file that has it). The field `area` of the selection records is not used.
- **Dataset**: N cells and F features (E6; N is the mean over the splits of a dataset and is used as it is, not rounded). **Table bound**: one shared table (c = 1) or one table per feature column (c = F).
- **Point** p = (T, M0, S): the areas of one rewritable table, one fixed map and the supply-line DACs. **Cost** of a design at p: at node `dac_remap` K + c T; at node `supply` K + c M0 + S. Without a replica group K = N A.
- **Region** of baseline node u in a box: the points where the baseline at u costs no more than the baseline at any other node (a point where two baselines cost the same lies in both regions). In a non-empty region the co-design candidates are the M with key `u>n`.
- **Classes** of a case over a box, with f_n(p) = cost(M_{u>n}) - r_max cost(U_u) and r_max = 0.80: worst_u = the largest value over the region of min_n f_n; best_u = the smallest. **Robust**: every non-empty region has a co-design cell and worst_u <= 0 (tolerance 1e-9 K of U_u, K with the replica group of the variant). **Possible**: some non-empty region with a co-design cell has best_u <= 0 (same tolerance); a region without a co-design cell cannot make a case possible.
- **Boxes**: `full` = T in [T_lo, T_hi], M0 in [0, M0_hi], S in [0, S_hi] of S5g; `external_supplies` = the same with S = 0. **Grid** of R2x: 9 equally spaced values per axis of the full box, end points included (729 points); at a grid point r_eff = cost(M*) / cost(U*) with U* the cheapest baseline and M* the cheapest co-design cell for its node, baselines within 1e-9 relative counting as tied and all tied designs counting; it is infinite where a cheapest baseline has no co-design cell.
- **Replica group** of P cell places, added to K:
  - `none`: nothing (the cost of S5t);
  - `own_cells`: P A of the design itself, for every design (K = (N + P) A);
  - `baseline_cells`: for a baseline, P times its own area; for a co-design cell with key `u>n`, P times the area of the baseline at u.
- **Places** P = 512 and 1024: S1 budgets 1024 replica conductances; a 6T2M cell holds two PCM devices, so they fill 512 places if both devices of a place are used and 1024 if one is.
- **Common block**: an area R added to K of every design. It does not move the regions, and it adds (1 - r_max) R to every f_n. **Margin** of a case and box that is robust without a replica group: the smallest over its non-empty regions of -worst_u / (1 - r_max); with a common block up to that area the case stays robust.

## What is done
- For both forms, every case and both boxes: the classes without a replica group, and with the group as `own_cells` and as `baseline_cells` for 512 and 1024 places (five variants).
- The margin of every case and box that is robust without a group.
- Per form, scenario, table bound and dataset: cases, robust and possible counts of the five variants on both boxes, the robust decisions gained and lost against `none`, and the smallest, median and largest margin with their number.
- Per dataset: 1024 over the PCM devices of the array, and the places over the cells.
- No labels. This step counts a cost that S5h, S5l and S5t list as not modelled. It changes no label of S5t.
- One run, both forms, about one minute. No smoke run: there is one path, and the run before the freeze (Known) is the full run.

## Checks
- **R0x.** Per form: the S5t run is of that form, not a smoke run, passed its gate and both of its independent checks, and its stored plan equals the plan this step hands to the S5h functions. The replica count of the plan is that of the S1 reference setting.
- **R1x.** Variant `none` reproduces the stored S5t array decisions in every case (480 per form): both boxes with every region (classes, worst and best values, and their points, which are the same because the same programs and solver run again) and the two grid values (largest and smallest r_eff on the grid), relative 1e-9.
- **R2x.** For every variant and case, the check R2h of S5h on the full box: a robust case has no grid point (9 per axis) with r_eff above 0.80, a case that is not possible has none at or below 0.80, and the stored worst and best points give the stored values and lie in their region.
- **R3x.** Every margin, by the linear programs: with a common block of (1 - 1e-6) times the margin the case is robust, with (1 + 1e-6) times the margin plus 1e-6 um2 it is not.
- **R4x.** Independent check (`experiments/S5x_independent/s5x_replica_check.py`), written without reading `S5x_replica_area.py`, `S5h_robust.py`, `S5l_final_arrays.py` or `S5t_final_arrays.py`: from the input files and this protocol it rebuilds, in its own code, the regions, the worst and best values, the classes and the two grid values of every case, variant and box, the margins, the summary, the shares and the baseline cell areas, and compares them with `decision_s5x.json`. It finds worst and best by enumerating the vertices of each region refined by the planes where two co-design candidates are equal, and holds each value against its own linear program and against the grid points inside the region. The worst and best points are not compared (they are not unique); each stored point must lie in its box and region and give the stored value. On its own side it repeats R0x (but the equality of the plans, which needs the step's code), R1x against the stored S5t decisions, R3x and the input hashes. R4x passes if no value differs and each of its own checks holds.
- **R5x.** The hashes of the input files of each form are the same at the end of its part as at the start.

## Known before the freeze
- **The numbers of this step are known before the freeze.** Every input is a frozen record, so the development runs of the final code (2026-12-19 12:40 and, with the final plan text, 13:11 JST; 66 s each) already give the result. The two agree in every value of the result and of the gate; the run after the freeze must reproduce them.

Form `each`, box `full`: robust decisions of 24 (possible in brackets), one shared table.

| scenario | replica group | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | none | 0 (3) | 0 (3) | 7 (14) | 9 (12) | 10 (10) |
| C | own_cells, 512 | 0 (3) | 0 (12) | 7 (14) | 9 (12) | 10 (10) |
| C | baseline_cells, 512 | 0 (0) | 0 (2) | 0 (13) | 9 (12) | 10 (10) |
| C | own_cells, 1024 | 0 (3) | 0 (12) | 7 (14) | 10 (12) | 10 (10) |
| C | baseline_cells, 1024 | 0 (0) | 0 (2) | 0 (13) | 10 (12) | 10 (10) |
| G | none | 0 (8) | 1 (11) | 9 (15) | 11 (21) | 20 (20) |
| G | own_cells, 512 | 0 (8) | 1 (15) | 10 (15) | 11 (21) | 20 (20) |
| G | baseline_cells, 512 | 0 (0) | 1 (8) | 2 (15) | 11 (21) | 20 (20) |
| G | own_cells, 1024 | 1 (11) | 1 (15) | 10 (15) | 11 (21) | 20 (20) |
| G | baseline_cells, 1024 | 0 (0) | 1 (8) | 2 (15) | 11 (21) | 20 (20) |

One table per feature column (240 cases, all scenarios and datasets): no robust decision in any variant; possible 44 without a group, 44 and 44 with own cells (512, 1024), 32 and 30 with baseline cells.

Form `each`, box `external_supplies`: robust decisions of 24 (possible in brackets), one shared table.

| scenario | replica group | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | none | 0 (3) | 0 (3) | 7 (12) | 9 (10) | 10 (10) |
| C | own_cells, 512 | 0 (3) | 0 (11) | 7 (12) | 9 (10) | 10 (10) |
| C | baseline_cells, 512 | 0 (0) | 0 (2) | 1 (11) | 9 (10) | 10 (10) |
| C | own_cells, 1024 | 0 (3) | 0 (11) | 7 (12) | 10 (10) | 10 (10) |
| C | baseline_cells, 1024 | 0 (0) | 0 (2) | 0 (11) | 10 (10) | 10 (10) |
| G | none | 0 (6) | 4 (9) | 9 (12) | 11 (20) | 20 (20) |
| G | own_cells, 512 | 0 (7) | 4 (12) | 10 (12) | 11 (20) | 20 (20) |
| G | baseline_cells, 512 | 0 (0) | 2 (6) | 5 (12) | 11 (20) | 20 (20) |
| G | own_cells, 1024 | 4 (9) | 4 (12) | 10 (12) | 11 (20) | 20 (20) |
| G | baseline_cells, 1024 | 0 (0) | 1 (6) | 4 (12) | 11 (20) | 20 (20) |

One table per feature column (240 cases, all scenarios and datasets): no robust decision in any variant; possible 44 without a group, 44 and 44 with own cells (512, 1024), 32 and 30 with baseline cells.

Form `each`: largest common block (um2) at which a decision robust without it stays robust; n, min / median / max; one shared table.

| scenario | box | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | full | - | - | 7: 12914 / 12914 / 12914 | 9: 170403 / 270785 / 270785 | 10: 705286 / 975742 / 975742 |
| C | external_supplies | - | - | 7: 12914 / 12914 / 40061 | 9: 170403 / 270785 / 270785 | 10: 705286 / 975742 / 975742 |
| G | full | - | 1: 59742 / 59742 / 59742 | 9: 12914 / 12914 / 650642 | 11: 76972 / 270785 / 1947935 | 20: 162010 / 975742 / 5494429 |
| G | external_supplies | - | 4: 15299 / 23814 / 59742 | 9: 12914 / 24795 / 650642 | 11: 76972 / 270785 / 1947935 | 20: 162010 / 975742 / 5494429 |


Form `life`, box `full`: robust decisions of 24 (possible in brackets), one shared table.

| scenario | replica group | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | none | 0 (3) | 0 (7) | 7 (19) | 10 (16) | 10 (16) |
| C | own_cells, 512 | 0 (3) | 0 (17) | 7 (19) | 10 (16) | 10 (16) |
| C | baseline_cells, 512 | 0 (0) | 0 (2) | 0 (18) | 10 (16) | 10 (16) |
| C | own_cells, 1024 | 0 (6) | 0 (17) | 8 (19) | 10 (16) | 10 (16) |
| C | baseline_cells, 1024 | 0 (0) | 0 (2) | 0 (17) | 10 (16) | 10 (16) |
| G | none | 0 (11) | 1 (15) | 9 (18) | 13 (24) | 23 (24) |
| G | own_cells, 512 | 0 (12) | 1 (18) | 11 (18) | 13 (24) | 23 (24) |
| G | baseline_cells, 512 | 0 (1) | 1 (12) | 2 (18) | 13 (24) | 23 (24) |
| G | own_cells, 1024 | 1 (14) | 1 (18) | 11 (18) | 13 (24) | 23 (24) |
| G | baseline_cells, 1024 | 0 (0) | 1 (11) | 2 (18) | 13 (24) | 23 (24) |

One table per feature column (240 cases, all scenarios and datasets): no robust decision in any variant; possible 48 without a group, 48 and 48 with own cells (512, 1024), 36 and 34 with baseline cells.

Form `life`, box `external_supplies`: robust decisions of 24 (possible in brackets), one shared table.

| scenario | replica group | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | none | 0 (3) | 0 (6) | 7 (17) | 10 (16) | 13 (16) |
| C | own_cells, 512 | 0 (3) | 0 (12) | 7 (18) | 10 (16) | 13 (16) |
| C | baseline_cells, 512 | 0 (0) | 0 (2) | 1 (16) | 10 (15) | 13 (16) |
| C | own_cells, 1024 | 0 (6) | 0 (12) | 8 (18) | 10 (16) | 13 (16) |
| C | baseline_cells, 1024 | 0 (0) | 0 (2) | 0 (15) | 10 (15) | 13 (16) |
| G | none | 0 (6) | 4 (13) | 9 (17) | 13 (24) | 23 (24) |
| G | own_cells, 512 | 0 (9) | 4 (16) | 11 (17) | 13 (24) | 23 (24) |
| G | baseline_cells, 512 | 0 (0) | 2 (11) | 5 (17) | 13 (24) | 23 (24) |
| G | own_cells, 1024 | 4 (13) | 4 (17) | 11 (18) | 13 (24) | 23 (24) |
| G | baseline_cells, 1024 | 0 (0) | 1 (8) | 4 (17) | 13 (24) | 23 (24) |

One table per feature column (240 cases, all scenarios and datasets): no robust decision in any variant; possible 48 without a group, 48 and 48 with own cells (512, 1024), 36 and 34 with baseline cells.

Form `life`: largest common block (um2) at which a decision robust without it stays robust; n, min / median / max; one shared table.

| scenario | box | iris | wine | breast_cancer | synthetic | digits |
|---|---|---|---|---|---|---|
| C | full | - | - | 7: 12914 / 12914 / 12914 | 10: 170403 / 270785 / 270785 | 10: 705286 / 975742 / 975742 |
| C | external_supplies | - | - | 7: 12914 / 12914 / 40061 | 10: 170403 / 270785 / 270785 | 13: 372835 / 975742 / 975742 |
| G | full | - | 1: 59742 / 59742 / 59742 | 9: 12914 / 12914 / 650642 | 13: 270785 / 270785 / 1947935 | 23: 162010 / 975742 / 5494429 |
| G | external_supplies | - | 4: 15299 / 23814 / 59742 | 9: 12914 / 24795 / 650642 | 13: 270785 / 270785 / 1947935 | 23: 162010 / 975742 / 5494429 |


| dataset | cells | PCM devices | 1024 replica devices / array devices | 512 places / cells | 1024 places / cells |
|---|---|---|---|---|---|
| iris | 504 | 1008 | 1.016 | 1.016 | 2.032 |
| wine | 1868 | 3735 | 0.274 | 0.274 | 0.548 |
| breast_cancer | 7250 | 14500 | 0.071 | 0.071 | 0.141 |
| synthetic | 19067 | 38133 | 0.027 | 0.027 | 0.054 |
| digits | 51371 | 102741 | 0.010 | 0.010 | 0.020 |

- Read from these tables (form `each`, one shared table, full box):
  - with the group in **own cells** no robust decision is lost in any dataset; one is gained in G breast cancer (512 and 1024 places), one in C synthetic and one in G iris (1024 places);
  - with the group in **baseline cells** the robust decisions of breast cancer fall from 7 to 0 (C) and from 9 to 2 (G) at both numbers of places; none of synthetic, of digits or of G wine is lost, and C synthetic gains one at 1024 places;
  - the **margins** say why: 14 of the 16 robust breast-cancer decisions tolerate a common block of 12 914 um2 at most. They are one cell pair (baseline at `dac_remap`, 34.05 um2), and at the binding point T is at its upper end. 512 such baseline cells are 17 434 um2. The margins of synthetic start at 76 972 um2 and those of digits at 162 010 um2;
  - iris has no robust decision without a group, wine one (G).
- The S5t counts are reproduced by `none` (C 0, 0, 7, 9, 10 and G 0, 1, 9, 11, 20 for `each`).
- **Development.** A first draft had a smoke mode on the S5t smoke runs. There R0x could not pass, because the S5h independent check stored with an S5t smoke run reports the missing cases as differences (S5t protocol, R3t), and R1x read two equal infinite grid values as different. The smoke mode was removed (the step has one path and takes about a minute) and equal infinite values now count as equal. No result of a full run changed by this.
- **Planted faults** on the step (13 faults and one control, each on the part of form `each`, by changing the loaded step or a copy of an S5t run; run at 12:44 and again with the final plan at 13:13 JST): the other form's S5t run, a changed plan, a `none` that is not the S5t cost, a changed stored value, a changed stored class, a failed S5t gate, a failed S5t check, a variant reporting every case robust, shifted worst values, a margin 2 % too large, a margin 2 % too small, an input that changes during the run, a layout conflict. Each fails the checks expected (R0x, R1x, R2x, R3x, R5x or the layout conflicts) and the control passes.
- **Independent check** (written from this protocol and the input files; its writer did not read the files named under R4x) on both development runs: 179 006 values compared, none differs, no value within 1e-6 K of zero (no class depends on a tolerance); its own checks hold: R0x, R1x against the stored S5t decisions (10 464 and 11 688 values), its linear programs against its vertex enumeration (largest relative deviation 7.7e-16), the grid inside the regions, the grid rule of R2h, R3x (137 and 152 margins), 14 input hashes per form. Planted faults on the check: by its writer 23 and one control (21 in copies of the result file, 2 in copies of the inputs: a changed layout area and a changed number of cells), by me 12 and one control in copies of the result file: all found, controls pass.
- The writer of the check reported where this protocol did not fix a value: the `area` field of the selection records, ties between baselines, which K the tolerance of the classes uses, a region without a co-design cell under "possible", a node whose baseline does not count, the numbers of cells that are not integers, the grid, and the wording of R1x and R3x. The wording above was completed; no number changed.

## Not modelled
- The replica read-out circuit, its area, energy and timing; where the replica devices are placed. The two cell-built groups and the common block are assumptions that bracket it, not designs.
- As S5g and S5h: the periphery box is made of two table netlists, a multiplexer ROM and a published DAC outline; a decision called robust is robust over that box only.
- A re-selection with the replica group in the cost (the S5p selections are kept).

## Record (after the freeze)

### Run
- Frozen at commit 4b80aab (2026-12-19 13:20 JST), pushed before the run.
- Run `results/S5x_20261219_1321` (13:21:02 to 13:21:59 JST). Gate pass for both forms.
- The run reproduces the development run of 13:11 in every value of the result (`forms`) and of the gate.

### Checks
- **R0x**: both S5t runs are of their form, not smoke runs, passed their gate and both independent checks, and their stored plan equals the plan handed to the S5h functions; 1024 replicas in the plan and in the S1 reference setting.
- **R1x**: 480 of 480 stored S5t cases reproduced in each form (both boxes, every region, the grid values).
- **R2x**: 2400 analysed cases per form (480 cases, five variants), no violation.
- **R3x**: 137 (`each`) and 152 (`life`) margins, each robust just below and not robust just above.
- **R5x**: 14 input files per form, none changed. No layout conflict.
- **R4x** (`independent_check.json`): 179 006 values compared, none differs, no value within 1e-6 K of zero; its own checks hold (R0x; R1x against the stored S5t decisions, 10 464 and 11 688 values; linear programs against vertex enumeration, largest relative deviation 7.7e-16; the grid inside the regions and the grid rule; R3x on 137 and 152 margins; 14 input hashes per form).

### Result
The tables under Known are the result, reproduced value for value. In words, for form `each` (the form of the condition the results use), one shared table and the full box unless said otherwise:
1. **Group in own cells** (it scales with the cell): no robust decision is lost in any dataset. One is gained in G breast cancer at 512 and 1024 places, one in C synthetic and one in G iris at 1024.
2. **Group in baseline cells for both designs**: the robust decisions of breast cancer fall from 7 to 0 (C) and from 9 to 2 (G), at 512 and at 1024 places. No robust decision of synthetic, digits or wine is lost. With external supplies the same holds for breast cancer (C 7 to 1 and 0, G 9 to 5 and 4), and G wine falls from 4 to 2 and 1.
3. **Common block**: 14 of the 16 robust breast-cancer decisions stay robust up to 12 914 um2 and no further; they are one cell pair (baseline at `dac_remap`, 34.05 um2; 512 such cells are 17 434 um2). The other two tolerate 200 369 and 650 642 um2. G wine tolerates 59 742 um2, synthetic at least 170 403 (C) and 76 972 um2 (G), digits at least 705 286 (C) and 162 010 um2 (G).
4. **One table per feature column**: no robust decision in any variant (240 cases).
5. Form `life` shows the same pattern: breast cancer 7 to 0 (C) and 9 to 2 (G) with baseline cells; with own cells nothing is lost and G breast cancer gains two.
6. The 1024 replica devices are 1.016 times the PCM devices of the iris array, 0.274 of wine, 0.071 of breast cancer, 0.027 of synthetic and 0.010 of digits. Iris and wine hold 0 and 1 robust decisions without a group, so the group has little to take there; it is their absolute cost that grows.

### What this step does not show
- The area of a real replica group. No replica read-out is designed; the two cell-built groups and the common block are assumptions.
- A decision is robust over the periphery box of S5g only.
- The selections are those of S5p; a search with the replica group in the cost could choose other cells.

### Use
- For the two larger arrays (synthetic, digits) the array advantage does not depend on how the replica group is built, within these constructions.
- For breast cancer it is conditional: it holds if the group scales with the cell, or is a block below 12 914 um2, and it is lost if the group is built of baseline cells for both designs.
- The replica group has to be reported as a cost of the compensation in any statement about small arrays.
- No label of S5t changes.
