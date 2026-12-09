# S5e protocol: re-selection of the final C and G groups with the post-layout delay and the array periphery in the selection

Frozen before the smoke run. Plan: `experiments/S5e_config.json`; code: `experiments/S5e_reselect.py`. Reused, read only:
- the S4v selection rules (`select_range`);
- the range values, energies and Monte Carlo records of S4q, S4t, S4u, S4v and S4w;
- the S4s layout generator and checks (as S4x);
- the S5a extraction, settings, jobs and metric definitions (with S5a amendment 1);
- the S5a main-run records;
- the E6 array sizes and look-up-table area.

## Why
- S5a: in 5 of 19 pairs the co-design is slower or costs more per search than its baseline:
  - settling up to 1.22;
  - search time up to 1.27;
  - energy up to 1.25.
- S5c: the input-remap look-up table removes the array advantage of small arrays, and in the groups where the baseline uses the supply node and the co-design the input remap, only the co-design pays for a table.
- The S4 selection sees neither. S5e puts both in the rule and repeats the C and G selections at 0.2 and 0.3 LSB.

## Rule
- **Baselines per node.** U_n is the S4v baseline search restricted to node n (input remap, supply).
- **Co-designs per baseline and node.** M_{u,n} is the S4v co-design search restricted to node n, with energy cap E'(u) and the delay condition against u.
  - The delay condition requires, at the three S5a conditions and both drift ends, every one of settling maximum, search time and energy per search to be <= u's. All three come from the extracted layout with the S5a code.
  - Within an area level the order of checks is: stored energy, cap, model clipping, range, Monte Carlo, delay. The first level with a row meeting everything gives the row with the smallest E'.
  - A search that has rejected 8 rows by delay stops (NONE_WITHIN_BUDGET).
  - A row without a layout is generated with the S4s generator; a row without a clean layout fails the delay condition.
- **Array choice** per dataset (the five E6 datasets), table bound (one shared table; one per feature column) and group:
  - cost = N A_layout + P(node), where P = copies x 51.2 k um^2 at the input remap and 0 at the supply node;
  - U* is the cheapest baseline; M* is the cheapest of the co-designs M_{U*,n};
  - r_eff = cost(M*) / cost(U*).
- Mplus is not repeated.
- **Range condition** (exact, as S4v), evaluated in a fixed order to save time:
  - Combos are ordered by how often they bind the S4v Part B selections.
  - A row is evaluated one combo at a time for its first three combos, then all remaining pairs at once.
  - A row whose evaluated pairs already exceed its limit fails, since its range error can only be larger.
- **Prefetch:** energies of up to 10 further pool rows are computed when a search waits for energies (deterministic values, so only the run time changes).
- **Budgets:** 200 new Monte Carlo cell-points, 6000 new energy rows, 800 new range rows, 220 new delay cells.
- **Segments:** the run goes in planned segments of at most 100 minutes, resumed from the stored records. Range values run in two processes (Python model evaluation); every ngspice job runs alone.

## Known before the freeze
- Program checks in a scratch folder outside the repository, on the smoke group W15|linear|0.2 (C and G).
- First dev run: with one combo at a time and a 20-row range prefetch, one range row cost about 2.8 min; a full main run would have needed about a day of range evaluation alone. The screening order above replaced it (about 20 s per screened row and combo).
- R1e passed (2 groups). R2e passed: c29 and c03 re-evaluated with the S5e code equal the S5a metrics.
- The dev run stopped at the smoke budget of 6 delay cells (one container restart during the dev runs; the stored records were reused).
  - G was decided:
    - U_remap = U|dac_remap|0.3|96, U_supply = U|supply|0.3|64;
    - M: remap/remap M|dac_remap|0.3|2|INV_Sn2 (delay ratios 0.53-0.70), supply/remap M|dac_remap|0.3|2|INV_S (0.37-0.62), supply/supply M|supply|0.2|16|INV_Sn8|1.68|4 (0.59-0.99);
    - no co-design at the supply node for the input-remap baseline.
  - C was still pending at a supply-node co-design.
- Timing:
  - layout 6-26 s;
  - delay of a new cell 160-195 s;
  - energy about 15 s per row;
  - range about 20 s per row and combo.
- Memory: about 1 GB with two range processes.

## Checks
- **R1e**: with no node restriction and no delay condition, the code reproduces the S4v Part B U and M of every C and G group at 0.2 and 0.3 LSB.
- **R2e**: the evaluation code reproduces the S5a metrics of c29 and c03 (pair p00) at every condition and drift end: settling within 3 % or 0.5 ns; t_s and energy per search within 1 %.
- **R3e**: new layouts:
  - every new layout clean, with the S4s controls R3 and R4 passing;
  - every new extracted cell equal to its drawing (1 nm);
  - for every new cell: the lower node at theta within 0.001 LSB of V_sw(R), and every case settled.
- **R4e**: independent checks:
  - (a) `experiments/S5e_independent/s5e_independent_check.py`, written from this protocol and the plan without reading `S5e_reselect.py`, recomputes from the stored tables every search result (order, conditions, delay comparison) and every array choice and r_eff;
  - (b) the S5a independent check on the S5a-format folder of the new cells.

Decisions only if R1e, R2e and R3e pass and every group is decided; final only if R4e passes.

## Criteria (per scenario, table bound and dataset)
- **Q1e**: ARRAY_ADVANTAGE_<n>/<N>, groups with r_eff <= 0.80, against the S5c count of the current selections.
- **Q2e**: CO_DESIGN_EXISTS_<n>/<N> and DELAY_SAFE_<n>/<n>.
- **Q3e**: CELL_ADVANTAGE_<n>/<N>, groups with A(M*) / A(U*) <= 0.80.
- **Reported**:
  - U_n and M_{u,n} with areas, E', margins, delay ratios, leakage weight and C_ML;
  - rows rejected by delay, with the failing quantity, and unbuildable rows;
  - choices and r_eff per dataset and bound;
  - changes against S4v/S4x;
  - new layouts, energies, Monte Carlo records and delay cells.

## Not modelled
- As S5a and S5c: periphery other than the table (common periphery is the same for U and M), the area of the adjustable supplies, an SRAM table, the periphery's delay and energy.
- Mismatch in the delay (S5d).
- The 0.1 LSB groups.
