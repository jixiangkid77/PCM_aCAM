# S6b protocol: Monte Carlo of the extracted final cells on the mismatch instances of their device-pool sign-off

Plan: `experiments/S6b_config.json`; code: `experiments/S6b_postlayout_mc.py`. It uses `S5_pex.py` (extraction, mismatch subcircuit), `S5a_postlayout_ppa.py` (nominal characterization, match-line method), `S5d_mc.py` (switching points, verify, input map) and `S5i_poolsignoff.py` (the pool evaluation), all unchanged.

Inputs, read only: the pairs of the form `each` in the plan of `results/S5r_20261217_0952`; the sign-off of the S5p run `results/S5p_each_20261216_1142` (`confirm_r0.json`: condition, error, budget terms and pool files of every final cell); the clean layouts of S4s, S4x, S5e, S5f, S5i, S5n and S5p; the pools named by the sign-off.

## Why
- The final cells were signed off on device pools: each device simulated alone as one merged device with the mismatch of 2000 instances, the bounds computed from these curves.
- S5d compared the error model with the Monte Carlo of whole extracted cells for two cells, both at the input remap and with the linear read. The selections have changed since: its baseline is still a final cell (18 of the 52 pairs), its co-design cell is not in any pair, and no supply-node cell and no nonlinear read was covered.
- This step simulates the extracted layout of every final cell, at the condition of its sign-off.

## What is done
- **Cells and cases.** The 52 pairs hold 35 distinct cells (18 baselines, 17 co-design cells; 19 at the supply node). A case is a cell at one temperature pair of its sign-off, programmed at P and read at R, with the drift factor a of one year (all of them bind there): 39 cases. Several conditions of a cell can share a pair and differ in read law, target or scenario; the one with the largest budget over its limit is taken, with its read law, target and encoding.
- **Same instances.** The six devices of the cell (two dividers, two pull-downs, inverter nMOS and pMOS) get the standard-normal draws of the instances 1 to 100 of the pools, for the four mismatch parameters of the PDK. The fingers of a device share the draw divided by sqrt(fingers), which gives the shift of the merged device (S5d). The pool evaluation of the same instances (`levels_any` of S5i) is the reference, so the comparison is made instance by instance and level by level, and the sampling of the instances cancels.
- **Per instance** in the extracted netlist: the switching points of both branches at P and R; threshold verify of every level at P; the read at R with the conductance times a, the supplies and the input map of R; the bound of each branch from a data-line sweep of ±2 LSB around the level (2001 points). As in S5d, except for the PCM device:
- **PCM device.** Current amp s(V), s(V) = V for the linear read and V0 sinh(V / V0) for the nonlinear one, V0 = V0,ref (G(theta) / 12.5 uS)^beta. The verify sets amp from the divider current at the PCM voltage of the instance. An instance and level is clipped if its chord conductance at D exceeds 25 uS (the rule of the pools). At the supply node V_SL = V_sw,nom(R) + D / a.
- **Rms.** Over the levels 0 to 15 (0 to 14 where level 15 is not programmed) of the rms over the instances, without the instance-levels clipped in either evaluation. Error of the cell: that of its worse branch, as in the sign-off.
- **Ratio** of a case: error of the extracted cell over error of the pools, on the same instances. Interval: 2000 resamples of the instances, the same for both.
- **Budget of the extracted cell.** The sign-off requires (e / g)^2 + e_rep^2 + e_DL^2 + e_SL^2 <= L^2 with the error e on 2000 instances. The stored error of each branch is multiplied by the ratio of that branch, the larger one is e, and the other terms are unchanged. So the 100 instances only supply the ratio of layout to pool.
- **Transients.** For the instances 1 to 4 of every case, the match-line decision of the extracted cell at its static bounds ± 0.02 and ± 0.05 LSB, each branch alone, as in S5d (lumped line, sense time of the nominal cell).
- Smoke: two cells, 4 instances, one transient instance; its labels are not read.
- Two workers, segments of at most 70 min.

## Criteria (fixed before the run)
- **Q1b.** `EXTRACTED_AGREES_<n>/39`: cases with a ratio within 5 % of one. 5 % is a third of the tolerance of the prospective tests of the error model.
- **Q2b.** `BUDGET_HELD_<n>/35_CELLS`: cells whose budget with the extracted error stays at or below its limit in all their cases. A cell above it exceeds its error target after layout by the stated amount; it stays in the results and is named with it.
- **Q3b.** `DECISION_AGREES_<k>/<K>` for ± 0.02 and ± 0.05 LSB.
- Reported: per case and branch the errors, the ratio, the mean, rms and largest difference per instance and level, the correlation, and the clipped instance-levels of both evaluations.

## Checks
- **R1b.** The nominal instance: the switching points of the sweeps equal the S5a characterization of the same cell within 1 mV at P and R, and its bounds read at P without drift lie within 0.001 LSB of the levels.
- **R2b.** At least 99 % of the instance-levels that are not clipped have their bound inside the sweep, per case and branch.
- **R3b.** The pool evaluation reproduces the stored sign-off error of both branches on 2000 instances within 1e-9 LSB, for every case.
- **R4b.** Independent check (`experiments/S6b_independent/s6b_independent_check.py`), written without reading `S6b_postlayout_mc.py`: the cases and their conditions from the sign-off records; the bounds of seeded instances, levels and cases simulated again with its own netlists from the stored subcircuits, within 0.002 LSB; every number and label of the decision from the case files.
- **R5b.** Sign-off records, layouts and pools are unchanged at the end.

The labels are written only if R1b, R2b, R3b and R5b pass, and stand only if R4b passes.

## Known before the freeze
- S5d (two cells, 100 other instances, linear read): Monte Carlo over model 0.98 to 1.06; decisions 5120 of 5120 at both distances.
- S5p: the budgets of the 39 cases on the pools lie between 0.71 and 0.997 of their limits, 25 of them above 0.95; all 39 have a nonlinear read. A ratio above one by a few per mille is therefore enough to exceed a limit.
- Development runs (2026-12-24, 01:31 to 01:41 JST; folders not kept): the first stopped because it looked for a pool in the wrong run folder; the second is the smoke of this plan with the code as frozen. Two cells, instances 1 to 4:

| cell | case | read (V0,ref, beta) | branch | extracted (LSB) | pools (LSB) | ratio | largest difference (LSB) |
|---|---|---|---|---|---|---|---|
| M dac_remap 0.3 k8 INV_Sn2 0.84/2 | ff 27 > -40 °C, 1.62 V | 0.6 V, -0.5 | lower | 0.11125 | 0.11124 | 1.0000 | 0.0001 |
| | | | upper | 0.11585 | 0.11930 | 0.971 | 0.018 |
| M supply 0.15 k16 INV_Sn8 0.42/2 | sf 27 > -40 °C, 1.98 V | 1 V, 0 | lower | 0.11694 | 0.11697 | 0.9997 | 0.0001 |
| | | | upper | 0.13081 | 0.13496 | 0.969 | 0.011 |

  R1b, R2b, R3b and R5b pass; decisions 124 of 128 at 0.02 LSB and 128 of 128 at 0.05 LSB. The lower branch has single-finger devices here and repeats the pools; the upper branch differs because its inverter nMOS is drawn in fingers, which fall into another bin of the device model.
- Time: 130 to 140 s per case of the smoke next to two other processes.

## Not modelled
- The capacitances of the layout do not enter the static bounds; they enter the transients. Wire resistance is not extracted.
- PCM noise and the spread of the activation energy; the compensation terms are those of the budget formula.
- Independent mismatch of the fingers of a device.
- Drift points other than one year, read laws of a cell other than the one of its largest budget at a pair, and the cells of the relaxed targets.

## Record (after the freeze)

### Run
- Frozen at commit 385425a, pushed before the smoke run. Independent check and smoke at commit 306c3f3, amendment 1 at commit 0aeb4e3.
- Smoke `results/S6b_20261224_0202_smoke`: gate pass; R4b 2011 values, none differs. Its labels are not read.
- Main run `results/S6b_20261224_0521` (05:22 to 12:10 JST): 39 cases in five segments with two workers, no failed case, no restart of a case. 18 cases ran before amendment 1 and 21 with it.

### Amendment 1 (`S6b_amendment_1.json`, 2026-12-24, run time only)
- The first cases of the main run took about 30 min each. A benchmark on one finished case showed that ngspice needs less time per instance when a netlist holds fewer of them: the read took 14.3 s per instance with 25 instances per netlist and about 7 s with 2, 5 or 10.
- From the amendment on, the read, the switching sweeps and the verify take 5 instances per netlist (before: 25 in the read, all 101 in the other two). The instances are independent circuits in a common netlist, so nothing else changes.
- Test: the case of the cell g006 at fs 85 > -40 °C, 1.98 V, finished before the amendment, repeated with the amended code in a scratch folder: 19850 values, bounds within 5.5e-14 LSB of the stored ones; 671 s instead of 1602 s.
- When it was made, 16 cases were finished and two were running; their numbers had been checked for the nominal cell, missing bounds and the reproduction of the pools (R1b to R3b) only. These 18 cases stay as they are; every later case file names its number of instances per netlist.

### Checks
- **R1b**: 39 cases; switching points of the sweeps equal to the S5a characterization within 1e-15 V, nominal bounds at P within 0.0007 LSB of the levels.
- **R2b**: the bound lies inside the sweep for every instance-level that is not clipped, in all 78 case-branches.
- **R3b**: the pool evaluation reproduces the stored sign-off error of both branches with deviation 0, in every case.
- **R5b**: sign-off records, layouts and pools unchanged.
- **R4b** (`independent_check.json`): 405313 values of the plan, the case files, the pools, the decision and the simulation, none differs. Six cases with three instances and the nominal cell each, three levels and both branches, simulated again with its own netlists: largest deviation of a bound 7.5e-5 LSB (limit 0.002).

### Decisions
- **Q1b: `EXTRACTED_AGREES_39/39`.** The error of the extracted cell over that of its pools lies between 0.990 and 1.022, median 1.000. The 95 % intervals lie within 0.984 and 1.033.
- **Q2b: `BUDGET_HELD_34/35_CELLS`.** One cell is above its limit: M dac_remap 0.3 k2 INV_Sn4 0.84/2 at 0.2 LSB in G (V0,ref 2 V, beta -0.5; sf 85 > -40 °C, 1.98 V): 0.997 of the limit on the pools, 1.017 (1.013 to 1.021) with the extracted error, a budget of 0.2034 LSB instead of 0.2 (the error of the cell alone is 0.197 LSB).
- **Q3b: `DECISION_AGREES_9931/9984` at 0.02 LSB and `DECISION_AGREES_9984/9984` at 0.05 LSB.** The 53 others are all at the upper bound, 0.02 LSB outside it, in four co-design cells (36, 13, 3 and 1): there the match line has not discharged at the sense time of the nominal cell, so the dynamic bound lies between 0.02 and 0.05 LSB above the static one.

| cells | cells / cases | ratio, lower branch | ratio, upper branch | ratio of the case: min, median, max | largest difference of an instance and level (LSB) | largest budget over limit: pools, extracted |
|---|---|---|---|---|---|---|
| U, input remap | 6 / 7 | 0.999-1.000 | 0.999-1.001 | 0.999, 1.000, 1.001 | 0.004 | 0.990, 0.990 |
| U, supply node | 12 / 12 | 0.999-1.001 | 0.992-1.002 | 0.992, 0.995, 1.002 | 0.020 | 0.995, 0.993 |
| M, input remap | 10 / 13 | 1.000-1.001 | 0.996-1.022 | 0.996, 1.000, 1.022 | 0.099 | 0.997, 1.017 |
| M, supply node | 7 / 7 | 0.998-1.000 | 0.990-1.010 | 0.990, 1.004, 1.010 | 0.034 | 0.985, 0.990 |

### Reported
- **Where the difference comes from.** The upper branch holds the inverter. In the 9 cells (12 cases) whose inverter nMOS has one finger, the ratio of the case lies within 0.1 % of one and no instance and level differs by more than 0.002 LSB. In the 26 cells with two or three fingers it lies between 0.990 and 1.022. The fingers are narrower than the merged device of the pool and can fall into another bin of the device model. The lower branch, with single-finger devices, stays within 0.2 % everywhere.
- **Instance by instance** the two evaluations correlate with at least 0.9955 (upper branch) and 0.99999 (lower). The largest single difference, 0.099 LSB, is one instance of M dac_remap 0.3 k8 INV_Sn2 0.84/2 at level 15; the ratio of that case is 1.016 and its budget 0.75 of the limit.
- **Budgets**: 24 cases go down and 15 up; 26 stay above 0.95 of their limit (25 on the pools).
- **Clipping**: 79 instance-levels clipped in the extracted cells and 78 in the pools, of 122600; three cases differ by one.
- **The cell above its limit** is in one of the 52 pairs, against the supply-node baseline of its group (cell ratio 0.336). It is not in the pair with the smallest baseline of the group nor in a pair at the same node: that pair (cell ratio 0.778) uses M dac_remap 0.2 k8 INV_Sx2 1.68/4, whose ratio is 1.000 and whose budget is 0.81 of its limit. So the group keeps its advantage without the cell, and no label of S5p of the form `each` changes. In S5t (`each`) no robust array case rests on it; five `possible` cases of G do (iris, wine and breast cancer with one shared table, synthetic and digits with one table per feature column). In S5r its pair is one in which the co-design cell loses less than its baseline.

### Scope
- The pairs of the form `life` are not part of this step. The cell above its limit is in four of them (G, 0.2 LSB; 0.997 of the limit on the pools with each of its reads), in one against the smallest baseline of the group (W15, linear read).
- The 39 cases follow the conditions of each cell's own final pairs. U supply 0.2 k48 with INV_Sn12 and with INV_Sn8 each have one more sign-off row (C, ff 27 > -40 °C, 1.62 V; 0.996 and 0.997 of the limit) that belongs to no final pair and is not simulated.
- The limit of a baseline is 1.1 times the target (0.22 and 0.33 LSB), as in the selection.
- The ratio of a case is that of its largest branch errors; the budget scales each branch by its own ratio. The larger branch is the same in both evaluations in every case.
- In five of the final cells the inverter nMOS is drawn 5 nm wider than the merged device of the pool (grid of the layout).

### Reading
- The device pools on which the final cells were signed off predict the error of the extracted cells, input remap and supply node, with the nonlinear reads, within 2.2 %, on the same mismatch. S5d had compared two extracted cells with the error model (ratio 0.98 to 1.06).
- 34 of the 35 cells meet their error target after layout. One cell exceeds it by 1.7 %; it stays in the tables with this mark.
- No label of the form `each` of S5p, S5q, S5r, S5t or S5w changes.
