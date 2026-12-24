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

### Amendment 1 (`S6b_amendment_1.json`, 2026-12-24, run time only)
- The first cases of the main run took about 30 min each. A benchmark on one finished case showed that ngspice needs less time per instance when a netlist holds fewer of them: the read took 14.3 s per instance with 25 instances per netlist and about 7 s with 2, 5 or 10.
- From the amendment on, the read, the switching sweeps and the verify take 5 instances per netlist (before: 25 in the read, all 101 in the other two). The instances are independent circuits in a common netlist, so nothing else changes.
- Test: the case of the cell g006 at fs 85 > -40 °C, 1.98 V, finished before the amendment, repeated with the amended code in a scratch folder: 19850 values, bounds within 5.5e-14 LSB of the stored ones; 671 s instead of 1602 s.
- When it was made, 16 cases were finished and two were running; their numbers had been checked for the nominal cell, missing bounds and the reproduction of the pools (R1b to R3b) only. These 18 cases stay as they are; every later case file names its number of instances per netlist.
