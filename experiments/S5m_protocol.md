# S5m protocol: the S4q candidate spaces extended to relaxed error targets

Frozen before the smoke run. Plan: `experiments/S5m_config.json`; code: `experiments/S5m_space.py`.

Inputs, read only: the S4q run `results/S4q_20261202_2158` (its plan and the 15 space files) and the S4q code and configuration (`experiments/S4q_noniso.py`, `experiments/S4q_config.json` and what they read).

## Why
- S5j (Q3j) found that twice the cell error of the final cells adds at most 0.25 pp in 11 of 21 Part B cells (16 of 21 by point estimate), and the tolerable forest error for 0.25 pp is about 0.48 LSB. Its protocol says that a selection at a relaxed target is then needed to judge the area comparison there. The relaxed targets of that selection are twice the present ones: 0.4 and 0.6 LSB.
- The selections draw their candidates from the S4q spaces. At every combo whose 27 C point belongs to the S4j set, S4q evaluated a row at -40 C, at 85 C and as pairs only if its smallest error column at 27 C was at most 0.3 LSB x 1.1 x guard (the loosest limit then in use) and one of its top-level clippings was at most the cutoff of its family. Rows with an error between that limit and the relaxed one were never evaluated at the other temperatures, and a selection at 0.4 or 0.6 LSB cannot see them.
- This step only fills that gap. It makes no selection and no decision.

## What is done
- The S4q space job (`S4q_noniso.space_job`) is run unchanged for the 11 combos that S4q pruned, with the prune limit set to 0.6 LSB x 1.1 x guard. The prune rule, the clipping cutoffs (U 0.08, M 0.06), the rows, the models and the order of the computation are those of S4q. The only change is the value of `prune.loosest_target_lsb` (0.3 -> 0.6), made by replacing the configuration loader of the S4q module in this process.
- The four combos that S4q did not prune (ff and ss at 1.62 V and 1.98 V; their 27 C point is not an S4j point) are linked from the S4q run: the new limit does not act on them.
- A combo takes about 1-1.5 h. Each invocation of `run` starts at most two combos in two processes (DC sweeps only) and ends when they are written; the S4q job saves its state every 300 s and resumes from it.

## Checks
- **R1m** (reproduction and rule), for every combo and every row:
  - the same keys as the S4q file;
  - the 27 C values equal those of S4q (relative difference at most 1e-12);
  - for every row S4q kept, the values at -40 C and 85 C and the six pairs equal those of S4q (relative difference at most 1e-12);
  - the prune reason follows from the stored 27 C values and the new limit: infeasible and clipping reasons unchanged; a row S4q pruned for error is kept if its smallest error column is at most 0.6 x 1.1 x guard and one of its top-level clippings is at most the cutoff, pruned for clipping if the error is within the new limit and both clippings are above the cutoff, and pruned for error otherwise.
- **R2m**: R2q of S4q on every combo (the two-point laws at P = R against the isothermal per-level model at the 27 C point, every row): largest relative difference at most 1e-12, no non-finite mismatch.
- **R3m**: independent check, written without reading `S5m_space.py`: R1m and R2m from the stored files, pair records present exactly for the kept rows feasible at all three temperatures, and the summaries of the files against their contents.

The spaces are used by the next step only if R1m, R2m and R3m pass.

## Reported
- Per combo: rows kept (S4q and now), rows newly kept, how many of them are feasible at all three temperatures, rows now pruned for clipping instead of error, the run time.
- Over the combos: the newly kept rows per family and node, and the smallest model areas among them.

## Known before the freeze
- The S5j result above and its Record.
- From the stored S4q files (no new computation): 5902 rows pruned for error at the 11 combos would be kept at the new limit (421-652 per combo, against 3166-3682 rows kept by S4q at these combos). Among the rows S4q pruned for error and whose clipping at 27 C passes are M rows of 3.45-4.4 um^2 model area (pull-down 1, INV_M) with errors of 0.35-0.40 LSB.
- A design-phase probe on the S4j spaces (isothermal, 25 points, model area, worst case over the points, clipping cutoffs as above, no Monte Carlo, delay or budget; scratch script): beyond about 0.3 LSB both families are held by the top-level clipping, not by the error (U from k = 20 at both nodes, M at 9.65 um^2), and M/U stays at 0.51-0.53 from 0.3 to 0.6 LSB. With the clipping signed off at the programming points of a scenario only, as the selections do, smaller rows can pass; the probe does not answer the question of the next step.
- The S5i selections: median layout area of the chosen U 36.8 um^2 at 0.2 LSB and 25.3 um^2 at 0.3 LSB, of the chosen M 14.1 and 13.3 um^2. The chosen U use 0.72-1.00 of their budget limit (median 0.98 at 0.2 LSB, 0.96 at 0.3 LSB) with a model clipping of up to 0.054 (median 0.048 at 0.3 LSB, band 0.05). The searches for M rejected 91 smaller cells for delay (9 at 0.2 LSB, 82 at 0.3 LSB).
- Dev smoke in a scratch copy (results/S5m_20261211_2143_smoke there, tt at 1.8 V, the 48 smoke rows of the configuration): 40 rows kept (20 of S4q and 20 new, 18 of them feasible at all three temperatures), 4 pruned for clipping, 4 infeasible; R1m: deviation 0 at 27 C and on the kept rows; R2q 6.5e-16; 497 s, mostly the DC sweeps of the models.

## Not modelled
- Everything S4q does not model. The relaxed limit does not change any value S4q computed; it only computes more rows.

## Record (after the freeze)
