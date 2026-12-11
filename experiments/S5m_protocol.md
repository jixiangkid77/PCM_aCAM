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

### Run
- Frozen at commit ecc62df. R3m uses `experiments/S5m_independent/s5m_independent_check.py` (sha256 b945b121dfa2971c041b4b285d5015f0f623abfa4ea054c480259a03186827da), written from this protocol and the S4q files without reading `S5m_space.py`.
- Smoke run `results/S5m_20261211_2152_smoke` (tt at 1.8 V, the 48 smoke rows): 40 rows kept (20 of S4q and 20 new, 18 of the new ones feasible at all three temperatures), 4 infeasible and 4 pruned for clipping, both as in S4q; R1m and R2m pass (deviation 0 at 27 C and on the kept rows, R2q 6.5e-16); R3m passes; 490 s.
- Main run `results/S5m_20261211_2201`:
  - init linked ff_v162, ff_v198, ss_v162 and ss_v198 from the S4q run (the same files).
  - Invocations (each starts at most two combos in two processes; times JST): 12-11 22:01 tt_v180 and sf_v180, stopped at the 2-hour limit of a background process at 00:01; 12-12 00:02 the same two, resumed from their saved state in the 85 C stage (rows 1391 and 1403; `resumed at stage 2` in the combo logs), written at 00:14; 00:14 ff_v180 and sf_v198, done 01:34; 01:34 tt_v198 and fs_v198, done 02:47; 02:47 ss_v180 and fs_v180, done 03:58; 03:58 tt_v162 and sf_v162, done 05:09; 05:09 fs_v162 alone, done 06:49. Every invocation after the first ended with exit status 0. No saved state is left.
  - Every invocation stored the same 79 file hashes as init, and they equal the frozen files.
  - The first pair took about 2.1 h (7604 s and 7730 s): from 22:04 to 00:01 a development run of the next step ran in a scratch copy on the same two cores. The resumed computation and its order are those of an uninterrupted job (S4q); the load slowed the pair, not its results.
  - Without other load a combo took 69-80 min, within the estimate above. fs_v162 took 5995 s although it ran alone; its three temperature stages took 1.4-1.5 times as long as those of ss_v180 (the pairs about the same). It was also the slowest combo in S4q (5443 s against 3362-4865 s for the others), so the time belongs to the combo, not to the run.

### Corrections to "Known before the freeze" (found after the freeze; no effect on the computation)
- The S5i selections: 36.8 and 25.3 um^2 (U) and 14.1 and 13.3 um^2 (M) are medians of the model area of the chosen records, pooled over both scenarios, not of the layout area. The layout-area medians are 47.1 and 33.6 um^2 (U) and 22.9 and 21.6 um^2 (M).
- Same item: "the searches for M rejected 91 smaller cells for delay (9 at 0.2 LSB, 82 at 0.3 LSB)" counts the rejections in searches that then chose a cell. Over all M searches there were 236 rejections (22 at 0.2 LSB, 214 at 0.3 LSB).

### Checks
- R1m and R2m (`r1m.json`, `check.log`): PASS at all 15 combos. Keys equal those of S4q; the 27 C values and, for the rows S4q kept, the values at -40 C and 85 C and the six pairs equal those of S4q (largest relative difference 0); no prune reason differs from the rule; R2q 8.1e-16 to 1.06e-15, no non-finite value.
- R3m (`independent_check.json`, `independent_check.log`): PASS, all ten items (files, plan, keys, 27 C, kept rows at -40 C and 85 C, kept rows as pairs, prune rule, R2m, presence of the pair records, summaries); largest deviation 0, R2q at most 1.1e-15; 17 s.
  - Prune transitions from S4q, over the 11 pruned combos: infeasible stays infeasible at every combo; error -> kept 5902, error -> clipping 14172, error -> error 5150; clipping stays clipping (9947); no kept row of S4q is pruned.
  - The rows nearest a limit are far from the tolerance: among the rows S4q pruned for error, the smallest relative distance of the error to the new limit is 6.7e-5 (fs_v162, U|dac_remap|0.2|1|INV_Sx8|0.42|0.15, below the limit), and of the clipping to its cutoff 1.7e-4 (fs_v162). No prune decision rests on a difference near 1e-12.
- The spaces may be used by the next step (R1m, R2m and R3m pass).

### Reported
| combo | kept S4q | kept now | newly kept | of them feasible at all three temperatures | error -> clipping | run time (s) |
|---|---|---|---|---|---|---|
| tt_v180 | 3440 | 3996 | 556 | 506 | 1322 | 7604 (load) |
| sf_v180 | 3262 | 3890 | 628 | 568 | 1307 | 7730 (load) |
| ff_v180 | 3341 | 3888 | 547 | 484 | 1296 | 4477 |
| sf_v198 | 3166 | 3818 | 652 | 571 | 1346 | 4772 |
| tt_v198 | 3387 | 3969 | 582 | 509 | 1342 | 4375 |
| fs_v198 | 3682 | 4144 | 462 | 416 | 1232 | 4330 |
| ss_v180 | 3569 | 4068 | 499 | 483 | 1212 | 4266 |
| fs_v180 | 3670 | 4106 | 436 | 414 | 1274 | 4251 |
| tt_v162 | 3344 | 3872 | 528 | 525 | 1309 | 4135 |
| sf_v162 | 3197 | 3788 | 591 | 584 | 1264 | 4257 |
| fs_v162 | 3619 | 4040 | 421 | 398 | 1268 | 5995 |
| ff_v162, ff_v198, ss_v162, ss_v198 | 6502, 6806, 6430, 6686 | same (linked) | 0 | 0 | 0 | - |

- Newly kept rows: 5902 (5458 feasible at all three temperatures, 727 distinct rows), as counted before the freeze (421-652 per combo).
  - Per family and node (feasible at all three temperatures in brackets): M at the input remap 1728 (1429), M at the supply node 3827 (3682), U at the input remap 154 (154), U at the supply node 193 (193).
  - Rows infeasible at 27 C, over the five corners: 160-280 at 1.98 V, 200-442 at 1.8 V (ss and fs 440-442), 464-548 at 1.62 V. They do not depend on the limit and equal those of S4q.
- Smallest model areas among the newly kept rows feasible at all three temperatures:
  - M: 3.45 um^2 (M|supply|0.3|1|INV_M|0.42|0.5, at ss_v180, fs_v180, fs_v162); 4.13 um^2 (M|supply|0.3|1|INV_M|0.42|1, 7 combos); 4.36 um^2 (M|dac_remap|0.3|1|INV_M|0.84|0.5 and M|supply|0.3|1|INV_M|0.84|0.5, fs_v162); 4.49 um^2 (M|dac_remap|0.3|2|INV_M|0.42|1, the three sf combos).
  - U: 8.64 um^2 (U|dac_remap|0.3|4|INV_S|0.84|0.3, at ss_v180, fs_v180, fs_v162); 9.43 um^2 (U|dac_remap|0.3|4|INV_Sn2|0.84|0.3, 4 combos); 9.65 um^2 (U|dac_remap|0.2|6|INV_S|1.0288|0.3674 and U|dac_remap|0.3|6|INV_S|1.0288|0.3674).
  - These are rows of the spaces, not selections. A selection signs off clipping, budget, Monte Carlo and delay at the programming points of its scenario and may reject them.
