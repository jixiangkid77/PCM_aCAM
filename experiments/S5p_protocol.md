# S5p: the final selection rule with a leakage condition on the co-design cell (0.2 and 0.3 LSB)

Plan: `experiments/S5p_config.json`. Code: `experiments/S5p_leakage.py`, `experiments/S5p_leak_model.py`.
The S5i and S5n code runs unchanged; three of its functions are wrapped in the S5p process.

## Why

- The leakage weight of a cell is the match-line current of a matched cell one LSB inside both of its bounds,
  relative to the current of its lower pull-down at the switching voltage (S5a). A row reads as a mismatch when the
  weights of its cells add up to about one, so the weight sets how many matched cells near their bounds a row
  tolerates.
- S5a recorded the weight for 19 pairs. Its decision Q5a (the co-design cell within 5 % of its baseline) held for 6
  of them. S5e made the other three quantities of S5a (settling, search time, energy per search) conditions of the
  selection; the weight stayed a reported quantity.
- In the stored records of the final selections (chosen pairs of the array choices; M the co-design cell, U its
  baseline):

  | | final S5i (0.2, 0.3 LSB), 78 pairs, 41 distinct cell pairs | final S5n (0.4, 0.6 LSB), 87 pairs, 33 distinct cell pairs |
  |---|---|---|
  | largest M/U over the three conditions and two drift ends (`each`) | 1.01 to 2.00 | 1.01 to 1.70 |
  | pairs with it at most 1.00 / at most 1.05 / above 1.25 | 0 / 12 / 21 | 0 / 21 / 43 |
  | per condition, the larger drift end of each cell (`life`) | 0.84 to 1.31 | 0.84 to 1.31 |
  | pairs with it at most 1.00 / at most 1.05 / above 1.25 | 12 / 23 / 7 | 4 / 31 / 11 |
  | smallest M/U over the conditions and ends | 0.77 to 1.18 | 0.78 to 1.16 |

  In every chosen pair the co-design cell has the larger weight at one condition and drift end at least; at another
  it can have the smaller one. The weights depend mainly on D, on the node (at the supply node the swing per LSB
  grows by 1/a with drift, so the weight falls with time; with the input remap it does not) and on the pull-down's
  subthreshold slope. 47 of the 78 pairs have a co-design cell with a smaller D than its baseline.
- The forests of S5j and S5o count bound violations only (their protocols, Not modelled). Their statement that
  baseline and co-design agree in accuracy holds for ideal sensing. A comparison of the two cells at equal accuracy
  needs the weight in the rule, or a row-level evaluation, or both. This experiment puts the weight in the rule; the
  row-level forests of the resulting cells are a separate experiment.

## What is done

- The final rule of S5i (S5f rule, staleness term, pool sign-off with follow-up selections) at 0.2 and 0.3 LSB, on
  the S5m spaces and from copies of the final S5i records, as in the check R1n of S5n. The starting exclusions are
  those of the final S5i run.
- Two conditions are added to the co-design searches (families M); the baseline searches are unchanged:
  - leakage: on the post-layout delay records, the weight of the co-design cell is at most 1.05 times that of its
    baseline (the margin of Q5a). Main form `each`: at every condition (tt 27 °C; ss, programmed at 27 °C and read at
    -40 °C, 1.62 V; ff, 27 °C to 85 °C, 1.98 V) and at both drift ends (a = 1, a(1 y)). This is the form of Q5a and
    of the delay condition of the rule (every quantity at every condition and drift end). Second form `life`: per
    condition, the larger of the two drift ends of each cell. It is run after the main form, as a second selection,
    and reported under its own labels.
  - footprint: a co-design row must have a smaller footprint than its baseline (the footprint is the design-space
    area by which the rule orders the rows). A search that finds no such row reads `none`; the final rule would
    otherwise walk through rows larger than the baseline, each of which needs a layout and a delay record.
- A nominal model screens the rows before the post-layout evaluation (`S5p_leak_model.py`): one pull-down sweep at
  V_DS = 0.75 VDD, the divider's I-V surface and the inverter's transfer curve per size and point; the divider nodes
  are load-line roots; the upper bound is verified at the programming point and read at the read point. A row passes
  the screen if its model ratio is at most 1.09. The decision is always taken on the post-layout records at 1.05.
- Both additions only remove rows from a co-design search. From the same exclusions, the cell that a search keeps is
  therefore never earlier in the order of the rule (footprint) than without them. This says nothing about layout
  areas where their order differs from the footprint order, and nothing about a median over chosen pairs: a slot
  that loses its co-design cell leaves the median. Every median is reported with the number of pairs, array cases
  and groups behind it and with the number without a co-design cell; per slot, the rows that each addition leaves
  are counted.
- A cell that the leakage condition rejects is stored like a cell rejected for delay (reason `delay`; the list
  `failing` holds `leak_weight`) and counts towards the 8 rejections after which a search without a kept cell ends
  as `none within budget` (S5f). Such slots are undetermined; they are counted apart, with the number that had a
  leakage rejection. The rejected cells are reported by what they failed: delay only, leakage only, both.
- Runs: `S5p_each_<stamp>` (main), then `S5p_life_<stamp>`. The second starts from a copy of the records of the
  first (`--records-from`), so that a cell is laid out and evaluated once; R1p then shows that these records still
  give the final S5i selections with both conditions off. Its pool sign-off is its own; it reads the pools of the
  first.

### The leakage weight, exactly

Post-layout weight (the stored quantity, S5a): field `leak_weight` of a delay record at a condition and drift end,
`metrics["<condition>|<end>"]`, conditions `tt27`, `ss27_m40_v162`, `ff27_85_v198`, ends `a1`, `a1y`. The match line
is at VDD; the current is divided by 100 nA W/L of the extracted lower pull-down (its size on the layout grid, up to
1.2 % from the design value in W/L).

Ratio of a pair, co-design cell M against baseline U, with w(condition, end):

- `each`: max over the three conditions and the two ends of w_M / w_U.
- `life`: max over the three conditions of max_end w_M / max_end w_U.

Nominal weight (the screen). For a cell (node, D, pull-down factor k, inverter, divider W and L), a condition with
programming point P and read point R (`tt27`: tt27, tt27; `ss27_m40_v162`: ss27_v162, ssm40_v162; `ff27_85_v198`:
ff27_v198, ff85_v198) and a drift factor a (1, or a(1 y) of the uniform drift of E4):

- V_sw(point): gate voltage at which the nominal pull-down carries 100 nA W/L at V_DS = VDD.
  V_Y*(point): inverter input at which its output equals V_sw.
- G(theta) = g_lo + (g_hi - g_lo) theta, levels theta_j = j/15. I_div(v, V_DS): nominal divider current.
  M_c(x) at a point: the gate voltage with I_div(M_c(x), V_sw) = c G(x) D.
- Lower bound at level j: conductance G(theta_j). Upper bound at level j + 2, verified on the shared data line at
  P: G_u = I_div,P(M_1,P(theta_{j+2}), V_Y*,P) / D. Input x = theta_{j+1}.
- At R: both conductances times a. Supply node: branch supplies V_sw + D/a and V_Y* + D/a, data line M_1(x).
  Input remap: supplies V_sw + D and V_Y* + D, data line M_a(x).
- X and Y: the divider nodes (the PCM conductance from the branch supply to the node, the divider from the node to
  ground). The lower pull-down has its gate at X, the upper at the inverter output for the input Y.
- weight_j = [I_pd(X) + I_pd(inverter(Y))] / I_pd(V_sw), pull-down currents at V_DS = 0.75 VDD;
  weight = max over j = 0..13.

The post-layout weight takes its currents at V_DS = VDD and a fixed reference; the nominal weight takes numerator
and reference at 0.75 VDD. R2p measures the difference together with that of the layout.

The screen limit. With dev = model / record - 1 of a cell value and s = (1 + max dev) / (1 + min dev) over the cells,
a pair whose record ratio is at most 1.05 has a model ratio of at most 1.05 s. The limit 1.09 therefore drops no
passing pair as long as s <= 1.09 / 1.05 = 1.0381, which R2p requires.

## Checks

| | Check | Role |
|---|---|---|
| R1p | With both conditions off, the copied records give the final S5i selections without new work (a dry round; the record `r1i.json`, as R1n). With `--records-from`, the counters are compared with those of the run the records come from | stops the run |
| R2p | The nominal model against the post-layout records: s <= 1.0381. (a) Before the rounds, on every stored record of S5a, S5e, S5f, S5i and S5n. (b) At decide, on these together with the records made under S5p, which the model has not seen | (a) stops the run; (b) gate |
| R3p, R4p | R2i and R3i of S5i on this run (nominal points of the pools; model against pool) | gate |
| R5p | R1f to R5f of S5f on the records of this run; selection decided | gate |
| R6p | The pair statistic reproduces S5l on the final S5i records (R6n) | gate |
| R7p | Independent check of the selections, `experiments/S5p_independent/s5p_independent_check.py`, written without reading `S5p_leakage.py`, `S5p_leak_model.py`, `S5n_relaxed.py`, `S5i_poolsignoff.py`, `S5f_reselect.py` or `S5f_terms.py`. It uses the selection check of S5n (R8n) unchanged for every condition of the S5f and S5i rule and adds: (a) every chosen co-design cell meets the leakage condition of the form of the run on the stored records and has the smaller footprint; (b) every row ahead of a choice in the order of the rule, and every row of a search without a choice, fails for a proved reason: a reason of R8n, the footprint, a stored record ratio above 1.05, or the screen. The screen is proved by an own nominal ratio r (own netlists; ngspice solves every branch): r > 1.01 x 1.09 proves it; with 0.99 x 1.09 <= r <= 1.01 x 1.09 the row is counted as close and is proved by the stored model ratio (`leak_model.json`) above 1.09; a row with r < 0.99 x 1.09 that nothing else explains fails the check; (c) the own nominal weights against the stored model weights for every cell computed in (b) and at least 40 cells, within 1 % | stand |
| R8p | The S5i independent check on this run (pools, budget values and decisions of every condition; as R5n) | stand |
| R9p | Every baseline selection equals that of the final S5i run, unless a condition that exceeded in the pools of this run excluded the S5i cell | gate |
| R10p | Screened rows from above (`S5p_leakage.py screen-check`): among the rows that the co-design searches of the final selections start from, with a smaller footprint than the baseline and a model ratio above 1.09 and at most 1.12, the 6 cells with the smallest ratio get a layout and a post-layout record (in `<run>/screen_check`, apart from the records of the selection); each must have a record ratio above 1.05 | stand |
| R11p | The S5a independent check on a chosen pair whose co-design cell was evaluated in this run (decide writes it to `sel/s5a/pairs.json`). A run that evaluated no cell (a `life` run from copied records can) has nothing to check; R11p of the run its records come from stands for it | stand |

The labels are written only if R1p to R6p and R9p pass, every group is decided and the rounds end with no exceeding
record. They stand only if R7p, R8p, R10p and R11p pass. If R2p (b) or R10p fails, the screen may have dropped a
passing row: the limit is then raised to cover the deviation found and the run repeated from its records, as an
amendment. A budget cap that is reached ends the selection undecided (`budget_exceeded_<kind>`); the gate then fails.

R2p (a) is not a test of the model on new cells: the model was fitted to no parameter, but its one structural
choice (the upper bound verified at the programming point) was made against these records. R2p (b) and R10p are the
tests on cells the model has not seen, from below and from above the screen limit.

## Criteria

Fixed before the run. Per scenario and target; the form `each` is the main statement.

- Q1p: the class of S5n's Q1n on the chosen pairs of the array choices (8-bit table; the baseline of an array case
  is the baseline cell with the smallest array cost). k: the groups in which every array case has a co-design cell
  and every chosen pair has r_cell <= 0.80 (layout areas). HOLDS: k >= 9 of 12 and both medians (pairs, distinct
  cell pairs) <= 0.80; LOST: no chosen pair or both medians >= 1.00; REDUCED otherwise. The label carries k, the
  groups whose only shortfall is a search that ended at the rejection limit (undetermined), the array cases with a
  co-design cell, the number of pairs and the medians.
- Q2p: the number of groups with a chosen co-design cell at A(M)/A(U) <= 0.80 (layout areas) against the baseline
  with the smallest layout area of the group, and against a baseline at the same node.
- Reported: per group, the change of the median r_cell from the final S5i selections; the pairs of the final S5i
  selections on the basis of this run (footprint of the co-design cell below the baseline's) and what became of
  each; per slot, the rows the search starts from, those with a smaller footprint and those inside the screen, and
  what removed the cell that the final S5i run chose (footprint, screen, leakage on the records, other); slot
  statuses; rejected cells by what they failed; searches at the rejection limit; the stored leakage ratios of the
  chosen pairs in both forms and the model ratio over the record ratio; the pool clipping.
- The same labels for the form `life`, under keys that carry the form.

What the outcomes mean:

- A group has an area advantage at equal leakage only under the form `each`: the co-design cell is smaller and its
  weight is within 5 % of the baseline's at every condition and at both drift ends.
- Q1p of the form `each` is expected to read REDUCED where the cheapest baseline sits at the supply node with
  D = 0.2 or 0.3 V (forecast below). The weight of such a baseline falls with drift; a co-design cell with the input
  remap keeps its weight, and one at the supply node cannot have a larger D than 0.3 V, the top of the grid. If Q1p
  reads REDUCED or LOST for a scenario and target, the co-design is not smaller at equal leakage against the
  cheapest baseline there; what remains is the advantage against a baseline at the same node (Q2p) and the
  trade-off of the form `life`.
- A pair chosen under `life` but not under `each` has a co-design cell that leaks more than its baseline at one
  drift end (in the dev runs: a remap co-design cell against a supply-node baseline, after one year). Its lifetime
  worst case is within 5 % of the baseline's. Its area ratio is reported as a trade-off, not as an advantage at
  equal accuracy.
- The row-level accuracy of the chosen pairs is not decided here.

## Known before the freeze

- The table above (stored records). The final S5i pairs by node: 38 with both cells on the input remap, 24 with a
  supply-node baseline and a remap co-design cell, 16 with both at the supply node; no pair with a remap baseline
  and a supply-node co-design cell. Supply-node baselines of the final S5i selections by D: 0.15 V 11, 0.2 V 9,
  0.3 V 11.
- The final S5i pairs per scenario and target (C 0.2, C 0.3, G 0.2, G 0.3): 19, 21, 17, 21 pairs; median r_cell
  0.672, 0.798, 0.555, 0.651; groups with an advantage 11, 11, 10, 12 of 12; pairs with r_cell >= 1: 1, 0, 2, 0.
  The footprint condition removes one of the 78 pairs (C 0.2; r_cell 1.49). Of the 95 chosen co-design slots, 1 has
  a footprint not below its baseline's and 3 a layout area not below it.
- A scratch probe with the E4 row model (tt 27 °C isothermal, linear read, 100 forests, pools of 400 instances),
  with and without the leakage in the sensing. It covers 4 of the 41 distinct cell pairs of the final S5i
  selections, one pair of the dev run of the form `each` and two of the form `life`. Co-design minus baseline
  with leakage, pp [95 % interval]; `unif`: uniform drift without programming noise; s = 1: the AIHWKit statistics:

  | pair (baseline, co-design; D) | t0 `unif` | t0 s = 1 | 1 y `unif` | 1 y s = 1 |
  |---|---|---|---|---|
  | S5i: supply, remap; 0.3, 0.3 | +0.08 [-0.05, 0.22] | +0.16 [0.05, 0.27] | +0.56 [0.35, 0.76] | +0.25 [-0.06, 0.53] |
  | S5i: supply, remap; 0.3, 0.3 | -0.01 [-0.16, 0.14] | +0.19 [0.10, 0.30] | +0.53 [0.31, 0.75] | +0.27 [-0.04, 0.57] |
  | S5i: supply, supply; 0.3, 0.2 | +0.98 [0.71, 1.25] | +1.21 [0.98, 1.44] | +0.01 [-0.12, 0.13] | +0.12 [-0.07, 0.33] |
  | S5i: remap, remap; 0.3, 0.2 | +1.07 [0.80, 1.33] | +1.22 [1.01, 1.44] | +1.10 [0.85, 1.33] | +0.65 [0.41, 0.90] |
  | dev `each`: remap, remap; 0.3, 0.3 | +0.04 [-0.02, 0.10] | +0.11 [0.06, 0.17] | +0.06 [-0.07, 0.18] | -0.06 [-0.18, 0.07] |
  | supply baseline against the `each` co-design cell above (a pair of neither form) | -0.02 [-0.07, 0.03] | +0.07 [0.00, 0.14] | +0.51 [0.29, 0.73] | +0.14 [-0.16, 0.41] |
  | dev `life`: supply, remap; 0.3, 0.3 (C 0.2) | | +0.08 [0.01, 0.16] | | +0.17 [-0.14, 0.45] |
  | dev `life`: supply, remap; 0.3, 0.3 (C 0.3) | | +0.15 [0.06, 0.24] | | +0.22 [-0.10, 0.51] |

  With ideal sensing the pairs differ by -0.20 to +0.08 pp at s = 1. Under `unif` at t0 three pairs with a
  supply-node baseline read -0.76, -0.83 and -0.89 pp with ideal sensing: without programming noise the digits set
  ties inputs with bounds exactly (S5j: a 0.01 LSB error moves its accuracy by up to 0.8 pp), so this column says
  nothing about a pair. The two `life` pairs lose +2.2 and +2.4 pp on the synthetic set alone after one year
  (s = 1). The probe is not part of this experiment.
- The nominal model reads -3.25 % to +0.12 % of the 1224 stored values of 204 record keys (200 distinct cells;
  median -0.34 %), s = 1.0349. Without the programming point in the model the ff records of INV_S cells read up to
  18 % low: the upper branch moves towards its boundary between 27 °C and 85 °C.
- A forecast from stored records, optimistic for rows without records (a row is kept unless a stored record shows
  that it fails), footprint areas:
  - groups with a co-design row at <= 0.80 against the baseline with the smallest footprint, at 0.2 and 0.3 LSB:
    form `each` 40 of 48, form `life` 47 of 48; `each` with no margin (1.00) 9 of 48. At 0.4 and 0.6 LSB: `each` 36,
    `life` 43 of 48.
  - Q1p (array-choice baseline; C 0.2, C 0.3, G 0.2, G 0.3): groups with an advantage, form `each` 8, 5, 8, 10 of 12
    (REDUCED, REDUCED, REDUCED, HOLDS), form `life` 12, 11, 12, 12 (HOLDS). Array cases with a co-design cell: `each`
    334 of 480, `life` 480 of 480. The 146 cases without one under `each` all have a supply-node baseline, at
    D = 0.3 V (109) or 0.2 V (37).
  - The margin 1.05 and the form `each` were not chosen from these counts; they are those of Q5a
    (`S5a_config.json`, `leak_margin`).
- Dev runs at full fidelity on W15|linear|0.2 and W15|linear|0.3 (both scenarios), both forms, pool sign-off
  confirmed in round 0. They used a scratch wrapper, not the code of this experiment:
  - `each`: no co-design cell against the supply-node baseline (the cheapest; D = 0.3 V in all four); against the
    remap baseline r = 0.672, 0.794, 0.778, 0.672 (layout). Leakage ratios of the chosen pairs on their records
    1.017 to 1.037.
  - `life`: against the supply-node baseline 0.712, 0.642, 0.487, 0.718; ratios 1.021 to 1.040.
  - The first dev segment ran without the footprint condition: 100 minutes, six new cells of 21 to 65 um2, no group
    decided. The footprint condition and the reading against a baseline at the same node (Q2p) were added after
    these runs.
- Cost in the dev runs and the first smoke (14 new cells): layout 6 to 32 s and delay record 3 to 9 minutes per cell;
  exact budget rows 20 s to 14 minutes per batch; a pool 18 s to 11 minutes.
- A smoke of the first version of the code (W15|linear|0.2, both scenarios, forced exceedance): R1p and R2p pass;
  Q1p LOST 0 of 1 in both scenarios (no co-design cell against the supply-node baseline of the array cases), Q2p
  0 of 1 against the smallest baseline and 1 of 1 at the same node (0.725, 0.778); the model on its 4 new records
  -0.66 % to -0.23 %.
- Tests of this code before the freeze, on a copy of that smoke folder (`decide` and `screen-check` do not change a
  selection):
  - decide: R9p passes (4 baseline slots equal); the labels as above, with 0 of 10 array cases with a co-design cell
    in both scenarios. Of the cells that the final S5i run chose in these 8 slots, the footprint condition removes 1
    and the screen 5; 2 slots had none. Against the supply-node baseline no remap row is inside the screen (0 of 94
    and 0 of 68 rows with a smaller footprint).
  - R10p with 2 cells: model ratios 1.094 and 1.095, record ratios 1.095 and 1.097; both fail on their records.
  - A `life` smoke started from the records of that copy (`--records-from`): R1p passes (selections equal, no work
    requested, counters equal); decided without a new cell in 6 minutes; co-design cells against the supply-node
    baseline at r = 0.736 and 0.487 with `life` ratios 1.016 and 1.037 and `each` ratios 1.68 and 1.72; Q2p 1 of 1
    against the smallest baseline in both scenarios.
- R7p before the freeze: it passes on the first smoke folder (313 rows ahead of the co-design searches, all proved:
  energy cap 132, screen 158, budget 11, clipping 5, exclusion 4, delay 3; own weights against the stored model
  weights within 0.35 % for 142 cells), on the two dev folders (937 and 555 rows, all proved) and on the `life`
  smoke (157 rows, all proved). It fails on each of four planted faults (a chosen cell replaced by a smaller
  screened one; a stored ratio raised by 1 %; a stored model weight changed by 3 %; a chosen cell replaced by one
  with a footprint above the baseline's). No folder has a close row; with the band widened to 10 % for a test, 9
  rows are close, the check passes, and it fails when the stored weights of one of them are lowered by 2 %.
- A design review of this plan (2026-12-16, before the freeze) asked for: both noise models and the coverage of the
  probe; the counts behind every median and the binding of the footprint condition; the rejections split by what
  failed; R7p made exact; the criterion of R2p tied to the screen limit and applied to the new records; a check
  from above the limit (R10p); the baseline selections checked (R9p); the S5a check on a new cell (R11p); the
  budget counters in their units; the forecast of Q1p; the `life` ratios and the scratch nature of the dev runs
  disclosed; labels keyed by form. All were taken up.

## Not modelled

- Row-level accuracy. The leakage weight is a nominal, single-cell quantity at three conditions and two drift ends;
  the sign-off grid of the bound errors has more points. A weight within 5 % is not a statement about accuracy.
- Mismatch of the leakage (the row model of E4 holds it per instance; the weight here is the extracted nominal cell).
- A sensing scheme that suppresses the leakage, a gain stage in the lower branch, or quantized inputs.
- Other margins than 1.05, apart from the forecast at 1.00.
- The periphery that differs between the nodes beyond the table of the array cost (S5l).
- Everything listed as not modelled in S5i.

## Record

- Frozen at commit 1dd1505 (protocol, plan, code and R7p). Amendment 1 (check R8p; 26d85ee), in
  `S5p_amendment_1.json` with its reason and what was known when it was made: the S5i independent check compares the
  exclusion list with the exceeding conditions of the run alone, and an S5p run starts from the 42 exclusions of the
  final S5i run; R8p is run with `S5p_independent/s5p_pool_check.py`, which runs that check unchanged and reads its
  two differences on the exclusion list against the starting exclusions. I had not run the S5i check on an S5p
  folder before the freeze.
- Smoke `results/S5p_each_20261216_1027_smoke` (form `each`; W15|linear|0.2, both scenarios; the smoke budgets,
  100-instance pools, one forced exceedance and one follow-up round as in the S5i smoke): one segment, 2026-12-16
  10:28 to 11:20 JST; decide and the checks until 11:42.
  - R1p passes (2 selections equal, no work requested). R2p (a) passes: 1224 values of 204 record keys, model over
    record -3.25 % to +0.12 %, s = 1.0349 (limit 1.0381).
  - The selections, the 43 exclusions and the history of the rounds equal those of the first smoke before the
    freeze. 4 cells were laid out and evaluated (f028 to f031).
  - decide: R3p to R6p and R9p pass (14 pools; 4 baseline slots equal). R2p (b) passes: the 4 new cells read -0.66 %
    to -0.23 %; s with the stored records 1.0349. The gate is false, as in every smoke (status `max_rounds`).
  - The labels, not written in a smoke: Q1p|each LOST in C and G (0 of 1 groups; 0 of 10 array cases with a
    co-design cell: the array baseline is the supply-node cell, against which no remap row is inside the screen, 0
    of 94 and 0 of 68 rows with a smaller footprint); Q2p|each 0 of 1 against the smallest baseline and 1 of 1 at
    the same node (r = 0.725 in C, 0.778 in G; leakage ratios on the records 1.023 and 1.023).
  - R7p passes (`independent_check_s5p.json`): 12 searches; the 2 chosen co-design cells meet the leakage condition
    and the footprint condition, stored and recomputed ratios equal; 313 rows ahead in the 8 co-design searches, all
    proved (first reason: energy cap 132, screen 158, budget 11, clipping 5, exclusion 4, delay 3; no close row); own
    nominal weights against the stored model weights for 142 cells, largest deviation 0.35 %; 214364 values of the
    S5n selection check compared, largest relative deviation 2.2e-16.
  - R8p passes under amendment 1 (`independent_check_r8p.json`): the S5i check compares 1363 values in its group R4i
    and 423 reported values; its only differences are the two items on the exclusion list (42 at the start, 1 of the
    run); 36 anchors, largest deviation 3.8e-14.
  - R10p passes (`r10p.json`; 2 cells in a smoke): model ratios 1.094 and 1.095, record ratios 1.095 and 1.097; both
    fail the leakage condition on their records. 28 screened cells lie between 1.09 and 1.12.
  - R11p passes (`sel_smoke/s5a/independent_check.json`): the chosen pair of G, f001
    (U|dac_remap|0.2|96|INV_Sn4|4.1151|1.4697) and f028 (M|dac_remap|0.2|8|INV_Sx2|1.68|4), at the three
    conditions and both drift ends: 846 values, none outside the tolerance.
- Main run, form `each`: `results/S5p_each_20261216_1142`, from 2026-12-16 11:42 JST.
  - R1p passes (48 selections equal to the final S5i ones, no work requested, counters equal). R2p (a) passes
    (s = 1.0349).
  - Segment 1 (budget 100 min): the selection decided all 48 groups in round 0 at 12:36 (7 new cells, f028 to f034,
    16.6 to 42.6 um2); the 16 pools of round 0 missing from the S5i and S5n pools were built by 13:25. The segment
    was then stopped at 13:42 from outside, while it evaluated the 144 conditions of round 0: the job that ran it
    had a time limit of two hours, and the evaluation of all conditions does not look at the segment budget. Nothing
    of it had been written; the selection and the pools were stored. Segment 2 (budget 70 min, from 13:44) evaluated
    the 144 conditions again: none exceeds, status `confirmed` at 14:05 after round 0.
  - decide: R3p (96 pools), R4p (2.4e-10 LSB), R5p, R6p and R9p pass (96 baseline slots equal to the final S5i
    ones). R2p (b) passes: the 7 new cells read -0.65 % to -0.23 %; s with the stored records 1.0349. The gate
    passes; the labels are written.
  - Labels (form `each`):

    | scenario, target | Q1p | groups with an advantage | array cases with a co-design cell | pairs (distinct cell pairs) | median r_cell (distinct cell pairs) | Q2p smallest baseline; same node |
    |---|---|---|---|---|---|---|
    | C, 0.2 | REDUCED | 8 of 12 | 86 of 120 | 14 (5) | 0.672 (0.629) | 10 of 12; 12 of 12 |
    | C, 0.3 | REDUCED | 5 of 12 (1 undetermined) | 61 of 120 | 10 (4) | 0.794 (0.713) | 10 of 12; 11 of 12 |
    | G, 0.2 | REDUCED | 8 of 12 | 84 of 120 | 11 (3) | 0.778 (0.381) | 10 of 12; 12 of 12 |
    | G, 0.3 | HOLDS | 10 of 12 | 100 of 120 | 17 (9) | 0.672 (0.636) | 10 of 12; 12 of 12 |

  - Every group without an advantage lacks a co-design cell in some array cases; every array case without one has
    a supply-node baseline, apart from 3 cases of C, 0.3 (W14 nonlinear), whose searches ended at the rejection
    limit (undetermined; none of their rejections is a leakage rejection). The forecast before the freeze gave the
    same group counts (8, 5, 8, 10).
  - Chosen pairs: leakage ratios on the records 1.011 to 1.049 (`each`); model ratio over record ratio 0.998 to
    1.001. Every pair has r_cell <= 0.80.
  - Against the final S5i selections: of the 78 S5i pairs, 52 have a pair in the same slot here (12 with the same
    cells); the baselines of 24 S5i pairs have none. The median r_cell of the groups rises in 21 of 38 compared groups
    (median change +0.007, largest +0.315); 10 groups lose every pair. In G, 0.2 the median of the pairs with a pair
    in both runs rises by 0.224: the remap co-design cells with D = 0.15 and 0.2 V that S5i chose leak more than
    their baselines and are replaced by larger cells.
  - Co-design slots (all four): 65 chosen, 91 none, 2 none within budget. Rejected cells on the records: delay only 77,
    leakage only 6, both 9; 1 unbuildable. Of the co-design cells of the final S5i run in these slots: kept 15,
    removed by the screen 75, by the leakage on the records 4, by the footprint 1; 63 slots had none.
  - R7p passes (`independent_check_s5p.json`, 345 s): 254 searches (96 baseline, 158 co-design); the 65 chosen
    co-design cells meet the leakage condition (largest ratio 1.049) and the footprint condition, stored and
    recomputed ratios equal; 5919 rows ahead in the co-design searches, all proved (first reason: screen 3315, energy
    cap 2232, clipping 139, budget 104, delay 77, exclusion 36, delay and leakage 9, leakage 6, unbuildable 1); one
    close row (M|supply|0.3|8|INV_Sn4|0.42|1, own ratio 1.0858), proved as unbuildable; own nominal weights against the
    stored model weights for 604 cells, largest deviation 0.35 %; 230460 values of the S5n selection check, largest
    relative deviation 2.2e-16. Rows removed by the footprint condition alone 1224 (of 20408 rows with a larger
    footprint; a lower bound, most of the others cannot be decided on the budget from the stored records), by the
    screen alone 558.
  - R8p passes under amendment 1 (`independent_check_r8p.json`): the S5i check compares 8247 values in R4i and 4526
    reported values (144 conditions, 96 pools of 2000 instances); its only differences are the two items on the
    exclusion list (42 at the start, none of this run); 36 anchors, largest deviation 3.8e-14.
  - R10p passes (`r10p.json`): 103 screened pairs (76 cells) lie between 1.09 and 1.12; of the 7 cells with the
    smallest model ratio (1.0916 to 1.0955) one is unbuildable and 6 were laid out and evaluated: record ratios 1.0927
    to 1.1984, all above 1.05.
  - R11p passes (`sel/s5a/independent_check.json`): the chosen pair of G, W15 linear 0.2, f001
    (U|dac_remap|0.2|96|INV_Sn4|4.1151|1.4697) and f032 (M|dac_remap|0.2|8|INV_Sx2|1.68|4), 3 conditions, both drift
    ends: 846 values, none outside the tolerance.
  - Found in R10p: the record of M|dac_remap|0.3|8|INV_Sn8|0.84|4 has weight 1.002 at ff27_85_v198, a = 1, where the
    model reads 0.913 (-8.9 %); M|dac_remap|0.3|2|INV_Sx2|0.42|2 reads -1.8 % there. Both lie outside the band of R2p
    (-3.25 % to +0.12 %), on the low side. R2p (b) is taken at decide on the records of the selection and did not
    include them. Reading (post hoc): the screen drops a passing row only if (1 + dev_M) / (1 + dev_U) > 1.038; every
    baseline of this run is a final S5i baseline (R9p) inside the band of R2p (a), so this needs dev_M > +0.43 %, and
    no record of S5a to S5p reads above +0.17 % (the largest, +0.16 %, is a cell of the run of the form `life`). A
    low reading of a co-design cell admits more rows to the post-layout evaluation and cannot drop one. A weight of
    1.002 means that this cell alone, matched one LSB inside its bounds at 85 C, nearly discharges the match line;
    the row-level evaluation (S5q) has to cover such cells.
- Main run, form `life`: `results/S5p_life_20261216_1441`, from the records of the run of the form `each`
  (`--records-from`), 2026-12-16 14:41 JST.
  - R1p passes (48 selections equal to the final S5i ones, no work requested, counters equal to those of the run of
    the form `each`). R2p (a) passes (s = 1.0349).
  - Segment 1 (14:49 to 16:01, budget 70 min): 47 of 48 groups decided; 5 new cells (f035 to f039, 16.6 to
    28.5 um2). Segment 2 (from 16:01): the last group decided at 16:01; 4 pools built; 164 conditions evaluated, none
    exceeds; status `confirmed` at 16:38 after round 0.
  - decide: R3p (105 pools), R4p, R5p, R6p and R9p pass (96 baseline slots equal to the final S5i ones). R2p (b)
    passes: the 12 cells evaluated under S5p that this run holds (7 of the run of the form `each`, 5 of this run) read
    -1.34 % to +0.16 %; s with the stored records 1.0353. The gate passes; the labels are written.
  - Labels (form `life`):

    | scenario, target | Q1p | groups with an advantage | array cases with a co-design cell | pairs (distinct cell pairs) | median r_cell (distinct cell pairs) | Q2p smallest baseline; same node |
    |---|---|---|---|---|---|---|
    | C, 0.2 | HOLDS | 12 of 12 | 120 of 120 | 18 (10) | 0.672 (0.548) | 12 of 12; 12 of 12 |
    | C, 0.3 | HOLDS | 10 of 12 (1 undetermined) | 117 of 120 | 16 (8) | 0.794 (0.637) | 10 of 12; 11 of 12 |
    | G, 0.2 | HOLDS | 12 of 12 | 120 of 120 | 15 (6) | 0.778 (0.426) | 12 of 12; 12 of 12 |
    | G, 0.3 | HOLDS | 12 of 12 | 120 of 120 | 21 (13) | 0.672 (0.628) | 12 of 12; 12 of 12 |

  - In C, 0.3 the two groups without an advantage are W14 linear (a supply > remap pair at r_cell 0.892) and W14
    nonlinear (3 array cases whose searches ended at the rejection limit, as under the form `each`). The forecast
    before the freeze gave 12, 11, 12, 12 groups.
  - 85 co-design slots have a cell (65 under the form `each`): the 65 slots of the form `each` with the same cell in
    60 of them, and 20 slots in which the form `each` has none, all with a supply-node baseline and a remap co-design
    cell. In these 20 pairs the co-design cell leaks more than its baseline at one drift end: ratios in the form
    `each` 1.198 to 1.724, in the form `life` at most 1.05.
  - Leakage ratios of all chosen pairs in the form `life` 0.838 to 1.050; model ratio over record ratio 0.992 to
    1.001.
  - Against the final S5i selections: the baseline of every S5i pair but one (C, 0.3) has a pair here. The median
    r_cell of a group rises in 15 of 48 groups (largest +0.224; median change 0); no group loses its pairs.
  - R7p passes (168 s): 254 searches (96 baseline, 158 co-design); the 85 chosen co-design cells meet the leakage
    condition of the form `life` (largest ratio 1.0495) and the footprint condition, stored and recomputed ratios
    equal; 2849 rows ahead in the co-design searches, all proved (first reason: energy cap 2174, screen 371, delay 94,
    budget 84, clipping 83, exclusion 29, leakage 12, delay and leakage 1, unbuildable 1); 11 close rows, each proved
    by the stored model ratio; own nominal weights against the stored model weights for 157 cells, largest deviation
    0.019 %; 244323 values of the S5n selection check; the copied records are read from this run folder.
  - R8p passes under amendment 1: 9283 values in R4i and 5144 reported values (164 conditions, 105 pools); only the
    two items on the exclusion list differ (42 at the start, none of this run); 36 anchors, largest deviation 3.8e-14.
  - R10p passes: 329 screened pairs (128 cells) between 1.09 and 1.12; the 6 cells with the smallest model ratio
    (1.0903 to 1.0949) have record ratios 1.0927 to 1.1972, all above 1.05 (one record from the selection, five made
    in `screen_check`).
  - R11p passes: the chosen pair of G, W14 nonlinear 0.3, f018 (U|supply|0.15|64|INV_Sn8|3.36|1.2) and f039
    (M|dac_remap|0.2|2|INV_Sn2|0.42|2): 846 values, none outside the tolerance.
- Reading. Under the form `each` the co-design cell is smaller than its baseline at equal leakage against a baseline
  at the same node in 11 or 12 of 12 groups at every scenario and target (Q2p), but against the cheapest baseline of
  the array cases only in 8, 5, 8 and 10 of 12 groups (Q1p REDUCED in three of the four): where the cheapest baseline
  sits at the supply node, its weight falls with drift and no remap co-design cell stays within 5 % at both drift
  ends. The form `life` keeps the advantage in 12, 10, 12 and 12 groups (HOLDS), with co-design cells that leak up to
  72 % more than their baselines at one drift end; it is a trade-off, not an advantage at equal leakage. The
  row-level accuracy of these cells is not decided here.
