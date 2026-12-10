# S5i protocol: the S5f selections with the update staleness in the budget, signed off in device pools

Frozen before the smoke run. Plan: `experiments/S5i_config.json`; code: `experiments/S5i_poolsignoff.py`.

Inputs, read only:
- the S5f run `results/S5f_20261210_1835` (rule, records, layouts, delay records) and everything it reuses;
- E5 (`results/E5_20261024_0210/e52_limits.csv`): the update rule of the compensation;
- the device pools of S4q and S4r (`pools/`), and the pool builder of S4q (`S4q_noniso.pool_job`, 2000 instances of the E4 draws);
- the evaluation functions of S4p (`cell_levels_2`), S4r (`S4r_posthoc_sinh.levels`) and E5 (`quantized_switch`, `x_of_v`).

## Why
- **No pool evidence for the selected cells.** S4q and S4r evaluated every selected cell in device pools at its binding pair, and replaced a cell that exceeded its limit there. S4v, S5e and S5f changed the selections without repeating this.
  - 15 of the 51 cells chosen in S5f appear in the S4q or S4r confirmation records, and those were evaluated at one year and at the S4q pairs only.
  - 16 S5f records bind at a = 1, which no pool evaluation covers.
  - The S5f budget values of the chosen cells lie at 0.953 L in the median and at up to 0.9994 L. The model agreed with the pools within 0.968-1.033 (S4q, S4r). A sign-off by the model alone can therefore pass cells that the pools would not.
- **A missing term.** The S5f budget leaves out the staleness of the compensation between two updates (S1 and S5f list it as not modelled).
  - E5 and E6 update the compensation when the drift factor has moved by r = 1.1 % (61-64 updates in the first year).
  - With that rule the staleness is of the size of the replica term (0.03 against 0.02-0.05 LSB). The budget and the update count of E6 do not fit together without it.
- **Formulas only.** The compensation terms and their root-sum-square with the cell error are formulas (S1). They were checked against E5, which is isothermal and uses other cells.

## Rule
- As S5f, with two additions.
- **Update staleness.** The compensation holds the drift factor of its last update, and a new update follows when the estimate has moved by the fraction r = 0.011 (E5: 0.0110-0.0115).
  - The held value is centred in the step, so its relative error against the estimate is uniform in [-r/2, r/2] (rms r / sqrt(12)).
  - Like the replica error it is a relative error of a_hat, common to an array. It enters the replica term: q' = sqrt(q^2 + r^2 / 12), at every drift factor.
  - The other terms and the budget condition are those of S5f.
- **Pool sign-off with follow-up** (below). A row that exceeds its limit in the pools is excluded, and the selection is repeated.

## What is done
- **Selection state.** The S5f records are copied into the run (`sel/`). The S5f selection code runs on this copy, unchanged.
  - First with the S5f terms and no exclusion (R1i).
  - Then the staleness is written into the copied terms. The budget values computed with the S5f terms are set aside; the stored range values and data-line terms do not depend on q and are kept.
- **Conditions.** For every chosen record (U_n and M_{u,n} of every group), grouped by (scenario, cell, error column, L):
  - the binding pair: the pair (P, R) of the scenario with the largest budget value at the five stored drift factors (the lower bound of the S5f protocol, with the terms of this plan);
  - the drift factors a = 1, a(1 d), a(30 d), a(1 y).
- **Pools.** 2000 instances per (cell hardware, PVT point), built with the S4q builder for both points of the pair. Stored S4q and S4r pools of the same hardware and point are reused.
- **Pool evaluation** at each drift factor, for the read of the group (linear, or s(V) = V0 sinh(V / V0) with the group's V0 and exponent):
  - threshold verify on the pool of P, read on the pool of R with the references of R (tracked), as S4q;
  - at the supply node the supply rule is V_SL = V_sp,nom(R) + D / a, also for the nonlinear reads, as in the S4q model;
  - e_sys: per branch type, the rms over the encoded levels of the per-level rms over the instances (clipped instances and errors above 15 LSB excluded, as S4n); the larger of the two types.
- **Pool budget value.** B_sys(a) = sqrt((e_sys(a) / g)^2 + e_rep'(a)^2 + e_DL(a)^2 + e_SL(a)^2), with the terms of this plan and the node guard g, against L. As in S4q and S4r, the pool error is held against the guarded limit.
- **Decision per condition.** The condition exceeds if B_sys > L at any of the four drift factors (point estimate). A percentile bootstrap interval (2000 resamples of the instances) is reported where B_sys is within 5 % of L.
- **Follow-up.** The rows of exceeding conditions are excluded for their (scenario, error column, L), and the selection is repeated. New cells get layouts, delay records, budget values and pools as above. Rounds repeat until no chosen record exceeds, at most 6 follow-up rounds. A condition evaluated in an earlier round is not evaluated again.
- **Compensation in the loop** (reported, not part of the decision). At the binding drift factor of each condition, on the same pools, for 64 arrays:
  - a_hat = a (1 + r u) / (1 + q z): z standard normal per array in 32 antithetic pairs (z, -z), q the S1 replica value for 1024 replicas at the time of a; u stratified over [-1/2, 1/2];
  - the supply-line voltage rounded to the grid of the 10-bit DAC (1.8 V / 1023), supply node only;
  - the data line rounded to the 8-bit grid on the span of the read map, with the E5 convention (verify exact, read quantized);
  - at the input remap the map uses a_hat; at the supply node the supply uses a_hat.
  - The total error (same statistic as e_sys, over instances and arrays) is compared with sqrt(e_sys^2 + e_add^2), once with the replica term of this plan and once with that of a uniform drift (15 q' rms_l(g_l / dg)), which is what the pools contain.

## Checks
- **R1i.** Before the staleness is added, and with no exclusion, the selection code reproduces the S5f selections from the copied records without new work (same keys, statuses and rejections; same record counts).
- **R2i.** Every pool used: its nominal switching points equal the model's within 1e-6 V.
- **R3i.** The evaluation function of this plan equals `cell_levels_2` of S4p for every linear-read condition (both nodes), and `S4r_posthoc_sinh.levels` for every nonlinear-read condition at the input remap, within 1e-9 LSB, with the same clipping flags.
- **R4i.** Independent check, written without reading `S5i_poolsignoff.py`: the staleness in the terms, the binding pairs, e_sys, the pool budget values and the decisions of every condition from the stored pools.

The labels are written only if R1i-R3i pass and the rounds ended with no exceeding record. They stand only if R4i passes.

## Criteria
- **Q1i.** MODEL_HOLDS_AT_SELECTED_CELLS_k/K: drift points of all evaluated conditions where the model error and e_sys agree within max(15 %, 0.02 LSB), the tolerance of the earlier validations.
- **Q2i.** SELECTED_CELLS_MEET_BUDGET_IN_POOLS_k/K after the follow-up rounds, with the number of rounds and exclusions.
- **Q3i.** BUDGET_FORMULA_NOT_BELOW_LOOP_k/K: conditions where the simulated total does not exceed the formula with the terms of this plan.
- **Reported:**
  - per condition: e_sys, the model error, the terms, B_sys and its interval, the loop totals, the shares of instance-levels beyond 0.5 and 1 LSB;
  - the range of model / e_sys;
  - the slots that changed against S5f (by the staleness, and by the pool sign-off), and the cell areas;
  - the S5f labels (Q1f-Q3f) recomputed for the final selections.

## Known before the freeze
- The S5f results and the two reviews of 2026-12-11 that asked for this step.
- The supply-node evaluation of the nonlinear reads in pools is new in this plan. S4r had it for the input remap only. R3i cannot check it against earlier code; Q1i compares it with the S4q model.
- Choice of r: the E5 rule is kept so that the update counts of E5 and E6 stay valid. A finer rule (more updates) would shrink the term in proportion to r.
- Dev runs in a scratch copy (smoke groups C and G W15|linear|0.2, pools of 100 instances, 8 arrays), before these files were final:
  - First run, with the S5f terms: R1i passed; 10 conditions and 20 pools; 4 conditions exceeded (one of them forced); the follow-up selection started and stopped at the S5f smoke budget of 6 delay cells.
  - Second run, with the follow-up limited to the forced condition: R1i and R2i passed; R3i largest difference 1.3e-10 LSB; round 1 built 2 pools and evaluated 1 new condition; the model was within tolerance at 80 of 80 drift points. With 100 instances the bootstrap intervals are about +-10 %, and 3 of 10 conditions exceeded.
  - One stored S4q pool pair with 2000 instances (U|supply|0.3|28|INV_Sn4|2.2224|0.7937, sf 27 -> -40 C at 1.98 V): the evaluation function gives the S4q value (e_sys 0.19753 LSB); one evaluation takes 0.13 s.
  - Third run, with the staleness: R1i passed; the staleness part of the replica term is 0.033 LSB (16 levels), so e_rep' is 0.038 LSB at a = 1 and 0.057 LSB at a(1 y), against 0.019 and 0.046 LSB in S5f. The selection of the two groups went deeper than in S5f (one new baseline layout) and stopped where a candidate needed a Monte Carlo clipping record, which the S5f smoke budget does not allow.
  - Changes after these runs:
    - the staleness term was added after the first two runs, when the review of the budget showed that the E5 update rule makes it as large as the replica term;
    - the arrays of the loop are drawn in antithetic pairs, because the cell error has a mean and a non-zero sample mean of z shifted the total;
    - conditions of earlier rounds are reused;
    - the smoke follows up the forced condition only, and its S5f budgets are raised (6 Monte Carlo cell-points, 14 delay cells, 150 exact rows).

## Not modelled
- As S5f, except the staleness. In particular: PCM programming and read noise in the pools (the pools hold the transistors; the PCM follows the uniform drift), the activation-energy spread, DAC nonlinearity and offset.
- Only the binding pair of each condition is evaluated in pools, at four drift factors. Another pair could be worse in the pools than in the model.
- The decision uses point estimates, as S4q and S4r did.
- The first-year update count belongs to r = 0.011. The updates are not simulated in time.

## Record (after the freeze)
