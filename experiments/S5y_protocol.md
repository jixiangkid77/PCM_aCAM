# S5y protocol: read time of the shared look-up table of S5g, and what the serial reads add to a search

Plan: `experiments/S5y_config.json`; code: `experiments/S5y_table_read.py`. The table netlist is that of S5g (`S5g_periphery.py`, unchanged). New third-party files: the transistor netlists of two standard cells (`third_party/sky130_fd_sc_hd_spice_s5y`) and the model of their pMOS (`third_party/sky130_fd_pr_subset_hvt`), both unmodified, with manifests.

Inputs, read only:
- `experiments/S5g_config.json`, `experiments/S5g_periphery.py` (class `Table`) and the S5g run `results/S5g_20261211_0031/periphery.json`;
- the two third-party folders above and `third_party/sky130_fd_pr_subset_pvt` (the nMOS model);
- the confirmed S5t main runs `results/S5t_each_20261218_0904` and `results/S5t_life_20261218_0904` (`decision.json`, part B: the chosen pair of every case; `config_used.json`; `decision_s5t.json`), the selections they name, the stored post-layout records (the S5a metrics read with `s5a_metrics` of `S5e_reselect.py`, and the delay records of the plan), and the features per dataset (`results/E6_20261024_1032/overhead.csv`).

## Why
- S5h, S5l, S5t and S5x find an array advantage that holds over the whole periphery box only when the array shares one look-up table. A shared table is read once per feature before a search: 4 reads for iris, 64 for digits.
- S5g gave the table an area from two standard-cell netlists and listed its timing as not modelled. So the option the area result rests on has a latency cost that is not stated anywhere.
- This step gives the read time of both netlists from their transistor netlists, and sets the reads of one search against the stored search times of the chosen cells.

## Definitions: the read path
- **Table** (S5g): 256 entries of 8 bits. Each output bit has a tree of four levels of `mux4_1`; level l (0 to 3) is selected by address bits 2l (pin S0) and 2l+1 (pin S1); level 0 has 64 multiplexers fed by the storage outputs, and the output X of the k-th multiplexer of a level goes to data pin A(k mod 4) of multiplexer k div 4 of the next level; the one multiplexer of level 3 gives the output bit. Over the eight output bits an address bit of level 0 drives 512 select pins, of level 1 128, of level 2 32, of level 3 8.
- **Netlists.** `T_lo`: no buffers; the address source drives the select pins. `T_hi`: every select net has a tree of `buf_1` with fan-out 4, as S5g counts it: 128, 32, 8, 2 buffers for 512 pins (the level of 128 drives the pins, the source drives the level of 2); 32, 8, 2 for 128 pins; 8, 2 for 32; 2 for 8. The fixed map `M0_hi` of S5g is the same tree with the same rule, so it has the read path of `T_hi`.
- **Simulated path** of address bit i (output bit 0, the first multiplexer of every level):
  - `T_hi`: an ideal source on the source net; one buffer per level, source side first; every net carries all loads of its driver: beside the cell on the path, 1 more buffer on the source net, 3 more buffers on each net between buffer levels, and 3 more multiplexers on the last net, each with the same select pin (S0 or S1) on the net and every other input at 0. `T_lo`: the ideal source drives the select pin of the path multiplexer directly, and no other load is simulated.
  - the multiplexer of level i div 2: the select pin of the bit (S0 for even i, S1 for odd i) from that net, the other select pin low, A0 low, and A1 (even i) or A2 (odd i) high, the other data pins low; so its output follows the address bit;
  - every further level: the output of the level before on pin A0, the other data pins and both select pins low;
  - the output of the level-3 multiplexer drives one `buf_1` input.
  - Supply pins of every cell: VPWR and VPB at VDD, VGND and VNB at 0. The outputs of the extra cells and of the load buffer are left open.
- **Source**: 0 V until 1 ns, a linear edge of 100 ps to VDD, VDD until 21 ns, a linear edge of 100 ps to 0; `.tran 2p 41n` (41 ns; 2 ps is the print step and, by the default of ngspice, the largest time step).
- **Wire capacitance** C: a capacitor to ground on every buffer output on the path and every multiplexer output on the path, the last one included; none on the source net and none on the output of the load buffer. C = 0, 10 and 50 fF; C = 0 is the netlist alone (no capacitor).
- **Conditions** (the names of the delay records): `tt27` = tt corner, 27 °C, 1.80 V; `ss27_m40_v162` = ss, -40 °C, 1.62 V; `ff27_85_v198` = ff, 85 °C, 1.98 V. Models: `sky130_fd_pr__nfet_01v8` of the pvt subset and `sky130_fd_pr__pfet_01v8_hvt`; ngspice-42 with the settings of the other steps (`set ngbehavior=hsa`, `set ng_nomodcheck`) and one thread.
- **Delays** of a transient: from the source crossing VDD/2 to the first crossing of VDD/2 by the output in the same direction, for the rising and for the falling edge (`.measure`; values between time points are interpolated linearly). A transient counts as run when ngspice ends without error and the two delays and the three output levels of R1y are found. **Read time** of a netlist at a condition and C: the largest of the 16 delays of the eight address bits.

## Definitions: the reads of one search
- **Case**: a case of part B of the S5t run of a form (`part_b.final.cases`) with the bound `shared` and the status `chosen`: scenario, group, dataset, the baseline cell U and the co-design cell M with their nodes.
- **Search time** of a cell at a point: `t_search_s` of its stored post-layout record; the six points are the three conditions at t0 (`a1`) and at one year (`a1y`), and the read time of a point is that of its condition. The records are collected as S5p collected them: the S5a metrics first, then the delay record files in the order of the plan, a later file replacing an earlier one. (Seven cells have records in two of the files whose search times differ by up to 5e-12 relative, so the order matters at that level.) The keys of the cases are found as they are.
- **Reads of one search**: F times the read time, F the number of features of the dataset.
- **Periphery of a design**: at node `dac_remap` the rewritable table, `T_lo` or `T_hi`; at node `supply` the fixed map, either folded into the DAC (no read, time 0) or the netlist `M0_hi` (the read time of `T_hi`).
- **Reads over the search time of M**, per periphery choice of the node of M (`T_lo`, `T_hi`; or `none`, `T_hi` at `supply`): F t_read(choice, condition) / t_search(M, point); the smallest and the largest over the six points. The summaries use the cases with M at `dac_remap`.
- **Latency ratio** of a pair for a periphery (k_M, k_U): the largest over the six points of (t_search(M) + F t_read(k_M)) / (t_search(U) + F t_read(k_U)). With both cells at the same node they share the periphery: k_M = k_U over the two choices of that node. With different nodes every choice for M counts with every choice for U (four combinations). In the result file a combination is written `kM|kU` and a pair type `U node>M node`. **Worst** and **best**: the largest and the smallest over the combinations. Without reads: the largest over the six points of t_search(M) / t_search(U).

## What is done
- 144 transients: 2 netlists, 8 address bits, 3 conditions, 3 values of C; the read times.
- Per form, case and C: the reads over the search time of M, the latency ratios, their worst and best.
- Per form, dataset and C: the cases and pair types, the reads of one search for both netlists at the three conditions, and over the cases the smallest, median (for an even number the mean of the two middle values) and largest of: the search-time ratio without reads, the worst and the best latency ratio, the largest reads over the search time of M with `T_hi` and the smallest with `T_lo`; and the cases with a worst latency ratio of at most 1.
- No labels. This step states a cost that S5g lists as not modelled. It changes no label of an earlier step.
- One run of about ten minutes. No smoke run: there is one path, and the runs before the freeze (Known) are full runs.

## Checks
- **R0y.** The S5t runs are of their form, not smoke runs, and passed their gate. The table of this step is the table of the S5g run: 680 multiplexers in both netlists, 512 select pins on each of the two low address bits, the fan-out rules of the plan (none for `T_lo`, 4 for `T_hi`), the same rule for `M0_hi`, and the S5g gate passed.
- **R1y.** All 144 transients ran; in each the output is below 5 % of VDD at 0.5 ns, above 95 % at 20.6 ns and below 5 % at 40.6 ns; both delays are positive; the read time does not fall when C grows.
- **R2y.** Every file of the two new third-party folders has the hash of its manifest, and no file is outside the manifest. (The pvt subset is an older folder; it is among the inputs of R5y.)
- **R3y.** For every case both records are found; the search-time ratio without reads, from the stored records, equals `delay.worst.t_search_s` stored with the selection record of M (relative 1e-12); and at each of the six points the search time of each of the two records equals its settling time plus its sensing time (`settle_max_s` + `t_s_s`, relative 1e-12).
- **R4y.** Independent check (`experiments/S5y_independent/s5y_read_check.py`), written without reading `S5y_table_read.py`: its own decks from this protocol, the S5g table and the same cells and models, run with ngspice; every delay and read time compared with `decision_s5y.json` (relative 1e-5; the three output levels within 1 mV); from the read times of the result file its own arithmetic for every case and summary value (relative 1e-9).
- **R5y.** The hashes of the input files are the same at the end of the run as at the start.

## Known before the freeze
- **The numbers of this step are known before the freeze.** The stored records are frozen and the transients are deterministic, so the development runs already give the result: 2026-12-19 17:01 JST (the transients alone), 17:13 to 17:23 (the whole step) and, with the final code and plan, 18:07:10 to 18:15:01. The read times are the same in all three. The run after the freeze must reproduce the run of 18:07.

Read time (ns): the largest over the eight address bits and both edges.

| netlist | wire capacitance per net (fF) | tt 27 C 1.80 V | ss -40 C 1.62 V | ff 85 C 1.98 V |
|---|---|---|---|---|
| T_lo | 0 | 0.991 | 2.620 | 0.513 |
| T_lo | 10 | 1.340 | 3.175 | 0.749 |
| T_lo | 50 | 2.101 | 4.943 | 1.310 |
| T_hi | 0 | 1.344 | 3.300 | 0.756 |
| T_hi | 10 | 1.934 | 4.259 | 1.166 |
| T_hi | 50 | 4.408 | 11.570 | 2.616 |

Per address bit 0 to 7, netlist alone, tt (ns; the larger of the two edges): `T_lo` 0.991, 0.928, 0.734, 0.670, 0.476, 0.413, 0.218, 0.156; `T_hi` 1.344, 1.263, 1.005, 0.924, 0.666, 0.585, 0.327, 0.247. Address bit 0 sets the read time in all 18 combinations of netlist, condition and capacitance.

Form `each` (171 cases with one shared table and a chosen pair). Ratios: median, largest over the cases.

| dataset, capacitance per net | features | cases (M at `dac_remap`) | pair types (U node>M node) | reads of one search, `T_hi`, tt / ss (ns) | reads over the search time of M, `T_hi` | same, `T_lo`: smallest | search-time ratio M/U without reads | latency ratio with reads, worst | cases at most 1 |
|---|---|---|---|---|---|---|---|---|---|
| iris, 0 fF | 4 | 32 (24) | dac_remap>dac_remap 17, supply>dac_remap 7, supply>supply 8 | 5.4 / 13.2 | 0.009, 0.011 | 0.0021 | 0.748, 0.940 | 0.749, 0.940 | 32 of 32 |
| wine, 0 fF | 13 | 32 (24) | dac_remap>dac_remap 21, supply>dac_remap 3, supply>supply 8 | 17.5 / 42.9 | 0.033, 0.041 | 0.0070 | 0.748, 0.940 | 0.752, 0.940 | 32 of 32 |
| synthetic, 0 fF | 20 | 36 (36) | dac_remap>dac_remap 36 | 26.9 / 66.0 | 0.055, 0.062 | 0.0107 | 0.748, 0.930 | 0.754, 0.931 | 36 of 36 |
| breast_cancer, 0 fF | 30 | 34 (32) | dac_remap>dac_remap 32, supply>supply 2 | 40.3 / 99.0 | 0.082, 0.094 | 0.0161 | 0.748, 0.930 | 0.757, 0.931 | 34 of 34 |
| digits, 0 fF | 64 | 37 (37) | dac_remap>dac_remap 37 | 86.0 / 211.2 | 0.175, 0.200 | 0.0343 | 0.748, 0.930 | 0.766, 0.933 | 37 of 37 |
| iris, 10 fF | 4 | 32 (24) | as above | 7.7 / 17.0 | 0.013, 0.016 | 0.0026 | 0.748, 0.940 | 0.750, 0.940 | 32 of 32 |
| wine, 10 fF | 13 | 32 (24) | as above | 25.1 / 55.4 | 0.047, 0.058 | 0.0084 | 0.748, 0.940 | 0.754, 0.941 | 32 of 32 |
| synthetic, 10 fF | 20 | 36 (36) | as above | 38.7 / 85.2 | 0.079, 0.090 | 0.0130 | 0.748, 0.930 | 0.757, 0.931 | 36 of 36 |
| breast_cancer, 10 fF | 30 | 34 (32) | as above | 58.0 / 127.8 | 0.118, 0.135 | 0.0195 | 0.748, 0.930 | 0.761, 0.931 | 34 of 34 |
| digits, 10 fF | 64 | 37 (37) | as above | 123.8 / 272.6 | 0.251, 0.287 | 0.0415 | 0.748, 0.930 | 0.775, 0.933 | 37 of 37 |
| iris, 50 fF | 4 | 32 (24) | as above | 17.6 / 46.3 | 0.030, 0.038 | 0.0040 | 0.748, 0.940 | 0.752, 0.940 | 32 of 32 |
| wine, 50 fF | 13 | 32 (24) | as above | 57.3 / 150.4 | 0.108, 0.133 | 0.0131 | 0.748, 0.940 | 0.761, 0.942 | 32 of 32 |
| synthetic, 50 fF | 20 | 36 (36) | as above | 88.2 / 231.4 | 0.179, 0.205 | 0.0202 | 0.748, 0.930 | 0.768, 0.933 | 36 of 36 |
| breast_cancer, 50 fF | 30 | 34 (32) | as above | 132.2 / 347.1 | 0.268, 0.307 | 0.0303 | 0.748, 0.930 | 0.776, 0.934 | 34 of 34 |
| digits, 50 fF | 64 | 37 (37) | as above | 282.1 / 740.5 | 0.573, 0.655 | 0.0647 | 0.748, 0.930 | 0.801, 0.939 | 37 of 37 |

Form `each`, largest worst latency ratio by pair type at 0 / 10 / 50 fF: dac_remap>dac_remap (143 cases) 0.933 / 0.933 / 0.939; supply>dac_remap (10) 0.535 / 0.538 / 0.552; supply>supply (18) 0.940 / 0.941 / 0.942. No case of form `each` has a worst latency ratio above 1.

Form `life` (237 cases with one shared table and a chosen pair).

| dataset, capacitance per net | features | cases (M at `dac_remap`) | pair types (U node>M node) | reads of one search, `T_hi`, tt / ss (ns) | reads over the search time of M, `T_hi` | same, `T_lo`: smallest | search-time ratio M/U without reads | latency ratio with reads, worst | cases at most 1 |
|---|---|---|---|---|---|---|---|---|---|
| iris, 0 fF | 4 | 48 (40) | dac_remap>dac_remap 17, supply>dac_remap 23, supply>supply 8 | 5.4 / 13.2 | 0.011, 0.011 | 0.0021 | 0.748, 0.969 | 0.749, 0.974 | 48 of 48 |
| wine, 0 fF | 13 | 48 (40) | dac_remap>dac_remap 21, supply>dac_remap 19, supply>supply 8 | 17.5 / 42.9 | 0.035, 0.041 | 0.0070 | 0.748, 0.969 | 0.752, 0.986 | 48 of 48 |
| synthetic, 0 fF | 20 | 47 (47) | dac_remap>dac_remap 36, supply>dac_remap 11 | 26.9 / 66.0 | 0.055, 0.062 | 0.0107 | 0.748, 0.969 | 0.754, 0.995 | 47 of 47 |
| breast_cancer, 0 fF | 30 | 47 (47) | dac_remap>dac_remap 32, supply>dac_remap 15 | 40.3 / 99.0 | 0.082, 0.094 | 0.0161 | 0.748, 0.969 | 0.757, 1.008 | 46 of 47 |
| digits, 0 fF | 64 | 47 (47) | dac_remap>dac_remap 37, supply>dac_remap 10 | 86.0 / 211.2 | 0.175, 0.200 | 0.0343 | 0.748, 0.969 | 0.766, 1.076 | 46 of 47 |
| iris, 10 fF | 4 | 48 (40) | as above | 7.7 / 17.0 | 0.016, 0.016 | 0.0026 | 0.748, 0.969 | 0.750, 0.977 | 48 of 48 |
| wine, 10 fF | 13 | 48 (40) | as above | 25.1 / 55.4 | 0.051, 0.058 | 0.0084 | 0.748, 0.969 | 0.754, 0.995 | 48 of 48 |
| synthetic, 10 fF | 20 | 47 (47) | as above | 38.7 / 85.2 | 0.079, 0.090 | 0.0130 | 0.748, 0.969 | 0.757, 1.009 | 46 of 47 |
| breast_cancer, 10 fF | 30 | 47 (47) | as above | 58.0 / 127.8 | 0.118, 0.135 | 0.0195 | 0.748, 0.969 | 0.761, 1.030 | 46 of 47 |
| digits, 10 fF | 64 | 47 (47) | as above | 123.8 / 272.6 | 0.251, 0.287 | 0.0415 | 0.748, 0.969 | 0.775, 1.140 | 46 of 47 |
| iris, 50 fF | 4 | 48 (40) | as above | 17.6 / 46.3 | 0.036, 0.038 | 0.0040 | 0.748, 0.969 | 0.752, 0.987 | 48 of 48 |
| wine, 50 fF | 13 | 48 (40) | as above | 57.3 / 150.4 | 0.116, 0.133 | 0.0131 | 0.748, 0.969 | 0.761, 1.028 | 47 of 48 |
| synthetic, 50 fF | 20 | 47 (47) | as above | 88.2 / 231.4 | 0.179, 0.205 | 0.0202 | 0.748, 0.969 | 0.768, 1.080 | 46 of 47 |
| breast_cancer, 50 fF | 30 | 47 (47) | as above | 132.2 / 347.1 | 0.268, 0.307 | 0.0303 | 0.748, 0.969 | 0.776, 1.154 | 46 of 47 |
| digits, 50 fF | 64 | 47 (47) | as above | 282.1 / 740.5 | 0.573, 0.655 | 0.0647 | 0.748, 0.969 | 0.801, 1.408 | 39 of 47 |

Form `life`, largest worst latency ratio by pair type at 0 / 10 / 50 fF: dac_remap>dac_remap (143 cases) 0.933 / 0.933 / 0.939; supply>dac_remap (78) 1.076 / 1.140 / 1.408; supply>supply (16) 0.940 / 0.941 / 0.942. Sixteen combinations of case and capacitance have a worst latency ratio above 1 (2 at 0 fF, 3 at 10 fF, 11 at 50 fF). All are supply>dac_remap pairs, the worst combination being the table `T_hi` for M and a map folded into the DAC for U. The best combination of each stays below 1 (0.727 to 0.958):

| scenario, group | dataset | capacitance (fF) | worst | best | without reads |
|---|---|---|---|---|---|
| C, W14\|linear\|0.3 | breast_cancer | 0 / 10 / 50 | 1.008 / 1.030 / 1.154 | 0.958 / 0.950 / 0.912 | 0.969 |
| C, W14\|linear\|0.3 | digits | 0 / 10 / 50 | 1.076 / 1.140 / 1.408 | 0.946 / 0.931 / 0.863 | 0.969 |
| C, W14\|linear\|0.3 | synthetic | 10 / 50 | 1.009 / 1.080 | 0.956 / 0.930 | 0.969 |
| C, W14\|linear\|0.3 | wine | 50 | 1.028 | 0.943 | 0.969 |
| C, W14\|linear\|0.2 | digits | 50 | 1.043 | 0.750 | 0.807 |
| C, W15\|linear\|0.3, W15\|v2_b+0\|0.3, W15\|v2_b+0.5\|0.3 | digits | 50 | 1.062 each | 0.727 | 0.780 |
| G, W15\|linear\|0.2 | digits | 50 | 1.064 | 0.829 | 0.887 |
| G, W14\|linear\|0.3 | digits | 50 | 1.099 | 0.789 | 0.856 |
| G, W15\|linear\|0.3 | digits | 50 | 1.023 | 0.742 | 0.796 |

- **Development.**
  - The transistor netlists of the standard cells use `sky130_fd_pr__pfet_01v8_hvt`, which none of the model subsets of this repository holds; the model folder `third_party/sky130_fd_pr_subset_hvt` was added for this step (unmodified files, three library files written here).
  - Only `mux4_1` and `buf_1` are on the read path: the storage outputs are static during a read, so the latch and the flip-flop of the two table netlists are not simulated. Their netlists were fetched with the other two and are not stored.
  - The runs of 17:01 and 17:13 ran ngspice without a settings file. The environment variable for the thread count does not limit the threads of ngspice-42 (found by the writer of the check), so the step now writes `.spiceinit` into the deck folder: the settings of the other steps and `set num_threads=1`. The run of 18:07 has them. Against the run of 17:13: every read time, every case value and every summary value is the same; 3 of the 288 delays differ in the last printed digit (1e-15 s, at most 4.9e-7 relative; none of them sets a read time) and 73 of the 432 output levels differ by 1e-13 V or less. Two of the three decks rerun with each setting alone: the digit follows `set ngbehavior=hsa` and `set ng_nomodcheck`, not the thread count.
  - R3y had one condition at first (the ratio against the stored `delay.worst.t_search_s`). A planted change of a search time at a point that does not set the ratio passed it, so the second condition was added (search time = settling time + sensing time at every point). No result changed.
- **Planted faults** on the step (15 faults and one control, the transients replaced by the stored results of a development run; against the run of 18:07): a transient that fails, no output swing, no return to low, a high start level, a negative delay, a read time that falls with the capacitance (R1y); a changed cell netlist, a changed model file, an extra file in the model folder (R2y); the S5t run of the other form, another table, another fan-out rule (R0y); a changed record, a missing record (R3y); an input that changes during the run (R5y). Each fails the check expected and no other; the control passes with no deck differing from the development run. A first round on the run of 17:13 gave 14 of 16: the change of R3y above, and one expectation of mine was wrong (the run of the other form fails R0y only).
- **Independent check** (written from this protocol and the input files; its writer did not read `S5y_table_read.py` or any deck of the step, and the check opens the code file only to compare its hash) on the run of 18:07, with all 144 transients run anew twice (510 s and 523 s) and once from its cache: 21 011 values compared, none differs. Its 288 delays, from its own decks with the wave output of ngspice and its own interpolation, agree with the result file within 4.2e-7 relative (the result file holds the seven digits that `.measure` prints) and its 18 read times within 3.9e-7; the tolerance of R4y was set to 1e-5 on this before the freeze. Every case and summary value rebuilt from the read times of the result file agrees (relative 1e-9; largest deviation 0). Its own checks hold: the table facts and the S5t runs of R0y, R1y, R2y (3 and 11 files), R3y (171 and 237 cases; settling plus sensing on 2052 and 2844 record entries, deviation 0), 68 input hashes. On the run of 17:13 an earlier version of the check (without the settings file, tolerance 1e-4) compared 21 011 values, none differing, with a largest deviation of the delays of 4.2e-7; it reported one changed input, the plan, whose check text I had edited after that run. Planted faults on the check, in copies of the result file of the run of 18:07: by its writer 18 and one control (two delays, a read time, the bit of a read time, an output level, four row values, four summary values, a removed row, a doubled row, a stored input hash, the number of decks, a gate field), by me 16 and one control (among them a delay changed by 2e-5, a read time by 1e-4, a latency ratio by 1e-6, a search time by 1e-6, a buffer level of a path, a dropped row, two gate fields): all found, controls pass.
- The writer of the check reported where this protocol did not fix a value: the unused data pins of the path multiplexers and the pins of the extra multiplexers, where the capacitors sit, the print step and the time step, how a delay is taken from the time points, the order in which the records are merged, the periphery choice behind "reads over the search time of M", the labels of the combinations, the median of an even number, the scope of R2y, and the ngspice settings. The wording above was completed; no number changed.
- **What the numbers say, before the run.** With the buffered netlist and no wire capacitance the reads of one search are 0.9 % (iris) to 17.5 % (digits) of the co-design cell's search time (medians); at 50 fF per net 3 % to 57 %. In form `each` every chosen pair keeps a latency ratio of at most 1 with the reads, at every capacitance and periphery choice. In form `life` it does not hold for every pair.

## Not modelled
- Placement and routing: the wire capacitance is a parameter here, not a result. The address source and its driver (`T_lo` is simulated with an ideal source, so its read time is a lower bound).
- The register that holds a remapped code per column, the control of the read sequence, the write of the table, and the energy of the reads.
- Whether the reads of the next search can overlap the current search (a pipeline): the reads are added to the search time here.
- One table per feature column needs no serial read, but then no array advantage is robust (S5h, S5t, S5x).

## Record (after the freeze)

### Run
- Frozen at commit c674de8 (2026-12-19 18:40 JST), pushed before the run.
- Run `results/S5y_20261219_1841` (18:41:28 to 18:49:45 JST), with the code and plan of the freeze (hashes in the result file). Gate pass.
- The run reproduces the development run of 18:07 in every value of the result (`read`, `forms`) and of the gate.

### Checks
- **R0y**: both S5t runs are of their form, not smoke runs, and passed their gate; 680 multiplexers in the table of this step and in both netlists of the S5g run, 512 select pins on each of the two low address bits, fan-out rule none for `T_lo` and 4 for `T_hi` and `M0_hi`, S5g gate passed.
- **R1y**: 144 of 144 transients ran with a full swing and a return to low; all 288 delays positive; in none of the six pairs of netlist and condition does the read time fall when the capacitance grows.
- **R2y**: 3 files of the cell folder and 11 of the model folder have the hashes of their manifests; no file outside a manifest.
- **R3y**: 171 (`each`) and 237 (`life`) cases, no record missing; largest relative deviation from the stored `delay.worst.t_search_s` 0.0; settling plus sensing equals the search time at every point of both records.
- **R5y**: 61 input files, none changed.
- **R4y** (`independent_check.json`): 21 011 values compared, none differs, with all 144 transients run anew (501 s). Its 288 delays are within 4.2e-7 relative of the result file (tolerance 1e-5) and its 18 read times within 3.9e-7; every case and summary value rebuilt from the read times of the result file agrees (largest deviation 0); its own checks hold (the table facts and the S5t runs of R0y, R1y, R2y, R3y with 2052 and 2844 record entries, 68 input hashes, among them the plan and the code of the freeze).

### Result
The tables under Known are the result, reproduced value for value. In words:
1. **Read time.** The buffered netlist `T_hi` reads in 1.34 ns at tt 27 °C 1.80 V, 3.30 ns at ss -40 °C 1.62 V and 0.76 ns at ff 85 °C 1.98 V as a netlist alone, and in 4.41, 11.57 and 2.62 ns with 50 fF on every net of the path. `T_lo` with an ideal address source, a lower bound, reads in 0.99, 2.62 and 0.51 ns (2.10, 4.94 and 1.31 ns with 50 fF). Address bit 0, with 512 select pins, sets the read time in all 18 combinations.
2. **Reads of one search** (`T_hi`, netlist alone): 5.4 ns for iris (4 features) to 86 ns for digits (64) at tt, 13 to 211 ns at ss. The search times of the chosen co-design cells at `dac_remap` are 0.42 to 4.9 µs over the six points.
3. **Reads over the search time of the co-design cell** (form `each`, `T_hi`, the largest of the six points; median and largest over the cases): iris 0.9 % and 1.1 %, wine 3.3 % and 4.1 %, synthetic 5.5 % and 6.2 %, breast cancer 8.2 % and 9.4 %, digits 17.5 % and 20.0 %. With 50 fF per net: iris 3.0 % and 3.8 %, wine 10.8 % and 13.3 %, synthetic 17.9 % and 20.5 %, breast cancer 26.8 % and 30.7 %, digits 57.3 % and 65.5 %. With `T_lo` the smallest shares are 0.2 % (iris) to 3.4 % (digits) as a netlist alone.
4. **Latency ratio M/U with the reads, form `each`**: all 171 cases stay at or below 1 at every capacitance and for every periphery choice. The largest worst ratio is 0.940, 0.941 and 0.942 at 0, 10 and 50 fF, against 0.940 without reads. Pairs at the same node pay the same reads, so their ratio moves toward 1 and cannot cross it (dac_remap>dac_remap: 0.930 without reads, 0.933 to 0.939 with them at 0 to 50 fF). The 10 supply>dac_remap pairs stay at 0.552 or below.
5. **Form `life`**: 16 of the 711 combinations of case and capacitance have a worst ratio above 1 (2, 3 and 11 at 0, 10 and 50 fF; the largest 1.076, 1.140 and 1.408). All are supply>dac_remap pairs, and the worst combination is the table `T_hi` for the co-design cell against a map folded into the DAC for the baseline. The best combination of every case stays below 1 (largest 0.967), and with the netlist `M0_hi` for the map of the baseline every case stays at or below 0.976.

### What this step does not show
- The read time of a placed and routed table. The wire capacitance is a parameter (0, 10, 50 fF per net), and `T_lo` has an ideal address source.
- The register for the remapped codes, the control of the read sequence, the write of the table, and the energy of the reads.
- A pipeline in which the reads of the next search overlap the current search; the reads are added to the search time here.
- The reads change no selection: the cells are those of S5p, chosen without the reads in the delay comparison.

### Use
- The shared table, on which the robust array decisions of S5h, S5l, S5t and S5x rest, has a latency cost of one read per feature and search. It has to be stated with any array-level claim: below 5 % of the search time for iris and wine, 4 to 9 % for synthetic and breast cancer, and 14 to 20 % for digits as a netlist alone (`T_hi`), and up to two thirds of the search time for digits at 50 fF per net.
- In form `each`, the form of the condition the results use, the delay comparison of the chosen pairs keeps its direction with the reads at every capacitance and periphery choice.
- In form `life` it is conditional for supply>dac_remap pairs: it holds if the baseline's fixed map is counted as the netlist `M0_hi`, and it can turn over if that map is folded into the DAC at no delay.
- No label of an earlier step changes.
