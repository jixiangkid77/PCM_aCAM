# Third-party notices

## Included

### SkyWater sky130 primitive device models (Apache License 2.0)

Folders: `third_party/sky130_fd_pr_subset/`, `third_party/sky130_fd_pr_subset_corners/`, `third_party/sky130_fd_pr_subset_e3b/`, `third_party/sky130_fd_pr_subset_pvt/`, `third_party/sky130_fd_pr_subset_skew/`, `third_party/sky130_fd_pr_subset_hvt/`.

- Source: https://github.com/google/skywater-pdk-libs-sky130_fd_pr, commit f62031a1be9aefe902d6d54cddd6f59b57627436. Copyright 2020 The SkyWater PDK Authors. Licensed under the Apache License, Version 2.0; a copy of the license is in each folder (`LICENSE`). The source repository has no NOTICE file.
- These are subsets: the nfet_01v8 and nfet_01v8_lvt models (and pfet_01v8 in `_e3b`) for the tt corner (tt, ss and ff in `_corners`), with a short library file `sky130_subset_<corner>.lib.spice` that includes them. `_pvt` holds the three devices at tt, ss and ff, and `_skew` holds them at tt, ss, ff, sf and fs. `_hvt` holds the files of pfet_01v8_hvt, the pMOS of the standard cells below, at tt, ss and ff.
- Modified (every folder but `_hvt`): in the `*.pm3.spice` files the global mismatch hooks (`*_slope_spectre` parameters) are replaced by the per-instance parameters `mm_vth0`, `mm_toxe`, `mm_voff` and `mm_nfactor`. Every changed file says so in comments marked `(pcm_acam patch)`, and the library files state the patch. `MANIFEST.json` in each folder lists the SHA-256 of the original and of the patched files; `src/pcm_acam/sky130_models.py` makes the subsets from a checkout of the source repository (`experiments/S4j_build_models.py` for `_skew`).
- `_hvt`: the seven model files are unmodified. The three files `hd_<corner>.lib.spice` are written for this repository; each includes the library file of `_pvt` and then the pfet_01v8_hvt files of that corner. `MANIFEST.json` lists the source, the commit and the SHA-256 of every file. `experiments/S5y_table_read.py` simulates the standard cells with them.
- SPICE netlists stored under `results/` include these model files by path; they do not contain the model text.

### SkyWater sky130 high-density standard-cell library, layout views and two netlists (Apache License 2.0)

Folders: `third_party/sky130_fd_sc_hd_lef/`, `third_party/sky130_fd_sc_hd_lef_s5g/`, `third_party/sky130_fd_sc_hd_spice_s5y/`.

- Source: https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd, commit ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1: the file `cells/dfxtp/sky130_fd_sc_hd__dfxtp_1.lef` (`_lef`), the layout views `cells/<cell>/sky130_fd_sc_hd__<cell>_<drive>.lef` of 17 cells (`_lef_s5g`) and the transistor netlists `cells/<cell>/sky130_fd_sc_hd__<cell>_1.spice` of mux4 and buf (`_spice_s5y`). Copyright 2020 The SkyWater PDK Authors. Licensed under the Apache License, Version 2.0; a copy of the license is in each folder (`LICENSE`).
- Unmodified. `experiments/E6_cost.py` reads only the cell size from the first (to estimate the storage area of a look-up table built from these flip-flops); `experiments/S5g_periphery.py` reads the cell sizes of the second for the area of its look-up-table netlists; `experiments/S5y_table_read.py` simulates the read path of that table with the two netlists. `MANIFEST.json` in each folder lists the source, the commit and the SHA-256 of every file.

### Resistor-ladder DAC sky130_ef_ip__rdac3v_8bit, one layout view (Apache License 2.0)

Folders: `third_party/sky130_ef_ip_rdac3v_8bit_lef/`, `third_party/sky130_ef_ip_rdac3v_8bit_lef_rte/`.

- Sources: https://github.com/efabless/sky130_ef_ip__rdac3v_8bit, commit 51a71b1af27fbb5e328536fa7c55e97698676015 (files `lef/sky130_ef_ip__rdac3v_8bit.lef`, `LICENSE` and `README.md`), and https://github.com/RTimothyEdwards/sky130_ef_ip__rdac3v_8bit, commit 73f0e42945b25aba44b02c5ad048ae9b4c4f5ead (files `lef/sky130_ef_ip__rdac3v_8bit.lef` and `LICENSE`). Both repositories are under the Apache License, Version 2.0; the copy of each is in its folder (`LICENSE`). Neither the layout view nor the README carries a copyright line.
- Unmodified. `experiments/S5g_periphery.py` reads only the outline (`SIZE`) from the first, `experiments/S5h_posthoc_dac_outline.py` the outline of the second. `MANIFEST.json` in each folder lists the source, the commit and the SHA-256 of every file.

### open_pdks magic technology file for sky130A (Apache License 2.0)

Folder: `third_party/sky130A_magic_tech_c9b68fa/`.

- Source: https://github.com/RTimothyEdwards/open_pdks, commit c9b68faba3e95462bb1da035cbb01de957f9cb5b (2020-12-30), file `sky130/magic/sky130.tech`. Copyright (c) 2020 R. Timothy Edwards. Licensed under the Apache License, Version 2.0; a copy of the license of the source repository is in the folder (`LICENSE`). The source repository has no NOTICE file at this commit.
- Modified: the conditional blocks of the source file are resolved for sky130A and the names TECHNAME and REVISION are substituted (`src/pcm_acam/sky130_layout/tech.py`); nothing else is changed. `MANIFEST.json` lists the source, the commit, the settings and the SHA-256 of the source and of the resolved file. The S4s layouts are checked and extracted with it (`experiments/S4s_layout.py`).

### IBM AIHWKit (MIT License)

`src/pcm_acam/pcm_model.py` transcribes into NumPy the formulas and constants of `PCMLikeNoiseModel` (`src/aihwkit/inference/noise/pcm.py`) and `SinglePairConductanceConverter` (`src/aihwkit/inference/converter/conductance.py`) of AIHWKit, https://github.com/IBM/aihwkit (master branch, read 2026-10-12). The same constants also appear in the PCM model sections of the plans `experiments/E0_1_config.json`, `experiments/E0_2_config.json` and `experiments/E4_config.json`, and in the independent re-implementations `experiments/E0_1_independent_recompute.py` and `experiments/E0_2_independent_recompute.py`. No AIHWKit code is included or imported.

```
MIT License

Copyright (c) 2026 IBM. All Rights Reserved.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Used but not included

- Datasets: iris, wine, breast cancer (Wisconsin, diagnostic) and digits are loaded at run time from the copies shipped with scikit-learn; the fifth dataset is generated by `sklearn.datasets.make_classification`. No data file is included, and the terms of each dataset apply.
- ngspice (https://ngspice.sourceforge.io/) and the Python packages in `requirements.txt` are installed separately.
- magic (http://opencircuitdesign.com/magic/, the runs of S4s used 8.3.105) and netgen (http://opencircuitdesign.com/netgen/, 1.5.133), the Ubuntu 24.04 packages `magic` and `netgen-lvs`, are installed separately; S4s runs them on its own layouts.
- The Python package klayout (https://www.klayout.de/, GPL-3.0-or-later; the runs of S4s used 0.30.14) is installed separately (`requirements.txt`); `src/pcm_acam/sky130_layout/derived.py` uses it to read and check the GDS that magic writes.
