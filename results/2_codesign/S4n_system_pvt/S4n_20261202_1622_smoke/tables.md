# S4n tables

checks: {'R0n': True, 'R1n': True, 'R2n': True, 'N5': True}

D1 MODEL_FAILS_AT_3_OF_8; D2 SELECTIONS_HOLD_IN_SYSTEM; D3 FOREST_DIFFERS_4_OF_8; D4 CLIPPING_CONSISTENT_WITH_MC

## Cell level (rms over the encoded levels, LSB)

| cell-node | point | type | model | system | model/system | boot95 |
|---|---|---|---|---|---|---|
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | L6T | 0.1488 | 0.1289 | 1.154 | 0.0793-0.1893 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | UINV | 0.1494 | 0.1589 | 0.940 | 0.0977-0.2204 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | L6T | 0.2047 | 0.1691 | 1.211 | 0.1035-0.2236 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | UINV | 0.2105 | 0.2114 | 0.996 | 0.0937-0.2846 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | L6T | 0.2080 | 0.1703 | 1.221 | 0.1071-0.2142 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | UINV | 0.2078 | 0.2024 | 1.026 | 0.1382-0.2621 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | L6T | 0.2071 | 0.1668 | 1.241 | 0.1000-0.2092 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | UINV | 0.2057 | 0.1962 | 1.048 | 0.1119-0.2505 |

## Limits

| cell-node | point | limit | e_sys/limit | e_model/limit | boot95/limit |
|---|---|---|---|---|---|
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | 0.3000 | 0.530 | 0.498 | 0.368-0.735 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | 0.3000 | 0.705 | 0.702 | 0.461-0.949 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | 0.2200 | 0.920 | 0.945 | 0.700-1.192 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | 0.2200 | 0.892 | 0.941 | 0.678-1.139 |

## Forest (unif, unclipped analog bounds)

| cell-node | point | type | weighted model | forest | ratio | clipped |
|---|---|---|---|---|---|---|
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | L6T | 0.1488 | 0.1203 | 1.237 | 0.0000 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | UINV | 0.1547 | 0.1669 | 0.926 | 0.0000 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | L6T | 0.1930 | 0.1519 | 1.270 | 0.0000 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | UINV | 0.2067 | 0.2100 | 0.984 | 0.0000 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | L6T | 0.1612 | 0.1269 | 1.270 | 0.0000 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | UINV | 0.1785 | 0.1793 | 0.996 | 0.0000 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | L6T | 0.1525 | 0.1190 | 1.282 | 0.0000 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | UINV | 0.1698 | 0.1675 | 1.014 | 0.0000 |

## Clipping against stored Monte Carlo

| cell | point | level | branch | stored | pool | model | p |
|---|---|---|---|---|---|---|---|
| D0.3|k24|INV_Sn8|2.0576/0.7348 | ff85_v198 | 15 | lower | 0.0175 (2000) | 0.0000 (20) | 0.0212 | 0.551 |
| D0.3|k24|INV_Sn8|2.0576/0.7348 | ff85_v198 | 15 | upper | 0.0484 (8000) | 0.0500 (20) | 0.0568 | 0.973 |

## Reported: PCM noise (all) and accuracy loss

| cell-node | point | all rms L6T | all rms UINV | P(|e|>1) L6T | P(|e|>1) UINV | loss unif pp | loss all pp |
|---|---|---|---|---|---|---|---|
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | tt27 | 1.3413 | 1.4280 | 0.4315 | 0.4805 | -0.926 | 0.185 |
| W14_M_dac_remap_D0.2_k2_INV_S_0.42x2 | sf85 | 1.3474 | 1.4327 | 0.4357 | 0.4727 | -0.926 | 1.296 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | tt27 | 1.3558 | 1.4398 | 0.4398 | 0.4753 | -0.926 | 1.296 |
| W15_U_dac_remap_D0.3_k24_INV_Sn8_2.0576x0.7348 | ff85_v198 | 1.3555 | 1.4349 | 0.4419 | 0.4727 | -0.926 | 1.296 |
