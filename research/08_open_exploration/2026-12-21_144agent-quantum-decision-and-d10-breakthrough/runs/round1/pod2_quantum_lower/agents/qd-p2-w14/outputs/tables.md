# qd-p2-w14 factor-rank s / block-frame K sweep summary

## d = 7

| s | best Fo | best residual_metric | cross_product_fro_max | sum_residual | min_eig_beta | best run | runs | median Fo |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 1 | 0.16326773 | 2.958638e-03 | 2.958638e-03 | 3.05e-16 | -5.02e-17 | prior_warm:w11_r7_K4_warm | 10 | 0.163289 |
| 2 | 0.16326751 | 2.954061e-03 | 2.954061e-03 | 3.61e-16 | -5.31e-17 | continue_sminus1:continue_s1_noise0.001 | 12 | 0.163276 |
| 3 | 0.16326750 | 2.951356e-03 | 2.951356e-03 | 3.89e-16 | -3.36e-17 | continue_sminus1:continue_s2_noise0.001 | 12 | 0.163276 |
| 4 | 0.16326750 | 2.949540e-03 | 2.949540e-03 | 3.89e-16 | -5.83e-17 | continue_sminus1:continue_s3_noise0.001 | 12 | 0.163279 |
| 5 | 0.16326641 | 2.940040e-03 | 2.940040e-03 | 3.05e-16 | -2.83e-17 | m10_warm:m10_seed9155 | 12 | 0.163273 |
| 6 | 0.16326542 | 2.925777e-03 | 2.925777e-03 | 3.05e-16 | -2.79e-17 | continue_sminus1:continue_s5_noise0.001 | 12 | 0.163273 |
| 7 | 0.16326536 | 2.921885e-03 | 2.921885e-03 | 2.50e-16 | -5.07e-17 | continue_sminus1:continue_s6_noise0.001 | 12 | 0.163273 |

Relative to rank-one s=1 floor:
| s | best_Fo / s1_Fo | best_metric / s1_metric | lowers Fo? | lowers metric? |
|---:|---:|---:|---|---|
| 1 | 1.000000 | 1.000000 | False | False |
| 2 | 0.999999 | 0.998453 | True | True |
| 3 | 0.999999 | 0.997539 | True | True |
| 4 | 0.999999 | 0.996925 | True | True |
| 5 | 0.999992 | 0.993714 | True | True |
| 6 | 0.999986 | 0.988893 | True | True |
| 7 | 0.999985 | 0.987578 | True | True |

Best Fo per initialization family (each family uses the same schedule for every s):

| s | prior_warm | m10_warm | random | continue_sminus1 |
|---:|---:|---:|---:|---:|
| 1 | 0.163268 | 0.163271 | 0.330580 | - |
| 2 | 0.163268 | 0.163275 | 0.314201 | 0.163268 |
| 3 | 0.163268 | 0.163269 | 0.311197 | 0.163268 |
| 4 | 0.163268 | 0.163279 | 0.320661 | 0.163267 |
| 5 | 0.163268 | 0.163266 | 0.318292 | 0.163267 |
| 6 | 0.163268 | 0.163271 | 0.321524 | 0.163265 |
| 7 | 0.163268 | 0.163266 | 0.300941 | 0.163265 |

## d = 8

| s | best Fo | best residual_metric | cross_product_fro_max | sum_residual | min_eig_beta | best run | runs | median Fo |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 1 | 0.14063255 | 2.012069e-03 | 2.012069e-03 | 3.47e-16 | -4.35e-17 | prior_warm:w11_r8_K8_warm | 10 | 0.140658 |
| 2 | 0.14062841 | 1.996023e-03 | 1.996023e-03 | 3.19e-16 | -3.82e-17 | continue_sminus1:continue_s1_noise0.001 | 12 | 0.140654 |
| 3 | 0.14062766 | 1.985681e-03 | 1.985681e-03 | 4.44e-16 | -4.31e-17 | continue_sminus1:continue_s2_noise0.001 | 12 | 0.140645 |
| 4 | 0.14062693 | 1.980817e-03 | 1.980817e-03 | 3.33e-16 | -2.80e-17 | continue_sminus1:continue_s3_noise0.001 | 12 | 0.140639 |
| 5 | 0.14062652 | 1.977890e-03 | 1.977890e-03 | 3.61e-16 | -3.49e-17 | continue_sminus1:continue_s4_noise0.001 | 12 | 0.140654 |
| 6 | 0.14062622 | 1.975103e-03 | 1.975103e-03 | 3.33e-16 | -4.49e-17 | continue_sminus1:continue_s5_noise0.001 | 12 | 0.140649 |
| 7 | 0.14062588 | 1.971275e-03 | 1.971275e-03 | 3.75e-16 | -3.00e-17 | continue_sminus1:continue_s6_noise0.001 | 12 | 0.140638 |
| 8 | 0.14062546 | 1.967222e-03 | 1.967222e-03 | 3.05e-16 | -4.57e-17 | continue_sminus1:continue_s7_noise0.001 | 12 | 0.140650 |

Relative to rank-one s=1 floor:
| s | best_Fo / s1_Fo | best_metric / s1_metric | lowers Fo? | lowers metric? |
|---:|---:|---:|---|---|
| 1 | 1.000000 | 1.000000 | False | False |
| 2 | 0.999971 | 0.992025 | True | True |
| 3 | 0.999965 | 0.986885 | True | True |
| 4 | 0.999960 | 0.984468 | True | True |
| 5 | 0.999957 | 0.983013 | True | True |
| 6 | 0.999955 | 0.981628 | True | True |
| 7 | 0.999953 | 0.979725 | True | True |
| 8 | 0.999950 | 0.977711 | True | True |

Best Fo per initialization family (each family uses the same schedule for every s):

| s | prior_warm | m10_warm | random | continue_sminus1 |
|---:|---:|---:|---:|---:|
| 1 | 0.140633 | 0.140655 | 0.289040 | - |
| 2 | 0.140633 | 0.140652 | 0.292215 | 0.140628 |
| 3 | 0.140634 | 0.140628 | 0.271016 | 0.140628 |
| 4 | 0.140633 | 0.140629 | 0.291245 | 0.140627 |
| 5 | 0.140633 | 0.140633 | 0.251065 | 0.140627 |
| 6 | 0.140632 | 0.140636 | 0.232896 | 0.140626 |
| 7 | 0.140632 | 0.140627 | 0.287447 | 0.140626 |
| 8 | 0.140632 | 0.140638 | 0.246254 | 0.140625 |

