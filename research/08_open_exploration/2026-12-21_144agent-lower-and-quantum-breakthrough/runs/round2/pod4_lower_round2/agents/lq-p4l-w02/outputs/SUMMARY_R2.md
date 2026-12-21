# W02 Round-2 summary (R2-6 PGD/AP continuation and polish)

Polish runs collected: 5 ; witness_found_any=False ; candidate manifest created=False (no residual < 1e-12).

| tag | r | method | rho | iters | eta0/grow/max | init crossmax | best crossmax | best Fo | best sumres | min_eig_beta | rms_align | worst_align |
|---|---:|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| pilot_r5_w05_eta_big | 5 | pgd | input | 60 | 1/1.5/100 | 4.8617e-05 | **4.50226e-05** | 9.82109e-05 | 1.56e-16 | 1.403e-03 | 0.4905 | 0.4922 |
| pilot_r5_w05_cont | 5 | pgd | input | 20 | 0.05/1.2/2 | 4.8617e-05 | **4.84685e-05** | 0.0001007 | 2.18e-16 | 1.983e-05 | 0.4804 | 0.5297 |
| pilot_r3_pgd_eta_big | 3 | pgd | input | 80 | 1/1.5/100 | 0.000713995 | **0.000195445** | 0.000343427 | 3.17e-16 | 6.117e-04 | 0.4428 | 0.709 |
| pilot_random_smoke | 3 | pgd | uniform | 2 | 1/1.5/100 | 0.000747174 | **0.000629113** | 0.00101962 | 3.16e-16 | 3.141e-04 | 0.576 | 0.9535 |
| pilot_r3_pgd_cont | 3 | pgd | input | 20 | 0.05/1.2/2 | 0.000713995 | **0.000646651** | 0.00052245 | 2.67e-16 | 6.248e-04 | 0.3083 | 0.9205 |

## GNS extraction regenerated from Upper-W08 pseudo-moment (near-candidates, not codes)

| rank | raw min eig G | crossmax (PSD-clipped, trace-1) | sumres | min_eig_beta | rms_align | worst_align |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1.632e-06 | 2.291e-05 | 3.33e-16 | 3.530e-06 | 0.4735 | 0.4735 |
| 25 | -1.996e-06 | 1.673e-05 | 3.44e-16 | -6.980e-19 | 0.4418 | 0.4418 |
| 36 | -1.999e-06 | 8.601e-06 | 2.46e-16 | -6.414e-19 | 0.3769 | 0.3769 |

Best polish result: `pilot_r5_w05_eta_big` (r=5): crossmax 4.50226e-05 (from 4.8617e-05), Fo 9.82109e-05, sumres 1.56e-16, min_eig_beta 1.403e-03, rms_align 0.4905, worst_align 0.4922.

No result is < 1e-12; all are numerical near-candidates only.  Scale-invariant range alignment worsened slightly under raw-Fo polishing, documenting that raw cross residual can decrease by mass spreading / block redistribution without ranges becoming orthogonal.
