# w15 read-only probe of shared verifier torus checks

## Boundary fixtures via shared verify_torus: 31 checked, all_agree=True

## CLI fixtures via shared verify_torus: 12 checked, all_agree=True

## Method agreement: boundary 31 all_agree=True; fuzz 150 mismatch=0 (conflict=46, valid=104)

## Timing comparison (ms, min of repeats, process_time_ns)

| d | M | shared full verify_torus | shared Fraction pairwise | shared integer pairwise | w15 sweep | w15 grid |
|---:|---:|---:|---:|---:|---:|---:|
| 14 | 16 | 0.8540 | 0.3020 | 0.2580 | 0.6060 | 0.0950 |
| 14 | 32 | 2.2050 | 1.2600 | 0.5810 | 2.6500 | 1.3980 |
| 14 | 64 | 10.1240 | 6.1280 | 1.3030 | 4.0780 | 1.8240 |
| 14 | 128 | 35.7070 | 22.8530 | 2.5410 | 27.4920 | 6.6380 |
| 14 | 256 | 135.3070 | 146.3330 | 9.6470 | 54.4210 | 25.4220 |
| 14 | 512 | 604.7060 | 516.6460 | 17.5710 | 225.5650 | 58.6550 |
| 14 | 560 | 55.3400 | 635.2700 | 19.2040 | 246.7690 | 87.5260 |
| 14 | 1024 | 93.6130 | 2105.4650 | 50.9580 | 798.8320 | 301.2820 |
| 5 | 16 | 0.4720 | 0.2950 | 0.1360 | 0.2710 | 0.1990 |
| 5 | 32 | 1.7010 | 1.2740 | 0.2840 | 0.8310 | 0.6660 |
| 5 | 64 | 8.8320 | 5.0910 | 0.9790 | 7.8010 | 2.3320 |
| 5 | 128 | 26.4250 | 39.3860 | 1.2960 | 15.9240 | 7.7630 |
| 5 | 243 | 125.3620 | 123.0600 | 2.8600 | 41.4270 | 43.1910 |

## LCM denominator growth demo

```json
{
  "M": 12,
  "both_returned_conflict": true,
  "common_small_denom_integer_pairwise_ns": 46000,
  "d": 2,
  "fits_int64_condition": false,
  "heterogeneous_denoms_integer_pairwise_ns": 30000,
  "lcm_D_bit_length": 359
}
```

