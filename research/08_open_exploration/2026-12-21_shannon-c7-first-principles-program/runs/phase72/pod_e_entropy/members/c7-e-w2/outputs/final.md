# c7-e-w2 Phase72 n24 final summary

**Status:** FINAL. Baseline pinned n24 D22759 rank8 confirmed; deep multi-role search completed.

## Headline

- **No improvement below pinned n24 baseline R_phi = `1.1169961080014525`** (D = 22759). Best state across all workers remains the baseline; R_phi <= 0 not reached.
- Baseline exact: rank 8, pivots [0,1,2,3,5,9,18,19], hitting bad 0 / 5764800, D 22759, R_phi `1.1169961080013726`, R2 `0.6929631464545434`.
- Independent lib66 validation: PASS
- Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954. No global optimality, no all-n proof; EOH out of scope.

## Best K rows (canonical RREF)
```
[1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0]
[0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0, 0]
[0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
[0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 4, 6, 2]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 2, 0]
```

## Exact best metrics

- rank: `8`
- pivots: `[0, 1, 2, 3, 5, 9, 18, 19]`
- hit_bad: `0`
- D: `22759`
- R_phi: `1.1169961080013726`
- R2: `0.6929631464545434`
- R_J: `0.5174412455216766`
- R_full: `-0.3179634361563952`
- E_a: `8.130234981800392`
- target: `4.787591356837741`
- Z: `10.509473441956604`
- C_full: `0.011451575952486566`
- HminusL: `2.3522770829636093`
- active_cols (EC<1): `[0, 1, 2, 3, 4, 5, 6, 7, 8, 18, 19, 20]`

## Worker summary

| state | role | wall s | complete | best R_phi | best D | key counts |
|---|---:|---:|---|---:|---:|---|
| w0_state.json | 0 | 361.81 | True | 1.1169961080013726 | 22759 | proposals=1112, valid_evals=538, hitfail=554, chains=4, repairs_attempted=51 |
| w1_state.json | 1 | 360.49 | True | 1.1169961080013726 | 22759 | proposals=1368, valid_evals=465, hitfail=866, chains=5, repairs_attempted=97, repairs_ok=2 |
| w2_state.json | 2 | 359.77 | True | 1.1169961080013726 | 22759 | proposals=1376, valid_evals=545, hitfail=774, chains=5, repairs_attempted=63, repairs_ok=1 |
| w3_state.json | 3 | 362.16 | True | 1.1169961080013726 | 22759 | proposals=1596, valid_evals=522, hitfail=928, chains=6, repairs_attempted=75, repairs_ok=1 |
| w4_state.json | 4 | 360.97 | True | 1.1169961080013726 | 22759 | order_evals=4324 |
| w5_state.json | 5 | 362.58 | True | 1.1169961080013726 | 22759 | proposals=506, valid_evals=514, chains=8 |
| w6_state.json | 6 | 359.4 | True | 1.1169961080013726 | 22759 | proposals=1035, valid_evals=684, hitfail=351, single_entry=1035 |
| w7_state.json | 7 | 359.93 | True | 1.1169961080013726 | 22759 | valid_evals=116, hitfail=186, random_trials=262, random_hits=5, repairs_attempted=257 |

## Aggregated counts

```json
{
 "seed": 16209017628,
 "peer_recs_seen": 106205,
 "proposals": 6993,
 "cache_hits": 89,
 "accepted": 491,
 "valid_evals": 3384,
 "hitfail": 3659,
 "repairs_attempted": 543,
 "repair_steps": 5961,
 "repair_failed": 282,
 "rankfail": 156,
 "hitfail_cached": 22,
 "chains": 28,
 "repairs_ok": 4,
 "base_R_phi_recomputed": 1.1169961080013726,
 "order_evals": 4324,
 "order_accepted": 1394,
 "order_chains": 20,
 "single_entry": 1035,
 "timed_out": 1,
 "polls": 262,
 "random_trials": 262,
 "random_bad_evals": 262,
 "random_bad_sum": 242576,
 "repairs_failed": 257,
 "random_hits": 5
}
```

## Feasible move tags

```json
{
 "feasible_crossover": 212,
 "feasible_couple_multi": 60,
 "feasible_shear": 331,
 "feasible_swap": 150,
 "feasible_row_sparse_add": 283,
 "feasible_double": 228,
 "feasible_single": 309,
 "feasible_multi_shear": 117,
 "feasible_perm": 60,
 "feasible_multi": 123,
 "feasible_triple": 106,
 "feasible_couple_single": 148,
 "feasible_row_replace": 32,
 "order_prop_swap": 486,
 "order_prop_double_swap": 620,
 "order_prop_kshuffle": 601,
 "order_prop_insert": 606,
 "order_prop_reverse": 398,
 "order_prop_scramble": 190,
 "order_prop_block_move": 299,
 "coupling_single": 227,
 "coupling_multi": 100,
 "coupling_row_sparse": 74,
 "coupling_double": 105,
 "feasible_single_entry": 684,
 "feasible_wide_crossover": 9,
 "feasible_wide_multi_shear": 7,
 "feasible_wide_couple_single": 6,
 "wide_accepted": 25,
 "feasible_wide_multi": 5,
 "feasible_wide_triple": 8,
 "feasible_wide_single": 19,
 "feasible_wide_swap": 10,
 "feasible_wide_row_sparse_add": 11,
 "feasible_wide_shear": 22,
 "feasible_wide_couple_multi": 2,
 "feasible_wide_double": 10,
 "feasible_wide_perm": 2
}
```

## Independent validation

`checks`: `{"D_set_equal": true, "decimal_matches_fast_Rphi_1e-12": true, "fast_matches_lib66_R2_1e-11": true, "fast_matches_lib66_RJ_1e-11": true, "fast_matches_lib66_Rfull_1e-11": true, "fast_matches_lib66_Rphi_1e-11": true, "hitting_bad0_full_enum_fast": true, "hitting_bad0_lib66": true, "hitting_bad0_python_scalar_pivot": true, "rank8": true, "rref_canonical": true, "rref_equal_lib66": true, "weights_equal": true}`
- Decimal70 R_phi: `1.116996108001386189917092215440440510720954257263294736839726795025719`
- fast - lib66 R_phi: `2.042810365310288e-14`; fast - Decimal70: `1.354472090042691e-14`

