# lq-p1-w06 — Round-2 d=6 push (M=1120 → 1121..1198): corrected LNS / variance / tabu

**Final status: NEGATIVE — no verified d6 witness with M > 1120 was found.**
**Best verified object: the read-only Round-2 start witness `runs/round2/pod1_d6_push/START_d6_M1120.json` (M=1120, d=6, 0 conflicts, SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).**
No new `witness_d6_M*.json` exists in this directory. M=1120 does **not** beat the
certified baseline `Theta(C7) >= 3.2588407547461085`; that needs **M >= 1198**
(`1198^(1/6) = 3.258938285739`). Any M in 1121..1197 would only be a new
intermediate integer record; none was found.

All computations used exact integer arithmetic, from this directory with:

```
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

No packages installed, no `__pycache__`/`.pyc`, no binaries.

## 1. Index-safety self-test (no repeat of the Round-1 bug)

`r2_common.py` defines and tests the conventions: `flat(x)=x0*7^5+...+x5`,
`decode_flat` round-trip, `seed_flat[p]=flat(pts[p])` for seed-array index `p`,
`cov_mask[x]` bit `p` means seed point `p` covers `x`, `x_by_y[p]` = 729 flat
points covered by `p`. `mapping_selftest()` passes **all checks**
(`output_mapping_selftest.json`, `all_passed: true`), including:
500 random flat/decode round-trips; single-point `x_by_y` length 729,
uniqueness and equality with `p+{-1,0,1}^6`; Phi of one point = 1 on its
729-neighbourhood; conflicting pair gives Phi=2; independent pair Phi=1;
V_R for one point equals its 729-neighbourhood; known 7-point independent set
`(i, 2i mod 7, 0,0,0,0)` maps to expected flat indices and all Phi=1.

All LNS code converts a coverer bit `p` to the flat grid index via
`st["seed_flat"][p]` before any geometric/compatibility operation. The earlier
Round-1 r=1 false positive came from mixing these two index spaces and is not
repeated here.

## 2. START M=1120 exact verification and Phi_I analysis

- SHA-256 of START file: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`.
- Our two-method verifier (`verify_witness.py`): bitmask OK, direct cyclic
  coordinate OK, `verified_zero_conflict: true`.
- Shared Pod-6 verifier `checks/verify_lower_and_quantum.py --witness START...`:
  exit 0, `passed: 1`, `failed: 0`, status `verified`
  (`output_shared_verifier_START_M1120.json/.txt`).
- Phi_I(x) = (1_I * K_1^{tensor 6})(x) over all 117649 points, built directly:
  - `min = 1`, `max = 19`, mean `6.939965491...`,
    population variance `5.787664802`, `sum_z Phi^2 = 6347256`.
  - Histogram (`Phi:count`):
    `1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
    9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32, 18:9, 19:2`.
  - **Insertable points Phi=0: 0** (M=1120 is saturated).
  - Phi=1: 1358 = 1120 seed + **238 non-seed tight points**.
  - T_p size histogram over all 1120 coverers: `0:886, 1:230, 2:4`
    (234 coverers with nonempty tight set, max |T_p|=2). No 1-for-2 exchange
    exists (confirmed exactly by r=1 LNS below).
- Scripts: `r2_start_analysis.py`, `r2_common.py`, `verify_witness.py`;
  outputs: `output_start_analysis.json/.txt`, `output_mapping_selftest.json`,
  `output_shared_verifier_START_M1120.json/.txt`.

## 3. Single-coverer/hyperedge destroy LNS, r=1..10, exact MIS — zero gain

For each non-seed x with Phi(x)=r, `R=C(x)` (coverer set), exact replacement
universe `V_R = {z : C(z) subseteq R}` (submask lookup in `by_mask`), exact
maximum independent set by bitset maximum-clique branch-and-bound in the
compatibility graph. `r2_lns_phase1.py 10`:

| r | unique masks tested | max abs(V_R) | best gain |
|---:|---:|---:|---:|
| 1 | 234 | 3 | 0 |
| 2 | 1364 | 7 | 0 |
| 3 | 4176 | 12 | 0 |
| 4 | 9442 | 16 | 0 |
| 5 | 14531 | 24 | 0 |
| 6 | 18343 | 29 | 0 |
| 7 | 19288 | 33 | 0 |
| 8 | 16353 | 39 | 0 |
| 9 | 12040 | 44 | 0 |
| 10 | 7791 | 47 | 0 |

Total 107,562 single-hyperedge destroy windows; no r in 1..10 yields a clique
of size >= r+1. Outputs: `output_lns_phase1_r1to10.json/.txt`.

## 4. Generalized exact LNS from M=1120 — zero gain

`r2_lns_general.py` samples removals R from cyclic L1/L_inf balls around random
or low-Phi centers, nearest-neighbour seed clusters, coordinate boxes
(half-widths 0..2), and unions of low-Phi coverer hyperedges, with r up to 45,
and solves MIS on V_R exactly. Three independent RNG seeds × 8000 trials:

| RNG seed | tested_R | nonzero extras | max abs(V_R) | max gain | final M |
|---:|---:|---:|---:|---:|---:|
| 72001 | 6166 | 5929 | 344 | 0 | 1120 |
| 72002 | 6131 | 5898 | 317 | 0 | 1120 |
| 72003 | 6176 | 5992 | 314 | 0 | 1120 |

Total 18,473 windows tested, all gain 0. Outputs:
`output_r2_lns_general_7200{1,2,3}.json/.txt`.

## 5. Variance-guided relocation / void insertion — zero gain

`r2_variance.py`: Metropolis on `E = sum_z Phi_I(z)^2` (equivalently
`Var(Phi_I)` at fixed M), exact single relocations `p -> z` with z a tight
point uniquely covered by p, and pair relocations `{p,q} -> {x,y}` with
x,y in `V_{p,q}`; after every accepted move the full grid is checked exactly
for Phi=0 and any insertable point would be inserted, saved and verified.

| run | trials | T0 → T1 | E_start | E_final | best_E | Var_start | Var_final | min Phi final | void events |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 7101 | 30000 | 3000 → 0.05 | 6347256 | 6299038 | 6295732 | 5.787665 | 5.377819 | 1 | 0 |
| 7102 | 30000 | 1000 → 0.05 | 6347256 | 6290394 | 6290394 | 5.787665 | 5.304346 | 1 | 0 |
| 7103 | 30000 | 8000 → 0.2 | 6347256 | 6297202 | 6290318 | 5.787665 | 5.362213 | 1 | 0 |
| 7104 | 30000 | 500 → 0.01 | 6347256 | 6299104 | 6298826 | 5.787665 | 5.378380 | 1 | 0 |

120,000 Metropolis trials; accepted moves e.g. run 7101: 1211 single + 902
pair; 7102: 912 + 598; 7103: 1702 + 1235; 7104: 570 + 340. No Phi=0 event
(`events: []`), min Phi stayed 1. Outputs:
`output_r2_variance_{7101..7104}.json/.txt`.

## 6. Plateau / tabu relocation walk — zero gain

`r2_tabu.py`: tabu search over size-preserving single/pair relocations,
choosing the best admissible candidate by delta E in a batch, tabu tenure on
removed points, with immediate aspiration if a candidate would create Phi=0;
whole-grid zero check after every applied move. Four runs × 2000 iterations
plus a 300-iteration smoke run:

| run | batch | tenure | iterations | M_final | E_final | best_E | accepted (single+pair) | min Phi | void events |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 73101 | 16 | 8 | 2000 | 1120 | 6298046 | 6296608 | 1958 (1190+768) | 1 | 0 |
| 73102 | 24 | 12 | 2000 | 1120 | 6294906 | 6291098 | 1995 (1208+787) | 1 | 0 |
| 73103 | 12 | 16 | 2000 | 1120 | 6304812 | 6301330 | 1847 (1098+749) | 1 | 0 |
| 73104 | 20 | 6 | 2000 | 1120 | 6294300 | 6293788 | 1978 (1171+807) | 1 | 0 |
| 73099 smoke | 16 | 8 | 300 | 1120 | 6306318 | 6313568 | 197 (see json) | 1 | 0 |

No Phi=0 event. Outputs: `output_r2_tabu_{73099,73101,73102,73103,73104}.json`,
`output_r2_tabu_{73101..73104}.txt`, `output_r2_tabu_smoke.txt`.

## 7. What was NOT completed (stop order)

A larger structured destroy-window probe (axis slices/slabs, 2-axis boxes,
larger L1/L_inf balls with MILP fallback) was prepared but **not executed**
before the Round-2 wrap-up stop order; its script was removed and its results
are untested. No claim is made about R sizes > 45 other than the single
hyperedge-removal cases r=1..10 above.

## 8. Files

Runnable scripts:
- `r2_common.py` (index conventions, build, mapping selftest)
- `verify_witness.py` (independent two-method exact 0-conflict verifier)
- `r2_witness_io.py` (WITNESS_FORMAT writer, .sha256 sidecar, verifier driver)
- `r2_start_analysis.py`
- `r2_lns_phase1.py`
- `r2_lns_general.py`
- `r2_variance.py`
- `r2_tabu.py`

Captured outputs:
- `output_mapping_selftest.json`
- `output_start_analysis.json`, `output_start_analysis.txt`
- `output_shared_verifier_START_M1120.json`, `output_shared_verifier_START_M1120.txt`
- `output_lns_phase1_r1to10.json`, `output_lns_phase1_r1to10.txt`
- `output_r2_lns_general_72001.json/.txt`, `72002.json/.txt`, `72003.json/.txt`
- `output_r2_variance_7101.json/.txt`, `7102.json/.txt`, `7103.json/.txt`, `7104.json/.txt`
- `output_r2_tabu_73099.json`, `output_r2_tabu_73101..73104.json/.txt`,
  `output_r2_tabu_smoke.txt`
- `README.md`, `submission.json`

No witness/SHA-256 for M>1120 exists because no such witness was verified.

## 9. Falsifier

Re-run `r2_start_analysis.py` and check min=1, insertable=0, histogram as above;
re-run `r2_lns_phase1.py 10` and check `by_r[*].best_gain == 0`;
`r2_lns_general.py 200 72001` for max_gain 0; `r2_variance.py 1500 7101`
and `r2_tabu.py 300 73099` for `events == []` and min Phi 1. Any explicit
0-conflict Z_7^6 list of 1121+ points, or any Phi=0 event in these walks,
refutes the negative claim; none was found.

## 10. Blockers

The M=1120 start is saturated (min Phi=1) and all tested exact destroy windows
(r=1..10 hyperedges, 18,473 generalized windows) and 120,000 variance + 8,300
tabu relocation iterations found no insertable point and no gain. Best
verified M remains **1120** (the START witness only); no new intermediate
record, nothing beating the certified baseline (needs M>=1198).
