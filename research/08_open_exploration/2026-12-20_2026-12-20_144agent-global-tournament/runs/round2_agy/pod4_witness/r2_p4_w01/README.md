# `r2_p4_w01` — `d=7` Record Push (`M ≥ 3,687` Attempt from `M = 3,686`)

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` *(exact verification, exact `k`-out/`(k+1)`-in audit, and exact `5×2` decomposition of `witness_wa_c2_d7_from3686.txt`; heuristic SA/LNS/slice-release/fiber-surgery searches are `numerical`)*  
**Candidate / Gate v8:** `is_candidate: false`, `gate_passed: false` (lower-bound witness search only; no asymptotic upper bound on `Θ(C_7)`).  
**Best verified witness:** `M = 3,686` (`rate = 3.2322720320894334`), saved verbatim as [witness_verified_d7_M3686.txt](witness_verified_d7_M3686.txt) (`sha256: 0ddd040020823bfed668df65e06ad252b8c26483b5daf7f0426f37476ce0ad0d`). **No `M ≥ 3,687` witness was found.**

---

## 1. Exact / Computer-Assisted Facts Verified

Reproduced standalone by [script.py](script.py) (zero external C++ needed) under Python 3.15 `-B -W error`:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w01/script.py
```

- **Dual exact zero-conflict verification (`M = 3,686` in `C_7^{⊠7}`):**
  - Method A (`bigint_coordinate_bitmask`): `conflicts = 0`, `pass = true`.
  - Method B (`numpy_all_pairs_lee`): `pairs_checked = 6,791,455`, `bad_pairs = 0`, `pass = true`.
- **Exact local-rigidity audit ([lns_d7.cpp](lns_d7.cpp), `0.095s`, cross-checked for `1-out/2-in` in Python):**
  - `free (hit=0) = 0` (maximal in `Z_7^7`).
  - `hit1_nonI = 1,261`, `hit2 = 10,278`, `hit3 = 19,721`.
  - `1-out/2-in = 0` (exhaustive across all `3,686` vertices; confirmed in `script.py`).
  - `2-out/3-in = 0` (exhaustive across all `6,791,455` pairs; `6,529` pairs with non-empty `F_2`, all `6,529` have `|cand| ≥ 3`, 0 yield a 3-IS; empty-`F_2` pairs proved impossible since `1-out/2-in = 0`).
  - `active 3-out/4-in = 0` across `36,742` active triples (all triples with non-empty `F_3` or `F_2`-adjacency 2-paths).
- **Exact `5×2` fiber decomposition (`W_367 × (S_10 / T_10)` surgery):**
  Grouping all `3,686` points by `(x_0,…,x_4)` yields `710` distinct 5-tuples and exactly `8` `(x_5, x_6)` occupancy patterns:
  - `P0`: `327 × 8` (`S_8' ∪ {(4,2)}`) = `2,616`
  - `P1`: `315 × 2` (`S_2 = {(4,0),(6,1)}`) = `630`
  - `P2`: `32 × 10` (`S_8' ∪ {(4,2)} ∪ S_2`) = `320`
  - `P3`: `20 × 2` (`S_3 = {(3,0),(6,2)}`) = `40`
  - `P4`: `5 × 3` (`B = {(2,1),(2,6),(6,3)}`) = `15`
  - `P5`: `5 × 7` (`A ∪ C ∪ {(4,2)}`) = `35`
  - `P6`: `3 × 8` (`A ∪ B ∪ {(4,2)}`) = `24`
  - `P7`: `3 × 2` (`C = {(0,0),(5,0)}`) = `6`
  - Here `S_8' = {(0,4),(1,1),(1,6),(2,3),(3,5),(5,4),(6,6)}`, `A = {(0,5),(1,3),(3,4),(5,5)}`, and `A ∪ B ∪ C ∪ {(4,2)}` is a second 10-independent set `T_10` in `C_7^2`.
  - `W_0 = P0 ∪ P2 ∪ P5 ∪ P6` (`|W_0| = 367`, `|F_1(W_0)| = 8`, `0` new `u` from pure `2-out/2-in` pairs) and `W_1 = P1 ∪ P2 ∪ P3` (`|W_1| = 367`, `|F_1(W_1)| = 9`, `0` new `u` from pure `2-out/2-in` pairs), with `|W_0 ∩ W_1| = 32` (`W_1` is not a translation of `W_0`).
  - `P5↔P4` (`5` pairs) and `P6↔P7` (`3` pairs) are exact `5D` perfect matchings; all `8` pairs have `l_1` Lee distance `2` and `|N[u] ∩ N[u']| = 108`.
  - Exact forbidden sets: `|ban1| = |N[P5 ∪ P7]| = 1,846`, `|ban3| = |N[P4 ∪ P6]| = 1,794`, `|ban1 ∩ ban3| = 956` (`5.69%` of `16,807`), `|W_1 ∩ (ban1 ∩ ban3)| = 0`.
  - Exact constructive size formula: `M = 8|W_0| + 2|W_1| + 2(k − miss) = 3,670 + 2(8 − 0) = 3,686`.

---

## 2. Numerical Search Campaign (No `M ≥ 3,687` Found)

All C++17 source files are retained for reproducibility; **all compiled binaries were deleted before finishing.**

| Engine | Threads / Wall | Work Executed | Best Result |
|---|---:|---|---|
| [lns_d7.cpp](lns_d7.cpp) | 8 / 60s | `soft_sa`: `1,130,245` steps; `bnb_lns`: `26,828` plateau swaps + `838` exact bitmask B&B trials; `plateau_2out`: `31,523` swaps + `694` exhaustive `2-out/3-in` audits (`4.71B` pairs) | `M = 3,686` (`soft_sa` `min_C = 1` at `3,687`) |
| [lns_d7_v2.cpp](lns_d7_v2.cpp) | 8 / 60s | Incremental pool DLS/SA with dynamic vertex penalties + 1D-slice / local-ball / random-kick restarts: `4,595,899` steps, `36` restarts | `M = 3,686` (`8/8` threads hit `min_C = 1`, `944,311` `c1_hits`) |
| [slice_release_d7.cpp](slice_release_d7.cpp) | 8 / 65s | All `49` 1D slice releases (`ax=0..6, val=0..6`) using induced-subgraph `H` soft-conflict SA targeting `|R|+1` | `47/49` hit `min_C = 1`, `2/49` (`ax=5,val=2`; `ax=6,val=6`) hit `min_C = 2`, `0/49` hit `C = 0` |
| [fiber_surgery_d7.cpp](fiber_surgery_d7.cpp) / [v2](fiber_surgery_v2.cpp) / [v3](fiber_surgery_v3.cpp) / [v4](fiber_surgery_v4.cpp) | 8 / ~250s | `W_367 × (S_10 / T_10)` lifts in `C_7^5`: reached `max_k = 10` (`pot M = 3,690`); swept up to `720 × 16,807 = 12,101,040` exact shifted/automorphism `W_1` candidates per top `W_0` | `v2`: `min_miss = 1` at `k = 9` (`M = 3,686`); `v3`: `min_miss = 2` at `k = 10` (`M = 3,686`); `v4`: `ban_sz = 1,240`, `best_miss = 6` |
| [coupled_w0_w1.cpp](coupled_w0_w1.cpp) | 8 / 72s | Coupled `(W_0, W_1)` plateau SA in `C_7^5` maximizing `k − miss`: `1,588,168` steps across `203` restarts | `max_k = 10`, `best(k − miss) = 7` (`M = 3,684`) |

---

## 3. Proved / Exact vs. Numerical vs. Killed

- **Proved / Exact (finite):** `M = 3,686` seed is valid, maximal (`free = 0`), `1-out/2-in = 0`, `2-out/3-in = 0`, `active 3-out/4-in = 0`, and decomposes exactly as `W_0 × S_8 + W_1 × (S_2/S_3)` with `8` `diff_l1 = 2` swap pairs lifting `3,670 → 3,686`.
- **Numerical (inconclusive, not a proof of optimality):** No `M ≥ 3,687` witness was found by the SA/LNS/slice-release/fiber-surgery runs above. A larger witness in `C_7^{⊠7}` (including `M ≥ 3,688` via `k ≥ 10, miss ≤ 1` in the `5×2` lift) is **not ruled out**.
- **Killed:** None (no upper-bound claim proposed; closest obstruction buckets are `1, 9, 18, 19`, empirical lower-bound witness structure only).

## 4. Files

- `script.py`, `output.json`, `witness_verified_d7_M3686.txt`, `README.md`, `submission.json`
- C++ sources (binaries deleted): `lns_d7.cpp`, `lns_d7_v2.cpp`, `slice_release_d7.cpp`, `fiber_surgery_d7.cpp`, `fiber_surgery_v2.cpp`, `fiber_surgery_v3.cpp`, `fiber_surgery_v4.cpp`, `coupled_w0_w1.cpp`
