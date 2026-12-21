# `r2_p4_w07` — `d=8` Record Push `>12,143` (Compiled C++ Fiber Backfill)

**Pod:** `pod4_witness`  
**Target:** Push $\alpha(C_7^{\boxtimes 8}) \ge 12{,}144$ on $\mathbb{Z}_7^8$ (`5,764,801` vertices) using CPU-only `clang++ -O3` local-release/tabu/backfill seeded from `33×367 = 12,111`, `3×3686 + backfill`, `12,119`, and `12,143`.  
**Outcome:** **No `d=8` witness `M >= 12,144` found.** Best verified `d=8` size remains `M = 12,143` (rate `3.2399682127669966`). All compiled binaries were deleted before finishing.

---

## 1. Exact / Independently Verified Results (`script.py` → `output.json`)

Verified standalone via Python 3.15 big-int coordinate bitmasks (`0` duplicates, `0` out-of-range, `0` conflicts):

- **Staged records:**
  - `d8_WIT_STRIKE3_12111_coords.txt`: `M = 12,111` (`0` conflicts, `pass: true`).
  - `d8_venn_12119.txt`: `M = 12,119` (`0` conflicts, `pass: true`).
  - `d8_stage21_12143.txt`: `M = 12,143` (`0` conflicts, `pass: true`).
  - `seed_d7_3686.txt`: `M = 3,686` (`0` conflicts, `pass: true`).
- **Exhaustive `1-to-2` and `2-to-3` local-rigidity scans (`d8_solver.cpp scan`):**
  - `12,111`: `free0 = 0`, `sum_f1 = 14,134` (`max = 6`), **`improve_1_2 = 0`**, **`improve_2_3 = 0`** across **5,228,235** `L_∞ ≤ 2` pairs (`16.40s`).
  - `12,119`: `free0 = 0`, `sum_f1 = 14,098` (`max = 6`), **`improve_1_2 = 0`**, **`improve_2_3 = 0`** across **5,248,249** `L_∞ ≤ 2` pairs (`18.31s`).
  - `12,143`: `free0 = 0`, `sum_f1 = 14,337` (`max = 4`), **`improve_1_2 = 0`**, **`improve_2_3 = 0`** across **5,235,741** `L_∞ ≤ 2` pairs (`19.19s`).
  - `3×3686 + backfill` (`4` shift configs on slices `{0,2,4}` and `{0,2,5}`): `raw = 11,058`, `skipped = 0`, **`bf_added = 0`** (maximal `I_7` dominates all 7 slices).
- **Exact catalyst decomposition of `d8_stage21_12143`:**
  - `67` occupied `C_7^3` fibers using `F0(26), F1(341), F2(359), F3(8), F4(8), F5(367) = F2 ∪ F4`, forming an exact `70`-vertex independent set in $\overline{C_5} \boxtimes C_7^{\boxtimes 3}$ (`init_cat_12143.txt`, `cnt = [5,5,22,28,10]`, `M = 33·367 + 4·8 = 12,143`, `0` free addable vertices in both $\overline{C_5}\boxtimes C_7^{\boxtimes 3}$ and `Z_7^5`).
  - `F2(359) == d7_G1`, `F3(8) == d7_G0`, `F4(8) == d7_G3` identically; `F3 ∪ F4` splits into **5 independent bipartite swap components** of sizes `(2,2), (2,2), (2,2), (1,1), (1,1)` (`hk_fibers_15.txt` adds `G4(20), G5(347)`).
  - Even in this 15-node decomposed fiber graph, `12,143` (`|S| = 198`) has **`0` free addable vertices**.
- **Verified new $\overline{C_5} \boxtimes C_7^{\boxtimes 3}$ catalysts (`c5_c73_opt2.cpp`, `0` conflicts):**
  - `cat2_uniform.txt`: **`|S| = 73`**, `cnt = [15,14,15,15,14]` (exact lower bound $\alpha(\overline{C_5} \boxtimes C_7^{\boxtimes 3}) \ge 73$).
  - `cat2_sym_b8.txt`: **`|S| = 72`**, `cnt = [16,11,12,17,16]`, weighted value **`12,159`** under weights `[359, 8, 8, 359, 8]`.

---

## 2. Numerical Search Runs (Negative for `M >= 12,144`)

- `d8_solver.cpp` v1 (`from_seeds`, 8 cores, 45s): `best_M = 12,119`, `23,204` accepted plateau moves, `0` improves (`33×367` held at `12,111`, `3×3686` held at `11,058`).
- `d8_solver.cpp` v1 (`push_12143`, 8 cores, 60s): `best_M = 12,143`, `17,299` accepted plateau moves, `0` improves.
- `d8_solver_v2.cpp` (BFS-connected `L_∞ ≤ 2` cluster release + `3×3686` 10%/25% drop-and-backfill, 8 cores, 55s): `113,552` steps, `37,739` accepted moves, `220` improves (all recovering dropped `3×3686`: `11,032→11,056`, `10,775→11,015`), **`best_M = 12,143`**.
- `z75_c5_opt.cpp` (`C_5`-compatible 5-tuple in `Z_7^5` for `n = [5,5,22,28,10]`): `176,830` steps from `12,143` stayed at `12,143`; scratch reached `9,489`.
- `hk_c73_opt.cpp` (15-node decomposed graph from scratch): reached `12,112` (`|S| = 181`). `hk_c73_seed.cpp` (seeded from `12,143`, 8 cores, 30s): stayed at `12,143`.
- `z75_pair_opt.cpp` (exact `Z_7^5` MWIS for `16|F_0| + 11|F_1|` against fixed `F_2=F3_8, F_3=F2_359, F_4=F4_8` on `cat2_sym_b8.txt`): best found `pair = 5,728` (`|F_0|=358, |F_1|=0`, implied `M = 12,055`), below target `5,817` (`M = 12,144`) / `5,832` (`M = 12,159`).

---

## 3. Verification Command & Cleanup

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
```

All compiled C++ binaries and temporary copies (`best_d8_live.txt`, `best_d8_v2.txt`) were deleted before completion. No upper-bound claim is made (`is_candidate: false`, `gate_passed: false`).
