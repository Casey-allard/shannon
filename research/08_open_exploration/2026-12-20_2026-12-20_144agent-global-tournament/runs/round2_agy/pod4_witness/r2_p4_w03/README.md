# r2_p4_w03 — `d=7` Record Push `> 3686` (CPU-only C++20 Bit-Sliced Search)

## Outcome
- **Target:** Push the `d=7` independent-set record on $C_7^{\boxtimes 7}$ ($N = 7^7 = 823{,}543$) past `M = 3,686` to `M >= 3,687`.
- **Result:** **No `M >= 3,687` witness found** within the 2-minute CPU budget (`115.95 s` total wall time across 3 solver phases on 8 threads). Best verified witness remains `M = 3,686` (rate $3686^{1/7} \approx 3.2322720321$), saved at [witness_d7_best.txt](witness_d7_best.txt).
- **Candidate / Gate Status:** Not an upper-bound candidate (`is_candidate: false`, `gate_passed: false`). Lower-bound witness search only.
- **Hygiene:** Compiled C++ binary `solver` was **deleted** before finishing (`binary_deleted: true` in [output.json](output.json)); no `__pycache__` or temp witness files remain.

## Epistemic Separation

### Proved / Exact
- **Exact independent verification of `witness_d7_best.txt` (`M = 3,686`)** via [script.py](script.py) (Python 3.15, from scratch over all `823,543` vertices):
  - `unique_count = 3686`, `in_range_0_6 = true`, `conflicts = 0`, `free_vertices = 0` (maximal).
  - `tight1_total_outside_I = 1,261`, histogram per vertex in `I`: `{0: 2429, 1: 1253, 2: 4}` (max 2).
  - **Exact 1-for-2 exhaustion:** `has_1_for_2_upgrade = false` (no vertex in `I` admits a `1-for-2` improvement).
  - **Outside degree distribution (small degrees):** `deg=1: 1261`, `deg=2: 10278`, `deg=3: 19721`, `deg=4: 44575`, `max_deg = 43`.
- **Exact 2D `(5, 6)` fiber decomposition of the `M = 3,686` seed:**
  - `710` occupied 2D fibers on coordinates `(5, 6)`.
  - `S8 = {(0,4),(1,1),(1,6),(2,3),(3,5),(4,2),(5,4),(6,6)}`, `S2 = {(4,0),(6,1)}`, `S10 = S8 ∪ S2` (`10` points, independent in $C_7^{\boxtimes 2}$).
  - Pure fibers: `327` (`S8` only) + `315` (`S2` only) + `32` (`S10` union) = `674` fibers (`3,566` vertices).
  - Defect fibers: `36` fibers (`120` vertices), using `12` distinct `(5, 6)` coordinates overlapping `S10` only at `(4, 2)` (`21` total distinct `(5, 6)` coordinates across all `3,686` vertices).
  - Defect prefix connectivity in $\mathbb{Z}_7^5$: `L_inf <= 1` components `[29, 4, 3]`; `L_inf <= 2` component `[36]` (single connected bubble).
  - Top tight-1 `(5, 6)` coordinates: `(3,0): 323`, `(6,2): 323`, `(2,1): 287`, `(0,3): 286` (`1,219 / 1,261` = `96.7%`).
- **Exact Tomita-BnB hole certificates (local, NOT global $\alpha$ proofs):**
  - Phase v2: `17,299 / 19,805` holes (`avg_K = 23.8`, `avg_freed = 76.5`) proved $\alpha(H) \le K$ exactly.
  - Phase v3: `1,570 / 5,346` medium holes (`K = 15..55`) proved $\alpha(H) \le K$ exactly.

### Numerical (Negative Search Evidence Only — NOT a proof of $\alpha(C_7^{\boxtimes 7}) = 3686$)
Compiled with `clang++ -O3 -std=c++20 -pthread` (Apple clang 21.0.0, ARM64, 8 threads, CPU-only). Source: [solver.cpp](solver.cpp) (final v3 version).

| Phase | Time (s) | Seed | Config | Effort | Improvements | Final `M` |
|---|---:|---:|---|---|---:|---:|
| v1 (`LNS+SLS`) | `15.12` | `42` | 6 LNS (`MAX_BNB=256`) + 2 dynamic-penalty SLS | `42,969` LNS (`2,841.0/s`), `9,813` ties, `26,400` SLS steps | `0` | `3,686` |
| v2 (`Hole-1024`) | `45.67` | `1337` | 8 hole workers (`MAX_H=1024`, BnB + ILS) | `19,805` holes (`433.6/s`), `avg_K=23.8`, `avg_freed=76.5`, `30` oversized, `17,299` BnB-proved, `6,205` ties | `0` | `3,686` |
| v3 (`K-warm-2048`) | `55.16` | `2026` | 8 K-warmstarted ILS workers (`MAX_H=2048`, 1D-slice + defect-bubble + 5D-prefix + 7D balls) | `5,346` holes (`96.9/s`), `avg_K=101.3`, `max_K=377`, `avg_freed=753.1`, `258` oversized, `1,570` BnB-proved, `0` ties | `0` | `3,686` |

**Total wall time:** `115.95 s` (`<= 120 s`).

*Implementation note on v3:* Because `SubgraphMIS::solve` initialized `best_sz = K` with `best_sol = {0..K-1}` and only overwrote `best_sol` on strict improvement `sol_sz > best_sz`, v3 accepted `0` tied plateau replacements (`ties = 0`) and instead spent every hole strictly testing for `bsz >= K + 1` (while v1 and v2 did perform plateau walking with `9,813` and `6,205` accepted ties, respectively).

### Killed / Not Established
- Did **not** establish $\alpha(C_7^{\boxtimes 7}) = 3,686$.
- Did **not** test full-graph `M = 3,687` exact SAT/ILP or multi-minute SA from fresh non-`(S8, S2)` basins.

## Reproduce Verification
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
To recompile & run the C++ solver (remember to delete the binary afterward):
```bash
clang++ -O3 -std=c++20 -Wall -Wextra -pthread solver.cpp -o solver
./solver ../../../../../02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt witness_d7_best.txt 55 8 2026
rm -f solver
```
