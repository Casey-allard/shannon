# p4_w08 — d=7 Record Push (>3686) & Exact Local Rigidity Audit

## Result Summary
- **Best verified witness:** `M = 3,686`, `0` conflicts, `0` free vertices (`research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt`). No `M >= 3,687` witness was found.
- **Exact local rigidity certificates (computer-assisted, exact arithmetic via `script.py`):**
  - Coverage histogram: `min = 1`, `max = 43` (`cov == 0`: `0`, `cov == 1`: `4,947` = `3,686` code + `1,261` non-code, `cov == 2`: `10,278`, `cov == 3`: `19,721`).
  - `1-out/1-in` plateau moves: **`1,261`** (`1,214` Hamming-1 inside the same 5D `(x5, x6)` fiber, `42` Hamming-2, `5` Hamming-3).
  - `1-out/2-in` moves: **`0`** (exhaustive over all `3,686` code vertices).
  - `2-out/3-in` moves: **`0`** (exhaustive over all `C(3,686, 2) = 6,791,455` pairs; since every `F_1(u)` is a clique, any move must contain a `cov == 2` vertex, reducing to `6,529` active pairs).
  - `3-out/4-in` moves: **`0`** (exhaustive over all `C(3,686, 3) = 8,342,170,560` triples; since `α(F_1(u)) ≤ 1` and `α(F_1(u)∪F_1(v)∪F_2(u,v)) ≤ 2`, any move must have either `F_3(a,b,c) ≠ ∅` (`15,271` triples) or a `2`-path in the `F_2` graph with `F_3 = ∅` (`21,471` triples) — all `36,742` checked).

## Exact Structural Decomposition (`M = 3670 + 2r`)
Grouping by `(x_0,…,x_4)` yields 8 patterns `P0..P7` decomposing `from3686` as:
$$3686 = 359 \times 8 + 8 \times 10 + 367 \times 2 = 3670 + 2 \times 8.$$
- `SA = K[0] ∪ K[2] ∪ K[5] ∪ K[6]` (`367` points in `C_7^5`) has **`8`** `1-out/1-in` twin pairs (`K[5]-K[4]`, `K[6]-K[7]`).
- `SB = K[1] ∪ K[2] ∪ K[3]` (`367` points in `C_7^5`, `|SA ∩ SB| = 32`) has **`9`** `1-out/1-in` twin pairs (and reaches `10` after a single `1-out/1-in` move!). Both `SA` and `SB` share top Bohr mode magnitude `0.6649` (vs. `0.6810` for `W55555_M367`, which only has `1` twin pair).
- By exact backtracking enumeration of all `i_10(C_7^2) = 980` size-10 independent sets (`3` orbits under `D_{14}^2 ⋊ S_2`: `392, 196, 392`), `I10_1 = P5 ∪ P4 = P6 ∪ P7` is the **unique** (`1/980`) size-10 set satisfying `N(P1) ∩ N(P3) = ∅`.

## What Is Proved vs. Exact-Checked vs. Numerical vs. Killed
- **Proved / computer-assisted (exact arithmetic):**
  - `from3686` is maximal with `0` conflicts and `0` improving moves of order `1-out/2-in`, `2-out/3-in`, and `3-out/4-in`.
  - `I10_1` is uniquely (`1/980`) `N(P1)∩N(P3) = ∅` in `C_7^2`.
  - Exact HiGHS MILP LNS (`script.py`, all `status == 0` proven optimal) returns `gain = +0` on `ALL_K4_K7` (`rem=80, |U|=512`), `ALL_K4_K7_K3` (`rem=120, |U|=788`), `ALL_8_DEFECT_BALL1` (`rem=144, |U|=858`), and `20` defect-heavy `2D` slices (`rem=63..88`). Earlier standalone HiGHS checks also returned `gain = +0` on `11` small `(x5, x6)` slices (`rem=8..20`), `10` `P2` size-10 fibers, and the `3682` swapped base's `BAD3_BALL1` (`rem=152, |U|=1,649`).
  - Swapping `SA ↔ SB` to exploit `SB`'s `9` twin pairs (candidate `M = 3688`): exact HiGHS MILP over all `32^9` partitions of the 5 active vertices `A_act = {(0,0),(5,0),(2,1),(2,6),(6,3)}` using `{P1, P3, Q1, Q2}` proves `min_bad = 3.0` (`M = 3682` conflict-free) for fixed `SA_new`.
- **Numerical / heuristic only:**
  - Extended C LNS/SA run on `C_7^7` (`3,000` iters, `1,805` `1-out/1-in` moves, `1,200` ball/k-kick LNS iterations, `396` resets, `95.60s`): `best = 3,686`, `min_seen = 3,664`. (`script.py` runs a brisk `300`-iter reproducible check.)
  - `C_7^5` HiGHS LNS on `G_B` (`12` 1D slices, `12` 2-wide bands, `3` `L_inf≤2` balls around `bad_ys`) all stayed at `M_2 = 364`.
- **Killed / ruled out (specific constructions):**
  - Extending `from3686`'s fixed `SB` with any unused `1-out/1-in` pair of `SA`: `0` pairs exist.
  - Fixing `SA_new` against `SB`'s `9` twin pairs via arbitrary `I10_1` bipartition + `{P1,P3,Q1,Q2}`: killed at `min_bad = 3` (exact HiGHS).
  - Replacing `I10_1` with another size-10 independent set of `C_7^2` keeping `N(P1)∩N(P3)=∅`: killed by exact `980`-set classification (`I10_1` is unique).

## Next Promising Attack (Open)
The Twin-Pair reduction reduces `M = 3688` (or `3690` using `SB`'s `10`-pair neighbor!) to finding **any** `367`-set `S_2` in `C_7^5 \ (N_5(X_1) ∩ N_5(X_3))` (only `~6.5%` banned!). A fresh `C_7^5` solver generating diverse `M = 367` independent sets with `r ≥ 9` twin pairs and matching `S_2` via `D_{14}^5 ⋊ S_5` / Bohr-aligned SA is the cleanest route past `3,686`.

## Closed Bucket Check
Closest buckets: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy) and **Bucket 19** (`2^d`-Cube Hole-Counting). Neither is violated or claimed broken: this is a primal `d=7` finite witness search and exact rigidity certificate, using none of the 5 auto-rejected families.
