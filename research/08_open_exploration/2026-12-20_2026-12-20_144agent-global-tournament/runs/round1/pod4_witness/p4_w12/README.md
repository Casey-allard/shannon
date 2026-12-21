# p4_w12 — `d=8` Lift from `10 × 1109` and `3 × 3686` with Fiber Backfill

## Summary
- **Goal:** Start from `S_A = C_7^2(10) × C_7^6(1109) = 11,090` and `S_B = C_7(3) × C_7^7(3686) = 11,058` in `Z_7^8` (`7^8 = 5,764,801` vertices), measure exact greedy/LNS backfill slack, and try beating the certified Lean 4 bound `12,119` (`Pow8Lower.lean`) with verified zero conflicts.
- **Outcome:**
  - **Exact witness beating `12,119`:** Extracting the 7 distinct `d=5` fibers `[8, 359, 8, 8, 20, 347, 367]` directly from staged `witness_wa_c2_d7_from3686.txt` and lifting them onto a `Z_3`-symmetric `C_7^3(33)` base via exact HiGHS MILP produces **`witness_d8_12127.txt`** with **`12,127` unique vertices** (`12127^(1/8) = 3.2394342693`), **`+8` above `12,119`** (tying the historical Sprint 4 record `12,127` noted in `docs/archive/BREAKTHROUGHS.md`), **`0` conflicts** (both `cov`-grid and independent all-pairs `O(N^2)` check), and **`0` uncovered vertices** in `Z_7^8`.
  - **Not a Species 1 / Species 2 tournament candidate:** `is_candidate: false`, `gate_passed: false` (this is a finite `d=8` primal lower-bound witness lift, not an upper-bound functional or asymptotic `d=4..7` obstruction margin).

## Closest Obstruction-Map Buckets
- Closest buckets: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy) and **Bucket 19** (`2^d`-Cube Hole-Counting / Parity Defect).
- This submission is a finite-power primal lower-bound construction in `C_7^{⊠8}` (`α(C_7^{⊠8}) ≥ 12,127`), not an upper-bound engine. It does not use any auto-rejected family (no Lasserre/Terwilliger SDP, no `ℓ_2`/Hilbert norm, no Haemers rank, no degree-2 RLT/Shor LP, no scalar 3-tensor functor).

## What Is Proved / Exact (`computer-assisted (exact arithmetic)`)
1. **Base codes verified (0 conflicts, dominating `uncov = 0`):**
   - `I_1` (`d=1`, `M=3`): `exact1 = 5`, `exact2 = 2`, `max_cov = 2`, `swaps_1to2 = 0`, `swaps_2to3 = 0`.
   - `I_2` (`d=2`, `M=10`): `exact1 = 15`, `exact2 = 27`, `max_cov = 3`, `distinct_cov2_pairs = 18`, `swaps_1to2 = 0`, `swaps_2to3 = 0`.
   - `I_6` (`d=6`, `M=1,109`): `exact1 = 1,497`, `exact2 = 1,105`, `max_cov = 21`, `distinct_cov2_pairs = 968`, `swaps_1to2 = 0`, `swaps_2to3 = 0`.
   - `I_7` (`d=7`, `M=3,686`): `exact1 = 4,947`, `exact2 = 10,278`, `max_cov = 43`, `distinct_cov2_pairs = 6,529`, `swaps_1to2 = 0`, `swaps_2to3 = 0`.
2. **Exact local-swap rigidity of both literal product starts (`S_A = 11,090`, `S_B = 11,058`):**
   - Using `N[A × B] = N[A] × N[B]`, `cov_{A×B}(x,y) = cov_A(x) cov_B(y)`, and `P_{A×B}(a,b) = P_A(a) × P_B(b)`:
     - **0-swap (greedy backfill):** `uncov = 0` over all `5,764,801` vertices (`+0` added) for both `S_A` and `S_B`.
     - **1→2 swap:** `0` across all `11,090` (`S_A`) and `11,058` (`S_B`) vertices (every private neighborhood in `I_1, I_2, I_6, I_7` is a clique).
     - **2→3 swap:** `0` across all `C(11090, 2) = 61,488,505` pairs of `S_A` and `C(11058, 2) = 61,134,153` pairs of `S_B` (cross-pairs with `a_1 ≠ a_2, b_1 ≠ b_2` have `cov ≥ 4` on every common neighbor; same-row/col pairs reduce to `I_1, I_2, I_6, I_7`).
     - **L-shape 3→4 swap:** `0` for both `S_A` and `S_B`. Exact 4-bit cross-adjacency masks are `{0, 1, 2, 4, 5, 8, 10}` for all four factors (every mask has an all-zero column), so `a | transpose(b) ≠ 15` always.
     - **`2×2` rectangle 4→5 swap:** `0` for both `S_A` and `S_B`. Every shared pair of `I_1` (2) and `I_2` (18) satisfies `χ̄(U_A) ≤ 2`, while every shared pair of `I_6` (968) and `I_7` (6,529) satisfies `α(U_B) ≤ 2`, forcing `α(U_A × U_B) ≤ 2 · 2 = 4`.
   - **1–2 fiber-destroy oracle bound:** Removing 1 or 2 occupied fibers from `S_B` exposes `K_1`, `K_2`, or `P_4` times `C_7^7`, all perfect with `α ≤ 2 · α(C_7^7)`, so no backfill can exceed `S_B`. Same for 1–2 fibers of `S_A` via `χ̄(U_A) ≤ 2`.
3. **Verified `12,127` independent set (`witness_d8_12127.txt`):**
   - Extracted 7 distinct `d=5` fibers from the 21 nonempty `(x_5, x_6)` fibers of `I_7`: sizes `[8, 359, 8, 8, 20, 347, 367]`, with `sep[3, 4] = 1` (compatible `8 + 20 = 28`) and a `C_5` conflict graph on `{0, 1, 3, 4, 5}` plus universal conflict `6`.
   - `Z_3`-symmetric `C_7^3` (119 orbits) attains `sel33 = 33`.
   - Fixed-`sel33` `Z_3`-symmetric multi-label MILP solved to **proven global optimality** (`solver_status = 0`, `dual_bound = 12,127.0`, `mip_gap = 0.0`, `44.73s`):
     - `sel33` (33 cells): `359 × 24 + 347 × 6 + 367 × 3 = 11,799`
     - `emp` (310 cells): `8(0) × 12 + 8(3) × 14 + 20(4) × 6 = 328`
     - Total: **`12,127`** (`uncov_before_backfill = 0`, `backfill_added = 0`, `cov_grid_conflicts = 0`, `all_pairs_conflicts = 0`, `unique_vertices = 12,127`).

## What Is Only Numerical
- **Fiber-destroy + random greedy backfill:**
  - `S_A`: removing `1, 2, 3` fibers (`1109, 2218, 3327` pts) recovers `10670, 10265, 9785` (`free = 470596, 705894, 941192`; added `689, 1393, 2022`).
  - `S_B`: removing `[0], [2], [4], [0,2], [2,4]` recovers `9401, 9400, 9400, 7755, 7762`.
- **Slab-destroy (`x_c ∈ {c mod 7, (c+1) mod 7}`) + random greedy backfill:**
  - `S_A` best: `9,788` (`c=0`); worst: `9,414` (`c=6`).
  - `S_B` best: `9,771` (`c=6`); worst: `9,383` (`c=0`).
- **`cov`-owner local-cluster exact-MIS LNS:**
  - Strict: `S_A` `11090 → 11090` (`250` trials, `0` wins), `S_B` `11058 → 11058` (`250` trials, `0` wins).
  - Plateau (`Δ ≥ 0`): `S_A` `11090 → 11090` (`400` trials, `209` plateau moves, `0` wins), `S_B` `11058 → 11058` (`400` trials, `150` plateau moves, `0` wins).
- **7-fold cyclic shift lift of `I_7` (`{(t, y + t·s) : t ∈ Z_7, y ∈ A}`):**
  - Best `(x_5, x_6)` shift `(3, 2)`: `|A| = 1,475`, `7|A| = 10,325`, `uncov = 0`, final `10,325`.
  - `(1, 2)`: `|A| = 1,468`, `7|A| = 10,276`, `uncov = 42`, backfill `+42`, final `10,318`.
  - `(3, 4)`: `10,241`; `(3, 1)`: `10,234`.
- **Asymmetric 1-flip check on `12,127` (exploratory run prior to final script):**
  - Dropping `Z_3` symmetry on `emp` with fixed `sel33` labeling still returned `12,127` (`+0`); all 12 tested single-cell flips on `sel33` stayed `≤ 12,127`.

## What Was Killed
- **Direct greedy backfill and small-neighborhood swaps from literal `10 × 1109` or `3 × 3686`:** Killed by exact rigidity (`0` uncovered vertices and `0` swaps for 0-, 1-, 2-, L-shape-3-, and `2×2`-rectangle-4-swaps) plus the `1,029`/`1,061` deficit below `12,119`.
- **Pure 7-fold cyclic shift packing of `I_7` over `(x_5, x_6)`:** Max reached was `10,325` (`-1,794` below `12,119`).
- **Beating `12,127` with fixed `Z_3`-symmetric `sel33` + `I_7`'s 7-set `d=5` family:** Ruled out (`mip_gap = 0.0`, `dual_bound = 12,127.0`).

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w12/script.py
```
Runtime: `92.817s` (CPU only, pure `numpy` + `scipy`).
