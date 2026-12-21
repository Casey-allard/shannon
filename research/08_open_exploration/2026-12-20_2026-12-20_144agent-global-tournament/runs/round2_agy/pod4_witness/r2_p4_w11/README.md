# `r2_p4_w11` — `d=7, M=3686` Fourier-Flattening 1-Swap / 2-Swap SA & Fiber-Rigidity Push

**Pod:** `pod4_witness`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — lower-bound witness / structural flatness study, not an upper-bound candidate)  
**Starting point (read-only):** `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt` (`M=3686`, `d=7`, `N=7^7=823,543`, 0 conflicts)

---

## Key Results (All `M=3686`, `0` conflicts, independently verified in Python 3.15)

Canonical shell definition matches `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E2:
`b(χ) = #{j : χ_j ∈ {3, 4}}`, `L4 = Σ_{χ≠0} |x̂(χ)/M|⁴`.

| Witness | `max\|x̂\|/M` | `max_chi` | `max_(χ5,0,0)` | `max_(0⁵,χ2)` | `L4` | `h25 (rk)` | `h35 (rk)` | `h40 (rk)` | `h45 (rk)` | `h50 (rk)` | `x56` cells | `d5` proj |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `baseline_3686` | `0.692482` | `(0,0,0,0,0,1,3)` | `0.532654` | `0.692482` | `7.349088` | `70 (7)` | `56 (7)` | `28 (7)` | `26 (7)` | `14 (7)` | `21/49` | `710` |
| `feas_balanced_45s` | `0.526561` | `(1,6,6,0,4,0,0)` | `0.526561` | `0.388445` | `2.893291` | `54 (7)` | `44 (7)` | `20 (5)` | `20 (5)` | `10 (5)` | `46/49` | `712` |
| `feas_b1_cont` | `0.526740` | `(1,1,0,3,1,0,0)` | `0.526740` | `0.385518` | `2.821032` | `54 (7)` | `42 (6)` | `20 (5)` | `20 (5)` | `10 (5)` | `48/49` | `712` |
| `feas_max_cont` ★ | `0.526557` | `(1,1,0,3,1,0,0)` | `0.526557` | `0.384978` | `2.818329` | `56 (7)` | `42 (6)` | `20 (5)` | `20 (5)` | `10 (5)` | `47/49` | `712` |
| `fiber42_shiftA_50055` | `0.692482` | `(0,0,0,0,0,1,3)` | `0.448633` | `0.692482` | `5.638532` | `68 (7)` | `28 (7)` | `28 (7)` | `6 (2)` | `4 (2)` | `21/49` | `1070` |
| `fiber42_rotated_neg_revA` | `0.692482` | `(0,0,0,0,0,1,3)` | `0.459481` | `0.692482` | `5.138057` | `68 (7)` | `28 (7)` | `28 (7)` | `16 (7)` | `4 (2)` | `21/49` | `1059` |
| **`fiber42_shiftA_sa4` ★** | **`0.461348`** | `(0,0,0,0,0,3,6)` | `0.450947` | `0.461348` | **`2.154206`** | **`54 (7)`** | **`24 (7)`** | `24 (7)` | **`6 (3)`** | **`0 (0)`** | `40/49` | `1073` |
| `fiber42_rotated_sa2` ★ | `0.505094` | `(0,0,0,0,0,3,6)` | `0.460411` | `0.505094` | `2.382878` | `56 (7)` | `26 (7)` | `22 (7)` | `14 (7)` | `4 (2)` | `46/49` | `1060` |

`★` = double-verified with explicit `2,186`-offset `np.roll` conflict check (`directed_conflicts_direct_2186 == 0`) in addition to separable `3^7` convolution (`directed_conflicts_conv == 0`). Full metrics (including `b0..b7` shares, `h15..h50`, slab maxima, exact additive energy, and Parseval residuals `<= 1.6e-16`) are in `output.json`.

---

## Classification of Findings

### Exact / Computer-Assisted Structural Facts (on staged `M=3686`)
- **Zero-conflict preservation:** All 14 saved witnesses satisfy `M=3686`, coords in `{0..6}`, unique rows, and `0` conflicts under exact separable `3^7` box convolution (and explicit `2,186`-shift `np.roll` on `feas_max_cont`, `fiber42_shiftA_sa4`, `fiber42_rotated_sa2`).
- **Exact `(x5, x6)` fiber decomposition of baseline `M=3686`:**
  - `21` occupied cells in `Z_7^2`: `1` isolated `367`-fiber `A` at `(4,2)`; `7` fibers of size `359` (`A \ M_8`, all missing the **identical** 8-point set `M_8`); `2` fibers of size `347` (`(4,0)` and `(6,1)`, each `B \ M_20` with `|A ∩ B| = 32`); `9` small fibers of size `8`; `2` small fibers of size `20` (`(3,0), (6,2)` completing `B`).
- **Exact single-fiber rigidity scan (`d=5` cross-correlation FFT):** Holding each `359`-fiber's adjacent 8-pt small fibers fixed, scanning `20 × 16,807 = 336,140` dihedral/sign symmetries + shifts of `A` finds **exactly `1` fit** (`hits <= 8`, the identity) on every one of the 7 `359`-fibers, and **`0` fits** for `B` (`min_hit = 21..33`). Expanding to `80 × 16,807 = 1,344,560` symmetries + shifts of `A` on `(0,4)` still yields only **`1` fit**.

### Numerical Optimization Findings
- **Floppy `d=2` subspace (`coords 5,6`) vs. rigid `d=5` skeleton (`coords 0..4`):**
  - Pure feasible 1-swap/2-swap SA (no fiber shift) melts `(x5,x6)` from `21/49` → `48/49` cells, crushing `(0,0,0,0,0,χ5,χ6)` from `0.692482` → `0.384978`, dropping `L4` by **61.6%** (`7.349088 → 2.818329`), and dropping `heavy40`/`heavy50` rank from `7/7 → 5/7` (`heavy35`: `7/7 → 6/7`). Yet the `d=5` projection set barely moves (`710 → 712`, overlap `710/710`), hard-locking `max|x̂|/M` at `0.526557`.
- **Isolated `(4,2)` fiber shift + chained feasible SA:**
  - Because `(4,2)` is isolated in `(x5,x6)`, shifting `A` by `(5,0,0,5,5)` preserves 0 conflicts and immediately drops `max_(χ5,0,0)` from `0.532654` → `0.448633` (`1,008,420`-candidate best across `A, B, W`: `0.447796` via `neg(A)+(6,0,4,2,6)`).
  - Chaining feasible 1/2-swap SA (`fiber42_shiftA_sa4`) reaches **`max|x̂|/M = 0.461348`** (**-33.4%**), **`L4 = 2.154206`** (**-70.7%**), **`heavy50 = 0 (rank 0/7)`**, **`heavy45 = 6 (rank 3/7)`**, and **`heavy35 = 24 (rank 7/7)`** — still slowly melting its remaining `(0,0,0,0,0,3,6)` peak toward the `~0.451` `d=5` floor.
  - Note: `heavy15` drops most sharply on the `-rev(A)` branch (`194 → 90` on `fiber42_rotated_sa1`, `94` on `fiber42_rotated_sa2`).
- **Low-`b=1` rank limit observed here:** At the canonical threshold `|x̂|/M >= 0.25`, **`heavy25` rank stayed `7/7` across all 14 witnesses** (count reduced `70 → 54`). Rank reduction occurred at higher thresholds (`0.50: 7→0`, `0.45: 7→3`, `0.40: 7→5`, `0.35: 7→6`).
- **No `M=3687` free cell appeared:** `bonus_free == 0` across every accepted 1-swap and 2-swap.

### Killed / Failed Sub-Attempts
- **Soft-penalty `hybrid` escape + naive greedy conflict repair** (removed from workspace after cancellation): left `5` and `21` residual conflicts that naive `deg<=2` random repair could not close without lowering the conflict penalty.

### Note on Reproducibility
- `sa_flatten.cpp` is the exact C++20 1-swap/2-swap SA engine (compiled with `clang++ -O3 -std=c++20 -march=native`; binary deleted after runs).
- `script.py` independently verifies all 14 witnesses and writes `output.json`:
  ```sh
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  ```
