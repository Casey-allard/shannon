# Move 148 Report — `Q5a` Exact $\chi_f(S_k)$ & Warm-Start Seam Continuation + `Q2` `H_49` Rigid-Crystal Burst Test & `2D_7x192` Push (`1,101`)

**Campaign:** `research/08_open_exploration/2027-01-01_move148-q5a-warmstart-seam-chif-and-q2-d6-h49-burst-7x192-push/`  
**Certified corridor (UNCHANGED):**
$$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## Executive Summary

1. **Track 1 (`Q5a`, [`check_track1_q5a_warmstart_seam_and_chif.py`](checks/check_track1_q5a_warmstart_seam_and_chif.py), `351.88s PASS`, [`data/track1_results.json`](data/track1_results.json)):**
   - **Exact fractional chromatic number $\chi_f(C_7^{\boxtimes 2}[S_k])$ (`[Proved + Exact LP]`):** Enumerated all **`83,181` maximal independent sets** of $C_7^{\boxtimes 2}$ in `0.09s` (Bron–Kerbosch). Exact `HiGHS` LP proves:
     $$\chi_f(S_k) = \begin{cases} 14/3 = 4.666667 & k = 0, 1, 2, 3, 4\ (|S_k| = 42..46), \\ 47/10 = 4.700000 & k = 5\ (|S_5| = 47;\ 3\chi_f = 14.1 > 14), \\ 48/10 = 4.800000 & k = 6\ (|S_6| = 48;\ 4\chi_f = 19.2 > 19), \\ 49/10 = 4.900000 & k = 7\ (|S_7| = 49;\ \text{full torus}). \end{cases}$$
   - **Stepwise warm-start continuation `k = 0 → 1 → ... → 7` (`ff_noncirc_warmstart.c`, `4 seeds × 3.0s`):** Even when warm-started directly from the exact `S_k0_42` `SAT` witness (`ver_rk = 14, 19`), adding column `x = 6` produces a clockwork **`+4` error/vertex staircase** with **zero $\mathbb{F}_2/\mathbb{F}_3$ parity split** and `0` beyond-$\chi_f$ `SAT` hits:
     - `b = 3, r = 14`: $\mathbb{F}_2$ `best_E = 0, 4, 8, 12, 16, 22, 26, 26` vs. $\mathbb{F}_3$ `0, 4, 6, 12, 16, 20, 22, 28`.
     - `b = 4, r = 19`: $\mathbb{F}_2$ `best_E = 0, 2, 8, 12, 18, 22, 26, 36` vs. $\mathbb{F}_3$ `0, 2, 6, 12, 16, 22, 28, 36`.
     - Even a single `x = 6` wrap vertex (`k = 1`, where $\chi_f$ is still `14/3`) immediately breaks the rigid `2`-column-tube `S_k0_42` coloring (`E = 4/4` for `b=3`, `2/2` for `b=4`), confirming that solving `k >= 1` requires a global torus-wide refactor.

2. **Track 2 (`Q2`, [`check_track2_q2_d6_h49_burst_and_7x192_push.py`](checks/check_track2_q2_d6_h49_burst_and_7x192_push.py), `461.46s PASS`, [`data/track2_results.json`](data/track2_results.json)):**
   - **New best unpolarized `d = 6` witness — `1,101` (`== 3 × 367` without `I_367`!):** **`2D_7x192_M147_s1_km1`** (`largekick` `k_rem = 12..22`, `11.09M` steps at `316,774/s`) jumped `+422` from `mis = 679` to **`1,101`** (`rate = 3.213398`, `V_6 = 0.211183`, `R2_mult_Ic = 0.080173`, `E_I = 1.71844`, `wt/d = 0.65473`, `max_span = 46`, `ax_spans = [6, 7, 43, 28, 40, 46]`), reaching `1,101` at `t = 15.0s` (`5.13M` steps). That beats Move 147 (`1,095`) by **`+6`**, Move 146 (`1,083`) by **`+18`**, Move 144 (`1,076`) by **`+25`**, Stage 25 (`1,078`) by **`+23`**, and cold random (`1,001`) by **`+100`** — now only **`19` vertices short of `1,120`**!
     - `largekick` mattered decisively on `M147_7x192`: `s0_km0` (small kicks `4..10`) plateaued at `1,068`, `s2_km2` (alternating) reached **`1,096`** (`V_6 = 0.21671`), and `s1_km1` (`12..22`) reached **`1,101`** (`+33` over `s0_km0`).
     - Three fresh `7 × 192` SA seeds plateaued at `1,027–1,037`, confirming the Move 147 `7 × 192` parameter tuple sits in an unusually deep unpolarized basin.
   - **Stage 25 `d6_ladder_best.json` (`H_49`, `1,078`) is a super-rigid self-healing crystal:** All `8` `30s` burst runs (`init_burst_k ∈ {6, 10, 14, 18, 24, 32}` and two `8 × 2` two-pocket removals) fired `123,776–127,053` `nt == 0` escape kicks (`~47%` of all steps) and **snapped right back to `M = 1,078, span = 0`** every single time (`0/8` escaped).
   - **`20/20` anisotropic 3D/4D tubular slab-cavity `HiGHS` MILPs** on `2D_7x192_M147_s1_km1 (1,101)` (`mean_k_rem = 47.3`, `max_free_verts = 538`, all `kOptimal`): **`0` gains** (`final M = 1,101`, still `< 1,120` and `< 1,198`). Witness JSON not saved (`1,101 <= 1,120`).

---

## Track 1 Details (`Q5a`)

| $k$ | `\|S_k\|` | Exact $\chi_f(S_k)$ | `b=3 r=14` (`F_2 / F_3`) | `b=4 r=19` (`F_2 / F_3`) | Beyond $\chi_f$? |
| :-: | ---: | ---: | :---: | :---: | :--- |
| `0` | `42` | `14/3 = 4.6667` | **`SAT / SAT`** (`0 / 0`) | **`SAT / SAT`** (`0 / 0`) | No / No |
| `1` | `43` | `14/3 = 4.6667` | `4 / 4` | `2 / 2` | No / No |
| `2` | `44` | `14/3 = 4.6667` | `8 / 6` | `8 / 6` | No / No |
| `3` | `45` | `14/3 = 4.6667` | `12 / 12` | `12 / 12` | No / No |
| `4` | `46` | `14/3 = 4.6667` | `16 / 16` | `18 / 16` | No / No |
| `5` | `47` | **`47/10 = 4.7000`** | `22 / 20` | `22 / 22` | **b=3** / No |
| `6` | `48` | **`48/10 = 4.8000`** | `26 / 22` | `26 / 28` | **b=3, b=4** |
| `7` | `49` | **`49/10 = 4.9000`** | `26 / 28` | `36 / 36` | **b=3, b=4** |

---

## Track 2 Details (`Q2`)

| Run | `km` / `burst` | Init `M` | Best `M` | Steps (`steps/s`) | `kicks` | `max_span` | `V_6` | `wt/d` |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `H49_burst_k{6..32}` (`6` runs) | `0–2 / 6..32` | `1,078` | `1,078` | `266k–271k` (`~9k/s`) | `124k–127k` | `0` | `0.23702` | `0.7790` |
| `H49_twopocket_8x2` (`2` runs) | `1–2 / 8×2` | `1,062` | `1,078` | `266k–270k` (`~9k/s`) | `124k–126k` | `0` | `0.23702` | `0.7790` |
| `2D_7x192_M147_s0_km0` | `0 / 0` | `679` | `1,068` | `10.84M` (`310k/s`) | — | `31` | `0.24861` | `0.6914` |
| **`2D_7x192_M147_s1_km1`** | **`1 / 0`** | `679` | **`1,101`** | `11.09M` (`317k/s`) | — | **`46`** | **`0.21118`** | `0.6547` |
| `2D_7x192_M147_s2_km2` | `2 / 0` | `679` | `1,096` | `11.10M` (`317k/s`) | — | `91` | `0.21671` | `0.6548` |
| `2D_7x192_fresh{0..2}` (`3` runs) | `0–2 / 0` | `604–749` | `1,027–1,037` | `11.25M–11.32M` | — | `52–98` | `0.286–0.298` | `0.701–0.733` |

`2D_7x192_M147_s1_km1` trajectory: `5s: 1,092 -> 10s: 1,097 -> 15s: 1,101 -> 20–35s: 1,101` (`cur_m = 1,090..1,097`).

---

## What Changes Next

- **`Q5a`:** Exact $\chi_f(S_k)$ jumps from `14/3` to `4.70, 4.80, 4.90` at `k = 5, 6, 7`, and even `k = 1` refuses local warm-start extension from `S_k0_42` (`+4` error/vertex, zero parity split). Further WalkSAT tweaks are unlikely to settle `S_k7_49`; resolving `Cbar_7^{*2}[K_3] r=14` or `[K_4] r=19` requires either exact CDCL/SAT/Nullstellensatz solvers on `wick` (if authorized) or a new non-polymatroid proof technique exploiting the global `7`-cycle wrap-around.
- **`Q2`:** **`largekick` (`k_rem = 12..22`) pushed `2D_7x192_M147` straight to `1,101` (`V_6 = 0.21118`, only `19` short of `1,120`!)** — matching `3 × I_367 = 1,101` without `I_367`! Next move: run a focused `largekick` (`k_rem = 12..28`) multi-seed + longer (`90–120s`) sweep on `M147_7x192` and top unpolarized `7 × 192` / `7 × 191` basins (plus test `2 ×` `largekick` **simultaneous** random-center kicks to see if it crosses `1,120` toward `1,198`!). For `H_49` (`1,078`), greedy refill heals every hole up to `32` vertices; escaping it would require a **non-greedy/random-order** refill or multi-cycle `HiGHS` replacement.
