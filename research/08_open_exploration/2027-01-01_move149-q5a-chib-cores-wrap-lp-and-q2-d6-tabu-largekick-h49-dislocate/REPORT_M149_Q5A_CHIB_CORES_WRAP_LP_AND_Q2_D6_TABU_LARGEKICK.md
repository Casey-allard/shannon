# Move 149 Report — `Q5a` Exact $\chi_b(S_k)$, Critical Cores $H_{\min}$ & Global-Wrap LP + `Q2` `H_49` Dislocation & Tabu-Refill Two-Center `largekick` Push

**Campaign:** `research/08_open_exploration/2027-01-01_move149-q5a-chib-cores-wrap-lp-and-q2-d6-tabu-largekick-h49-dislocate/`  
**Certified corridor (UNCHANGED):**
$$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## Executive Summary

1. **Track 1 (`Q5a`, [`check_track1_q5a_chib_cores_and_wrap_lp.py`](checks/check_track1_q5a_chib_cores_and_wrap_lp.py), `394.41s PASS`, [`data/track1_results.json`](data/track1_results.json)):**
   - **Exact $D_{10}$ hitting set & deletion landscape (`[Proved + Exact LP/MILP]`):** Over all `83,181` maximal ISs (`980` of size `10`) of $C_7^{\boxtimes 2}$:
     - Exact minimum hitting set of all size-`10` ISs: **`|D_10| = 7`** (`|V \ D_10| = 42`, `alpha = 9`, `|H|/9 = 14/3`, exact `chi_f = 14/3 = 4.666667`).
     - Unique `1`-vertex deletion (`48v`): exact **`chi_f = 4.800000`**.
     - ALL `9` `Aut`-distinct `2`-vertex deletions (`47v`): exact **`chi_f = 4.700000`** (`min = max = 4.700000` from `dist=[0,1]` to `[3,3]`). By monotonicity of $\chi_f$, **`H_min^(19/4)` is exhaustively proved to have exact minimum size `48`** (`4.80 > 4.75`, every `1`-del `= 4.70 <= 4.75`).
     - `H_min^(14/3)`: `10/10` randomized dual-weighted deletion restarts stopped at **`size = 47`** (`chi_f = 4.700000`, `1`-del max `= 4.666667`, strictly vertex-critical).
   - **Exact `K_4`-pinned $b$-fold colorings (`[Proved + Exact MILP]` — corrects Move 148!):** Replacing the `83,181`-col set-cover MILP with a `K_4`-pinned `2×2`-clique vertex-color `HiGHS` MILP (`|S|·r` binary vars) proved:
     - `chi_1(S_k) == 5`, `chi_2(S_k) == 10` for all `k = 0..7`.
     - **`chi_3(S_k) == 14` (`kOptimal`) for `k = 0, 1, 2, 3, 4` (`|S_4| = 46 = 93.9%` of the torus!)**, jumping to exact `chi_3 == 15` at `k = 5, 6, 7`. **Move 148's `+4` stall at `k = 1` was strictly an artifact of warm-starting from the rigid `S_0` `2`-column-tube coloring!**
     - **`chi_4(S_k) == 19` (`kOptimal`) for `k = 0, 1, 2, 3` (`|S_3| = 45`)**, `kTimeLimit (25s)` at `k = 4, 5`, exact `chi_4 == 20` at `k = 6, 7`.
     - **Cores:** **`H_min^(14/3)` (`47v = 95.9%` of the torus!) has exact `chi_3 = 15` AND exact `chi_4 = 19` (`9.81s`!)**, proving an exact all-field `0/1` `U = W` rank-`19` realization covers `47/49` vertices of $C_7^{\boxtimes 2}$ and isolating the `b = 4, r = 19` obstruction to **literally the final `2` vertices (`47 -> 48 -> 49`)**! `H_min^(19/4)` (`48v`) has exact `chi_3 = 15, chi_4 = 20`.
   - **True-boundary warm-start (`ff_noncirc_warmstart.c`):** From verified `K_4`-clamped `0/1` witnesses (`rk_F2 = rk_F3 = r`), zero beyond-$\chi_f$ `SAT` hits and zero $\mathbb{F}_2/\mathbb{F}_3$ parity split:
     - `S_k4 (46v) -> S_k5 / S_k6` (`b = 3, r = 14`): `F_2 / F_3 best_E = 18 / 20` (`k=5`), `24 / 24` (`k=6`).
     - `S_k3 (45v) -> S_k4 / S_k5` (`b = 4, r = 19`): `F_2 / F_3 best_E = 14 / 18` (`k=4`), `22 / 22` (`k=5`).
   - **Global-wrap `DFZ+capR` LP (`281` orb, `54,164` rows, `28/28` global-wrap meets, calibrated `C_5^{*2} == 5.000000`, `viols: U_5 = 3.109e-15, U_49 = 8.882e-16`):** Stays locked rigidly at **`14/3 = 4.66666667`**. Every global orbit (`V_14..all_49`, `H_min_14_3`, `H_min_19_4`, `S_5`, `S_6`) sits at `u* = w* = 4.6667`, while `I_10` sits at `u* = w* = 1.0000` (vs. `4.0714 / 4.0` true).

2. **Track 2 (`Q2`, [`check_track2_q2_d6_h49_dislocate_and_tabu_largekick.py`](checks/check_track2_q2_d6_h49_dislocate_and_tabu_largekick.py), `725.75s PASS`, [`data/track2_results.json`](data/track2_results.json)):**
   - **Calibration:** `d6_v2_bls.c` reached `d = 4: 106` in `2.0s` (`4.04M` steps, `2.02M/s`, `0` conflicts).
   - **`H_49` (`1,078`) is strictly locally optimal up to `44`-codeword balls and self-heals genuine dislocations:**
     - `10/10` exact `HiGHS` `m=2`-cluster ball cavities (`k_rem ∈ {20, 28, 36, 44}`, up to `100` free vertices, max `5` adj `m=2` verts/codeword) proved **`kOptimal`**: unconstrained = **`1,078`** (`0` gains), dislocation cut (`>= 2` replaced) = **`1,077`** (`nt = 2..5, ham = 3..5`).
     - All `4 × 45s` non-greedy dislocation bursts (`rm = 1` tabu refill) confirmed genuine post-burst dislocation (`k=16: (1075, nt=6, ham=9)`, `k=32: (1064, nt=33, ham=28)`, `k=48: (1057, nt=68, ham=39)`, `highs_patch: (1077, nt=5)`), yet all `4/4` snapped back to **`M = 1,078, span = 0, V_6 = 0.23702`** after `85,927–87,538` `nt == 0` escapes (`37.5k–38.3k steps/s`).
   - **Deep `largekick` + tabu two-pass refill + simultaneous `2×` kicks (`308k–348k steps/s`):**
     - **New `2D_7x191_M146` peak: `1,097` (`+14` over Move 146's `1,083`!)** via `km=3, rm=1` (`19.64M` steps, `span=92, V_6=0.21560, R2=0.09552, wt/d=0.6555`).
     - **`2D_7x192_M147`:** `km=4, rm=1` (simultaneous `2×` random-center kick) hit **`1,099`** (`30.36M` steps, `span=45, V_6=0.21339, R2=0.08061, wt/d=0.6538`, `2` below Move 148's `1,101`!), whereas `km=1, rm=0` (`1,063`), `km=3, rm=1` (`1,063`), `km=5, rm=1` (`1,061`), and `7x191 km=4` (`1,027`) stayed lower — high run-to-run trajectory variance.
     - `60s` warm polish on `1,099` (`20.88M` steps, `347,946/s`) stayed at `1,099`.
   - **`25/25` anisotropic 3D/4D slab-cavity `HiGHS` MILPs on `1,099`** (`max_free_verts = 356, mean_k_rem = 44.36`, all `kOptimal`): **`0` gains** (`final M = 1,099`, `< 1,101` Move 148 best, `< 1,120`, `< 1,198`). Witness JSON not saved (`1,099 <= 1,120`).

---

## Track 1 Details (`Q5a`)

| $k$ | `\|S_k\|` | $\chi_f(S_k)$ | $\chi_1$ | $\chi_2$ | $\chi_3$ (`r_lb`) | $\chi_4$ (`r_lb`) |
| :-: | ---: | ---: | :-: | :-: | :---: | :---: |
| `0` | `42` | `14/3 = 4.6667` | `5` | `10` | **`14`** (`0.01s`) | **`19`** (`0.01s`) |
| `1` | `43` | `14/3 = 4.6667` | `5` | `10` | **`14`** (`3.21s`) | **`19`** (`0.01s`) |
| `2` | `44` | `14/3 = 4.6667` | `5` | `10` | **`14`** (`3.29s`) | **`19`** (`0.02s`) |
| `3` | `45` | `14/3 = 4.6667` | `5` | `10` | **`14`** (`16.13s`) | **`19`** (`14.39s`) |
| `4` | `46` | `14/3 = 4.6667` | `5` | `10` | **`14`** (`10.0s`) | `kTimeLimit` (`r=19, 25s`) |
| `5` | `47` | **`47/10 = 4.7000`** | `5` | `10` | **`15`** (`0.02s`) | `kTimeLimit` (`r=19, 25s`) |
| `6` | `48` | **`48/10 = 4.8000`** | `5` | `10` | **`15`** (`0.02s`) | **`20`** (`0.02s`) |
| `7` | `49` | **`49/10 = 4.9000`** | `5` | `10` | **`15`** (`0.02s`) | **`20`** (`0.02s`) |
| `H_min^(14/3)` | `47` | `4.7000` | — | — | **`15`** (`0.02s`) | **`19`** (`9.81s`) |
| `H_min^(19/4)` | `48` | `4.8000` | — | — | **`15`** (`0.01s`) | **`20`** (`0.02s`) |

---

## Track 2 Details (`Q2`)

| Run | `km / bk / rm` | `init -> post (nt, ham)` | `best_M` | Steps (`steps/s`) | `span` | `V_6` | `wt/d` |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `H49_disloc_k16` (`45s`) | `3 / 16 / 1` | `1078 -> 1075 (6, 9)` | `1,078` | `1.72M` (`38.1k/s`) | `0` | `0.23702` | `0.7790` |
| `H49_disloc_k32` (`45s`) | `4 / 32 / 1` | `1078 -> 1064 (33, 28)` | `1,078` | `1.69M` (`37.6k/s`) | `0` | `0.23702` | `0.7790` |
| `H49_disloc_k48` (`45s`) | `5 / 48 / 1` | `1078 -> 1057 (68, 39)` | `1,078` | `1.69M` (`37.5k/s`) | `0` | `0.23702` | `0.7790` |
| `H49_highs_patch` (`45s`) | `3 / 0 / 1` | `1077 -> 1077 (5, 0)` | `1,078` | `1.72M` (`38.3k/s`) | `0` | `0.23702` | `0.7790` |
| `2D_7x192_M147` (`90s`) | `1 / 0 / 0` | `679` | `1,063` | `30.32M` (`337k/s`) | `83` | `0.25448` | `0.6839` |
| `2D_7x192_M147` (`90s`) | `3 / 0 / 1` | `679` | `1,063` | `29.96M` (`333k/s`) | `47` | `0.25448` | `0.6592` |
| **`2D_7x192_M147` (`90s`)** | **`4 / 0 / 1`** | `679` | **`1,099`** | `30.36M` (`337k/s`) | **`45`** | **`0.21339`** | `0.6538` |
| `2D_7x192_M147` (`90s`) | `5 / 0 / 1` | `679` | `1,061` | `29.62M` (`329k/s`) | `72` | `0.25684` | `0.7166` |
| **`2D_7x191_M146` (`60s`)** | **`3 / 0 / 1`** | `742` | **`1,097`** | `19.64M` (`327k/s`) | `92` | **`0.21560`** | `0.6555` |
| `2D_7x191_M146` (`60s`) | `4 / 0 / 1` | `742` | `1,027` | `18.51M` (`308k/s`) | `27` | `0.29845` | `0.7314` |
| `warm_polish_60s` (`1,099`) | `5 / 0 / 1` | `1099` | `1,099` | `20.88M` (`348k/s`) | `45` | `0.21339` | `0.6538` |

---

## What Changes Next

- **`Q5a`:** Exact `0/1` `U = W` realizations now cover **`46/49` vertices (`chi_3 = 14`, `S_4`)** and **`47/49` vertices (`chi_4 = 19`, `H_min^(14/3)`)** over every field $\mathbb{F}$, while global-wrap `DFZ+capR` remains locked at `14/3` because `I_10 = 1.0`. The `b = 4, r = 19` question is reduced to **adding literally `2` vertices (`47 -> 48 -> 49`)**: run exact CDCL/SAT/Nullstellensatz on `H_min^(19/4)[K_4]` (`48v`) and `Cbar_7^{*2}[K_4]` (`49v`) on `wick` (if authorized), or derive a `0/1`-free inequality breaking the `I_10 = 1.0` relaxation gap.
- **`Q2`:** Both unpolarized coprime basins independently reached **`1,097–1,101`** (`7×191: 1,097`, `7×192: 1,101` M148 / `1,099` M149), while `H_49` (`1,078`) proved strictly locally optimal against all `10/10` `<= 44`-codeword ball cavities and self-healed `4/4` non-greedy bursts. Next move: test **new coprime `7 × N_2` / `p × q` families with parallel restarts (short `30s` multi-seed screen on `1,095+` basins instead of single `90s` runs, given high run-to-run variance)** or global **FFT-guided $\Psi_I$-variance descent** (from Move 142) to see if unpolarized `d = 6` crosses `1,120` toward `1,198`.
