# Move 147 Report — `Q5a` Ambient-Rank-Capped LP & Torus-Closure Obstruction Seam + `Q2` `H_49` `2`-Covered Crystal & `2D_7x192` Fast-BLS (`1,095` / `1,094`)

**Campaign:** `research/08_open_exploration/2027-01-01_move147-q5a-core-obstruction-k3-k4-and-q2-d6-h7-h49-beatty-release/`  
**Certified corridor (UNCHANGED):**
$$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## Executive Summary

1. **Track 1 (`Q5a`, [`data/track1_results.json`](data/track1_results.json) `75.34s PASS`, [`data/track1c_seam_results.json`](data/track1c_seam_results.json) `204.97s PASS`):**
   - **Ambient-rank-capped `x_k <= R` + 2D cross-tube DFZ-meet LP (`Part 1A`):** Fixed Move 146's missing `u(S), w(S) <= R` cap (`436`–`1,168` extra rows, calibrated `C_5^{*2} == 5.000000`, `max_viol = 0.0`). Both `Base+capR` (`294` orbits, `39,926 + 588` rows) and `DFZ+capR` (`294` orbits, `20` virtual meet pairs, `49,432 + 1,168` rows, `6,280` DFZ-Ingleton rows, `viols <= 3.11e-15` on both `R = 5.0` and `R = 4.90`) stayed locked at **`14/3 = 4.666667`**. Key 2D primal values: `K_4 = 4.0`, `V_14 = strip3_21 = cross_24 = all_49 = all_49_no_K4 = 14/3`, `I_10 = 1.0`.
   - **Minimal obstruction-core ladder (`Part 1B`, `14..29` base):** Every induced subgraph from `V_14` (`14` base) up through **`cross3_29` (`29` base = `59%` of torus)** returned **exact, independently rank-verified `SAT`** (`ver_rk == r`) at `r = 14` (`b = 3`, `42..87`v) and `r = 19` (`b = 4`, `56..116`v) over **both** $\mathbb{F}_2$ and $\mathbb{F}_3$ (while `V_14` failed controls `r = 13: E = 6`, `r = 18: E = 4`).
   - **Torus-closure seam (`Part 1C`, `|S| = 42, 44, 46, 47, 48, 49`):** **`S_k0_42` (`{0..5} × Z_7`, `alpha = 9`, `126`v / `168`v)** is **exact verified `SAT`** (`ver_rk = 14, 19`) over both $\mathbb{F}_2$ and $\mathbb{F}_3$. The exact moment column `x = 6` wraps the torus (`k = 2, 4, 5, 6, 7`), `best_E` jumps from `0` to `8/8` (`b=3`) and `8/6` (`b=4`), climbing linearly past the exact `0/1`-coloring impossibility thresholds (`k = 5, |S| = 47: 14.1 > 14`; `k = 6, |S| = 48: 19.2 > 19`) to `28/30` (`b=3`) and `36/36` (`b=4`) at `k = 7`, with **zero $\mathbb{F}_2/\mathbb{F}_3$ parity split** anywhere along the seam.

2. **Track 2 (`Q2`, [`data/track2_results.json`](data/track2_results.json), `225.93s PASS`):**
   - **New best unpolarized `d = 6` witness from `7 × N_2` Beatty:** Across `12` `7 × N_2` `H_7`-orbit pairs (`N_2 ∈ [185, 199]`) and `4` `H_49` (`49 × N_3`) seeds, **`2D_7x192_SA`** (`N = 1,344`, `edges = 1,559`, `mis = 679 kOptimal`) jumped `+416` to **`1,095`** in just `4.0s` (`340,347 steps/s`), and hit **`1,094`** (`rate = 3.209984`, `V_6 = 0.218932`, `R2_mult_Ic = 0.082313`, `wt/d = 0.67667`, `max_span = 64`) in the `45s` run (`15.16M` steps, `336,851/s`) — **`+19`** over Move 144's `1,076`, **`+12`** over Move 146's `1,083`, **`+17`** over Stage 25's `1,078`, and **`+94`** over cold random (`1,001`).
   - **Exact rigidity of Stage 25 `d6_ladder_best.json` (`H_49`, `1,078`):** Both `45s` `fast_bls` runs halted at **`step 1`** (`nt == 0`). Independent multiplicity audit across all `116,571` non-codewords confirms **`m(u) == 1` has count `0`** (minimum blocking multiplicity is `2`: `735 = 15 × 49` vertices, `span = 0`, `wt/d = 0.7790`, `V_6 = 0.23702`).
   - **`15/15` anisotropic 3D/4D tubular slab-cavity `HiGHS` MILPs** on `2D_7x192_SA (1,094)` (`mean_k_rem = 44.67`, `max_free_verts = 349`, all `kOptimal`): **`0` gains** (`final M = 1,094`, `< 1,120` and `< 1,198`). Witness JSON not saved (`1,094 <= 1,120`).

---

## Track 1 Details (`Q5a`)

### 1.1 Torus-Closure Obstruction Seam (`Part 1C`)

| Core `S_k` | `\|S\|` | $\alpha(S)$ | `3\|S\|/α` (`b=3`) | `b=3 r=14` (`F_2 / F_3`) | `4\|S\|/α` (`b=4`) | `b=4 r=19` (`F_2 / F_3`) | Beyond `0/1`? |
| :--- | ---: | ---: | ---: | :---: | ---: | :---: | :--- |
| **`S_k0_42`** (`{0..5}×Z_7`) | `42` | `9` | `14.000` | **`SAT / SAT`** (`0 / 0`) | `18.667` | **`SAT / SAT`** (`0 / 0`) | No / No |
| `S_k2_44` (+2 wrap) | `44` | `10` | `13.200` | `8 / 8` | `17.600` | `8 / 6` | No / No |
| `S_k4_46` (+4 wrap) | `46` | `10` | `13.800` | `14 / 16` | `18.400` | `18 / 16` | No / No |
| `S_k5_47` (+5 wrap) | `47` | `10` | **`14.100`** | `20 / 20` | `18.800` | `22 / 20` | **b=3** / No |
| `S_k6_48` (+6 wrap) | `48` | `10` | **`14.400`** | `24 / 24` | **`19.200`** | `28 / 26` | **b=3, b=4** |
| `S_k7_49` (full torus) | `49` | `10` | **`14.700`** | `28 / 30` | **`19.600`** | `36 / 36` | **b=3, b=4** |

- All `b=3` (`14..29` base) and `b=4` (`14..29` base) cores plus `S_k0_42` (`126`v, `168`v) passed independent `verify_dumped_matrix` rank verification.
- The `14/3` polymatroid lock in `Part 1A` is now structurally explained: **no local induced subgraph up through `42` base vertices (`85.7%` of the torus)** obstructs `r=14` or `r=19`; the obstruction lives entirely in the **global `x = 6` wrap-around closure**.

---

## Track 2 Details (`Q2`)

### 2.1 `7 × N_2` & `49 × N_3` Sweep Highlights
- Best `4.0s` screen: **`2D_7x192_SA`** (`a = [6,3,4,1,4,2]`, `b = [0,148,187,51,182,167]`, `phi = [0.285714, 0.0, 0.357143, 0.571429, 0.0, 0.0]`, `mis = 679 kOptimal -> 1,095`, `340,347/s`).
- Other strong `4.0s` screens: `H49_0_x28: 686 -> 1,062`, `2D_7x185_SA: 812 -> 1,061`, `2D_7x187_SA: 742 -> 1,054`, `H49_0_x27: 573 -> 1,041`, `2D_7x190_SA: 679 -> 1,040`.

### 2.2 Five Deep `45s` `fast_bls` Trajectories & Gap Anatomy
| Run | `km` | Init | Best `M` | Steps (`steps/s`) | `max_span` | `V_6` | `R2_mult_Ic` | `wt/d` |
| :--- | :-: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `H49_ladder_1078_std` | `0` | `1,078` | `1,078` | `1` (`nt == 0`) | `0` | `0.23702` | `0.09674` | `0.7790` |
| `H49_ladder_1078_largekick` | `1` | `1,078` | `1,078` | `1` (`nt == 0`) | `0` | `0.23702` | `0.09674` | `0.7790` |
| `2D_7x191_M146_deep` | `2` | `742` | `1,050` | `15.23M` (`339k/s`) | `22` | `0.27001` | `0.07829` | `0.6918` |
| **`2D_7x192_SA`** | `0` | `679` | **`1,094`** | `15.16M` (`337k/s`) | `64` | **`0.21893`** | `0.08231` | `0.6767` |
| `H49_0_x28` | `2` | `686` | `1,062` | `15.40M` (`342k/s`) | `40` | `0.25566` | `0.08778` | `0.6734` |

`2D_7x192_SA` reached `1,094` within `5.0s` (`1.72M` steps) and explored `cur_m = 1,087..1,092` through `45.0s`; `ax_spans = [15, 18, 50, 9, 37, 64]`.  
`d6_ladder_best.json` (`1,078`) blocking-multiplicity histogram across all `116,571` non-codewords: `{2: 735, 3: 4067, 4: 9016, 5: 16856, 6: 23520, 7: 24353, 8: 18963, 9: 9751, 10: 5292, 11: 2401, 12: 931, 13: 441, 14: 196, 15: 49}` (every count divisible by `49`; **`m = 1` count = `0`**).

---

## What Changes Next

- **`Q5a`:** Since `S_k0_42` (`85.7%` of torus!) is `0/1`-realizable at `r=14, 19`, any proof that `minrk_F(Cbar_7^{*2}[K_3]) >= 15` or `[K_4] >= 20` **must** exploit the `x = 6` wrap-around closure (global cyclic coupling across all `7` columns simultaneously). Natural next moves: (a) global Schur / Nullstellensatz / exact CDCL check across the `x = 6` wrap-around seam (e.g. `S_k5_47` `b=3 r=14` and `S_k6_48` `b=4 r=19` on `wick` if authorized), or (b) warm-starting `ff_noncirc_minrk` from the exact `S_k0_42` `SAT` witness to push `k = 2 -> 7` directly!
- **`Q2`:** **`7 × N_2` Beatty seeds (`1,095` in `4s`, `V_6 = 0.21893`, only `25` below `1,120`!)** broke through `1,083` effortlessly, while `d6_ladder_best.json` (`1,078`) was diagnosed as a `2`-covered crystal (`m=1` count `0`) requiring an initial symmetry-breaking multi-vertex kick (`k_rem >= 6`) *before* `1-1` `fast_bls`. Next move: (a) multi-seed `2D_7x192` + `7 × N_2` (`N_2 ∈ [184, 196]`) fast-BLS sweep aiming to cross `1,120`, and (b) explicit symmetry-breaking `k_rem = 6..18` burst release of `d6_ladder_best.json` (`1,078`, `wt/d = 0.7790`, `span = 0` — the highest-spectrum seed we hold!) before running `fast_bls`.
