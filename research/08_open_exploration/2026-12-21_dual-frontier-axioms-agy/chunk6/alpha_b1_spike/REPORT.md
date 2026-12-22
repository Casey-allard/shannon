# Team `Alpha-B1-Spike-Dichotomy` — Chunk 6 Report: Exact Anatomy of the `b = 1` Spike, Adversarial Flat-IS Pareto Frontier, and Bohr-Slice Limits

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_b1_spike/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_b1_spike/script.py) — self-contained exact verification & analysis script (`2.18s`, `-B -W error`, zero binaries/tmp needed)
- [`flat_is_sa.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_b1_spike/flat_is_sa.cpp) — multithreaded exact-DFT SA solver (`linf`, `l2`, and hard-cap `cap:X` modes; **compiled binary deleted**)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_b1_spike/results.json) — full Goal A anatomy, all 27 verified flat-IS witness vertex lists (`0` conflicts), cap-feasibility logs, and Goal C Bohr-slice / fiber results
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`, zero compiled binaries, zero `tmp_*.json`).

---

## Executive Summary

| Goal | Core Finding | Verdict |
|---|---|---|
| **Goal A — Exact `b = 1` Peak Anatomy (`d = 4..8`)** | Across **every** champion (`d4_M108..d8_M12143`), `w_H = 1` coordinate slices are nearly flat (`0.0010–0.0456·M`). **100% of macroscopic peaks (`0.370–0.480·M`) are multi-coordinate `b = 1` Bohr peaks of the EXACT orbit `(0^{d-k}, 1^{k-1}, 3)` (`k = 2, 3, 4`)** — uniquely minimizing the adjacency eigenvalue $\lambda(\xi) = \prod_j (1+2\cos(2\pi\xi_j/7))-1$ on full-support `w_H = k` frequencies of $C_7^{\boxtimes k}$! Their mod-7 fibers `s_a` pack ~85–97% of vertices into 3–4 contiguous residues (`min_fib = 0` for `d4..d6`, `8` for `d7`, `40` for `d8`). | **`PROVED`** (eigenvalue extremality) + **`EXACT_NUMERICAL`** |
| **Goal B — Adversarial Flat-IS Pareto Frontier (`C_5^3, C_5^4, C_7^4, C_7^5`)** | Hard-cap SA **shatters** the `b = 1` spike up to high density: **`C_5^4` (`M = 25 = Θ(C_5)^4`)** collapses from `max_nz = 25.0` to **`9.000` (`0.360·M`, `nz_L2/N = 3.4944`, `b_0 = b_4 = 0`)**; **`C_7^4` (`M = 85`)** hits **`nz_L2/N = 1.5800 < s_4(ϑ) = 1.6045`** and **`TV = 0.6445 < 0.8300`**; **`C_7^4` (`M = 100`)** hits **`max_nz = 4.910 (0.0491·M)`**; **`C_7^4` (`M = 104`, `ρ = 3.1934`)** breaks the `d4_M108` basin trap (`48.051 → 12.977 = 0.1248·M`, `nz_L2/N: 14.54 → 2.32`, `TV: 0.8322 ≈ s_4(ϑ)`); **`C_7^5` (`M = 300`, `ρ = 3.1291`)** breaks the `d5_M367` trap (`132.34 → 15.802 = 0.0527·M`, `nz_L2/N: 26.32 → 2.27`, `TV: 0.7984 ≈ s_5(ϑ)`). At `d = 4` (`M = 105..108`) and `d = 5` (`M = 310..367`), unseeded SA fails to reach `0` conflicts even *without* a flatness cap (`min_conf = 1..7` / `4..54`). | **`EXACT_NUMERICAL`** (`REFUTED` for `ρ ≤ 3.193` at `d=4`, `ρ ≤ 3.129` at `d=5`; **`OPEN`** for `ρ ∈ [3.20, 3.318]`) |
| **Goal C — Bohr-Slice & Fiber-Pair Inequalities** | 1D slice bounds (`s_a + s_{a+1} ≤ α_{d-1}`, uniform cap `ρ ≤ 3.5`) and 2D Bohr-slice bounds for `ξ=(1,3)` (`α(C_7^2[S_{0,1,2}]) = 10`, uniform cap `ρ^2 ≤ 23.33`) are **all satisfied by uniform `s_a = M/7`** (`p̂(ξ) = 0`). Total `b_1` shell energy of real champions is **strictly smaller** than `s_d(ϑ)` at every `d = 4..8`! Exact contiguous zero-fiber convex-hull floors force `p̂(ξ)/M ≥ cos²(2π/7) = 0.388740` for `m=3` active fibers and `≥ cos²(3π/7) = 0.049516` for `m=4`, and `0` for `m ≥ 5`. | **`PROVED`** (all fiber/hull theorems) |

---

## 1. Goal A: Exact Anatomy of the `b = 1` Peak (`C_5^4` kf & `d = 4..8` Champions)

Every single nonzero DFT peak was cross-checked via exact 1D fiber counts $s_a = |\{u \in I : \langle \xi, u\rangle \equiv a \pmod q\}|$ and exact 1D Parseval $\sum_a s_a^2 = M^2/q + (2M/q)\sum_{t=1}^{(q-1)/2} \hat{p}(t\xi)$.

| Code | $M$ | $\rho$ | Top `±ξ` (`b`, `w_H`, orbit) | `max_nz` (`÷M`) | `best w_H=1` (`÷M`) | `b_1` frac (`s_d`) | `s_a` fibers (mod $q$) | `t=2, 3` harmonics (`÷M`) |
|---|---:|---:|---|---:|---:|---:|---|---|
| `C5_4_kf` | 25 | `2.236` | `(1,2,0,0)` (`1, 2, [0,0,1,2]`) | `25.00` (`1.000`) | `0.000` (`0.000`) | `0.467` (`0.498`) | `[25, 0, 0, 0, 0]` | `1.000` (`t=2`) |
| `d4_M108` | 108 | `3.224` | `(0,1,6,3)` (`1, 3, [0,1,1,3]`) | `50.62` (`0.469`) | `0.304` (`0.003`) | `0.634` (`0.808`) | `[28,40,30,4,0,0,6]` | `0.029, 0.004` |
| `d5_M367` | 367 | `3.258` | `(0,1,3,6,1)` (`1, 4, [0,1,1,1,3]`) | `166.75` (`0.454`) | `0.368` (`0.001`) | `0.536` (`0.701`) | `[116,32,1,0,8,81,129]` | `0.022, 0.004` |
| `d6_M1118` | 1118 | `3.222` | `(0,3,6,6,0,6)` (`1, 4, [0,0,1,1,1,3]`) | `463.40` (`0.415`) | `26.26` (`0.024`) | `0.372` (`0.594`) | `[267,377,324,109,2,0,39]` | `0.011, 0.004` |
| `d6_M1120` | 1120 | `3.223` | `(0,3,6,6,0,6)` (`1, 4, [0,0,1,1,1,3]`) | `475.52` (`0.425`) | `38.53` (`0.034`) | `0.371` (`0.594`) | `[259,384,332,105,1,0,39]` | `0.014, 0.003` |
| `d7_M3686` | 3686 | `3.232` | `(0,0,0,0,0,1,3)` (`1, 2, [0^5,1,3]`) | `1767.6` (`0.480`) | `168.0` (`0.046`) | `0.242` (`0.492`) | `[8,24,347,1113,1424,754,16]` | `0.039, 0.001` |
| `d8_M12143` | 12143 | `3.240` | `(1,1,3,0,0,0,0,0)` (`1, 3, [0^5,1,1,3]`) | `4487.4` (`0.370`) | `149.3` (`0.012`) | `0.155` (`0.400`) | `[3991,3279,1091,40,64,750,2928]` | `0.007, 0.002` |

### Key Structural Findings (`PROVED` + `EXACT_NUMERICAL`)
1. **Not 1D coordinate slices:** All `w_H = 1` peaks sit at `0.001–0.046·M`. Every champion's top peak is a **2D, 3D, or 4D Bohr projection** of the exact canonical orbit `(0^{d-k}, 1^{k-1}, 3)` (in `d7_M3686`, the top peak is the `C_7^2` factor `(1,3)` whose 10 dominant projections follow `[1,3,4,2,0,0,0]/10` giving ideal `p̂/M = 0.5063`, while `#4..#8` are the 5 cyclic shifts of `(0,1,1,1,3)` from the `C_7^5` factor; in `d8_M12143`, `#1` is `(1,1,3)` from `C_7^3` and `#4..#8` are the 5 cyclic shifts of `(0,1,1,1,3)` from `C_7^5`).
2. **Exact algebraic reason for `(1^{k-1}, 3)` (`PROVED`):** For $I + A(C_7)$, the 1D eigenvalues are $1 + 2\cos(2\pi r/7) \approx (3.000, +2.247, +0.555, -0.802)$ for $r = 0,1,2,3$. Among all full-support (`w_H = k`) frequencies of $C_7^{\boxtimes k}$, the orbit $(1^{k-1}, 3)$ (`b = 1`) **uniquely minimizes** $\lambda(\xi) = \prod_j (1 + 2\cos(2\pi \xi_j/7)) - 1$ (verified for $k=1..5$: `-1.802, -2.802, -5.049, -10.098, -21.441`), **minimizes** self-fiber edge count (`counts[0]`), and **maximizes** distance-3 edge count (`counts[±3]`). Packing mass into 3–4 contiguous residues avoids the heaviest cross-fiber edges.
3. **Total `b_1` energy is NOT elevated:** At every `d = 4..8`, `b1_frac(champion) < b1_frac(s_d(ϑ))` (`0.155` vs `0.400` at `d = 8`). The entire macroscopic gap is **single-frequency concentration**, not total `b_1` shell mass.

---

## 2. Goal B: Adversarial Flat-IS Pareto Frontier (`EXACT_NUMERICAL`)

Every witness below was independently re-verified in Python with **`0` conflicts** and exact full-grid `np.fft.fftn` (all vertex lists stored in [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_b1_spike/results.json)).

### 2.1 Calibration Controls (`C_5^3` and `C_5^4`)

| Witness | $M$ | $\rho / \sqrt{5}$ | `max_nz` (`÷M`) | `nz_L2/N` (`s_d`) | `TV_nz` (`s_d`) | `peak_b, w_H` | `b_0` | `min_fib` | Cap Test |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| `C5_d3_M10_linf` | 10 | `0.9635` | **`2.500`** (`0.250`) | `1.700` (`1.107`) | `0.868` (`0.419`) | `1, 2` | `0.033` | `1` | `cap:2.49 → min_conf=2` |
| `C5_d3_M10_l2` | 10 | `0.9635` | `3.118` (`0.312`) | **`1.660`** (`1.107`) | **`0.743`** (`0.419`) | `1, 3` | `0.030` | `0` | — |
| `C5_4_kf` (baseline) | 25 | `1.0000` | `25.000` (`1.000`) | `8.000` (`1.108`) | `1.626` (`0.320`) | `1, 2` | `0.000` | `0` | — |
| **`C5_d4_M25_linf/l2`** | **25** | **`1.0000`** | **`9.000`** (`0.360`) | **`3.494`** (`1.108`) | **`1.226`** (`0.320`) | `1, 2` | **`0.000`** | **`2`** | `cap:8.99 → min_conf=2` |

- **Discovery:** Even at exact capacity $\alpha(C_5^4) = 25 = \Theta(C_5)^4$, a symmetric non-product IS exists with `b_0 = b_4 = 0`, 13 distinct 2D fibers in both blocks (counts `1^8 3^3 4^2`), all nonzero $\hat{p} \in \mathbb{Q}(\sqrt{5})$ (`{0, φ^-4, φ^-2, 1, φ^2, 4, φ^4, 9}`), cutting `max_nz` from `25 → 9` (`2.78×`) and `nz_L2/N` from `8.00 → 3.49` (`2.29×`). Note `cap:8.99` (48×1M iters) hit `min_conf = 2` (whether `9.000` is exact minimum remains `OPEN`).

### 2.2 `C_7^4` Pareto Frontier (`s_4(ϑ)`: `max_nz = 1.841`, `nz_L2/N = 1.6045`, `TV = 0.8300`)

| Witness | $M$ | $\rho$ | `max_nz` (`÷M`) | `nz_L2/N` | `TV_nz` | `peak_b, w_H` | `b_0` | `min_fib` | Note |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| `C7_d4_M85_linf` | 85 | `3.036` | **`3.948`** (`0.046`) | `1.7738` | `0.7464` | **`2, 4`** | `0.128` | `6` | peak leaves `b=1`! |
| **`C7_d4_M85_l2`** | 85 | `3.036` | `4.768` (`0.056`) | **`1.5800`** | **`0.6445`** | `1, 3` | `0.124` | `6` | **`< s_4(ϑ)` in BOTH `nz_L2/N` & `TV`!** |
| `C7_d4_M92_linf` | 92 | `3.097` | **`4.142`** (`0.045`) | `1.8538` | `0.7757` | **`2, 4`** | `0.104` | `6` | peak leaves `b=1`! |
| `C7_d4_M92_l2` | 92 | `3.097` | `4.914` (`0.053`) | **`1.6402`** | `0.6855` | `1, 1` | `0.110` | `8` | `1.022× s_4(ϑ)` |
| `C7_d4_M96_linf` | 96 | `3.130` | **`4.358`** (`0.045`) | `1.8847` | `0.7828` | `1, 3` | `0.092` | `5` | `TV < s_4(ϑ)` |
| `C7_d4_M96_l2` | 96 | `3.130` | `6.063` (`0.063`) | **`1.6981`** | `0.7109` | `1, 2` | `0.087` | `7` | `1.058× s_4(ϑ)` |
| `C7_d4_M100_linf` | 100 | `3.162` | **`4.910`** (`0.049`) | `1.9919` | `0.8111` | `1, 3` | `0.081` | `7` | `10.3×` flatter than `M108` |
| `C7_d4_M100_l2` | 100 | `3.162` | `6.001` (`0.060`) | **`1.8191`** | `0.7439` | `1, 3` | `0.083` | `9` | `TV < s_4(ϑ)` |
| `C7_d4_M101_linf` | 101 | `3.170` | **`5.071`** (`0.050`) | `2.0783` | `0.8322` | `1, 3` | `0.073` | `9` | unseeded |
| `C7_d4_M102_linf` | 102 | `3.178` | **`5.885`** (`0.058`) | `2.2329` | `0.8649` | `1, 2` | `0.069` | `9` | `cap:10` + polish |
| `C7_d4_M103_linf` | 103 | `3.186` | **`8.844`** (`0.086`) | **`2.2006`** | `0.8318` | `1, 3` | `0.061` | `6` | `cap:10` + polish |
| **`C7_d4_M104_linf`** | **104** | **`3.193`** | **`12.977`** (`0.125`) | **`2.3232`** | **`0.8322`** | `1, 3` | `0.076` | **`6`** | **breaks trap (`48.05 → 12.98`)!** |
| `C7_d4_M104_seed_trap` | 104 | `3.193` | `48.051` (`0.462`) | `14.5411` | `1.2482` | `1, 3` | `0.079` | `0` | trapped in `d4_M108` basin |
| `C7_d4_M108_seed` | 108 | `3.224` | `50.619` (`0.469`) | `16.5738` | `1.3099` | `1, 3` | `0.069` | `0` | unseeded SA `min_conf=4..7` |

### 2.3 `C_7^5` Pareto Frontier (`s_5(ϑ)`: `max_nz = 1.841`, `nz_L2/N = 1.5986`, `TV = 0.7927`)

| Witness | $M$ | $\rho$ | `max_nz` (`÷M`) | `nz_L2/N` | `TV_nz` | `peak_b, w_H` | `b_0` | `min_fib` | Note |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| `C7_d5_M260_linf` | 260 | `3.041` | **`5.796`** (`0.022`) | `1.9914` | `0.7595` | **`2, 4`** | `0.100` | `25` | peak leaves `b=1`, `TV < s_5` |
| `C7_d5_M260_l2` | 260 | `3.041` | `7.643` (`0.029`) | **`1.8852`** | **`0.7236`** | `1, 3` | `0.102` | `24` | `1.179× s_5(ϑ)` |
| `C7_d5_M280_cap12` | 280 | `3.086` | **`9.884`** (`0.035`) | `2.1774` | `0.7779` | `1, 2` | `0.086` | `24` | `TV < s_5(ϑ)` |
| **`C7_d5_M300_cap25`** | **300** | **`3.129`** | **`15.802`** (`0.053`) | **`2.2656`** | **`0.7984`** | `1, 2` | `0.074` | **`22`** | **breaks trap (`132.34 → 15.80`)!** |
| `C7_d5_M300_seed_trap` | 300 | `3.129` | `132.340` (`0.441`) | `26.3210` | `1.1688` | `1, 4` | `0.083` | `0` | trapped in `d5_M367` basin |
| `C7_d5_M330_seed_trap` | 330 | `3.189` | `149.204` (`0.452`) | `32.5975` | `1.2621` | `1, 4` | `0.072` | `0` | unseeded SA `min_conf=25` |
| `C7_d5_M350_seed_trap` | 350 | `3.227` | `156.809` (`0.448`) | `37.3366` | `1.3338` | `1, 4` | `0.066` | `0` | unseeded SA `min_conf=54` |
| `C7_d5_M367_seed` | 367 | `3.258` | `166.751` (`0.454`) | `41.5393` | `1.3953` | `1, 4` | `0.060` | `0` | champion |

### Hard-Cap Basin-Trap Diagnostic (`EXACT_NUMERICAL`)
- Seeded SA trapped `d4_M104` at `48.051` and `d5_M300` at `132.340`. Switching to unseeded `cap:X` **collapsed both immediately** (`12.977` and `15.802`, with **zero empty fibers**).
- At `d4 M = 105..108` and `d5 M = 310..350`, unseeded SA failed to reach `0` conflicts at *every* cap (including unconstrained `linf`!): `d4 M=105 → min_conf=1`, `M=106 → 3`, `M=107 → 4`, `M=108 → 4..7`; `d5 M=310 → 4`, `M=330 → 25`, `M=350 → 54`. Thus our data **refute** any universal `b = 1` spike for `ρ ≤ 3.193` (`d=4`) / `ρ ≤ 3.129` (`d=5`), while leaving the ultra-dense regime `ρ ∈ [3.20, 3.318]` strictly **`OPEN`** (and NOT falsely claiming a rigidity wall where SA simply fails to find `M = 108` unseeded).

---

## 3. Goal C: Exact Bohr-Slice & Fiber-Pair Inequality Results (`PROVED`)

1. **1D coordinate slices (`s_a + s_{a+1} ≤ α_{d-1}`):** Uniform `s_a = M/7` (`p̂ = 0`) is feasible whenever `M/α_{d-1} ≤ 3.5` (strictly satisfied at `ϑ(C_7) = 3.3177`).
2. **2D Bohr slices (`ξ = (1, 3)`):** Exact induced subgraphs $C_7^2[S_A]$ for contiguous `A` have:
   - `L = 1` (`|V|=7, |E|=0`): `α = 7`, uniform cap `ρ² ≤ 49.00`.
   - `L = 2` (`|V|=14, |E|=7`, matching `7 K_2`): `α = 7`, uniform cap `ρ² ≤ 24.50`.
   - `L = 3` (`|V|=21, |E|=21`, 2-regular): `α = 10 = α(C_7^2)`, uniform cap `ρ² ≤ 23.33` (all strictly exceed `ϑ² = 11.01`).
   Hence 1D and 2D Bohr-slice upper bounds **cannot** force $\hat{p}(\xi) > 0$.
3. **Exact contiguous zero-fiber convex-hull theorem on `Z_7`:** If `s_a` is supported on `m` contiguous residues mod 7, then `0 ∉ conv{ω^0, ..., ω^{m-1}}` iff `m ≤ 4`, forcing exact sharp bounds:
   - **`m = 3`:** $\hat{p}(\xi)/M \ge \cos^2(2\pi/7) = \mathbf{0.388740}$
   - **`m = 4`:** $\hat{p}(\xi)/M \ge \cos^2(3\pi/7) = \mathbf{0.049516}$
   - **`m ≥ 5`:** exact minimum is **`0.000000`**.
4. **Takeaway for Program Alpha:** The `0.42·M` `b = 1` spike observed across `d4_M108..d8_M12143` is **completely absent** in verified high-density flat codes up to `M = 104` at `d = 4` (`96.26%` of `ϑ`) and `M = 300` at `d = 5` (`94.32%` of `ϑ`), and even at exact `Θ(C_5)^4 = 25` the keyed-flat `1.00·M` spike collapses to `0.36·M`. Proving *either* that a genuine `ρ → ϑ(C_7)` code forces a super-constant `max_{b=1} p̂(ξ)` / `nz_L2/N` (beyond `s_d(ϑ)`'s `1.8412` / `1^+`), *or* constructing a flat `ρ > 3.25` family, remains the decisive **`OPEN`** frontier.
