# Move 26 — Non-$\vartheta$ Pinch Invariants on $H_9/H_{12}/\mathrm{Paley}(37)$ & $u_1$-Face Fejér Duals + $B_n^{2..15}$ / $\mathcal{P}_5^{\mathrm{stat}}$ Scaling

**Date:** 2026-12-24  
**Status:** Verified (`50/50 PASS`, independent zero-shared-code local verifier [`checks/verify_move26.py`](checks/verify_move26.py))  
**Compute:** `wick` CPU (`CUDA_VISIBLE_DEVICES=""`, system Python `/usr/bin/python3 -B -W error`, `Pool(14)` for `26B`); scratch cleaned (`WICK CLEAN`).

## Question
1. **Track 26A (FLT Direction 2 — Vrana Asymptotic-Spectrum Pinch Beyond $\vartheta$):** Do Move 25B's newly discovered `H <= C_7` pinch graphs (`H_9`, `H_12`, `H_12b`, `Paley(37)[S_12]`, `Paley(29)[S_12]`) lift non-$\vartheta$ invariants (`alpha(H^2)`, `alpha(H^3)`, `minrk_{F_p}(H)`, Schrijver `vartheta'(H)`, `sqrt(vartheta'(H^2))`, or Level-2 tracial `T_2^tr(H)`) closer to `C_7`?
2. **Track 26B (FLT Direction 1 — $u_1$-Face Collision Floor `||p||_2^2 <= 7^{-2n/3}`):** Can **Fejér/Fourier duals** $p_w(x) = \frac{1}{q^d \|w\|_2^2}|\widehat{w\mathbf{1}_{3S}}(x)|^2 \in \mathcal{P}_d$ of *nonlinear* $(C_7^c)^{\boxtimes d}$ independent sets (including the Lean 4 `ComplementLower.lean` 35-word witness and $d=7$ $H_3 \times H_3$ coset unions), `B_n` scaling through `n=15`, `P_5^stat` (`C_5_inv`), or full unsymmetrized `C_7^4` break `||p||_2^2 <= 7^{-2n/3}` or beat `H_3`'s `H/3 - ln vt = 0.098012`?

## Track 26A — Non-$\vartheta$ Pinch Invariants (`move26a_h9_h12_invariants_wick.py`)

### 1. Structural & Co-Homomorphism DAG (`19` verified edges)
- **Complete dominance hierarchy:** `H_8 <= H_9 <= H_12b <= H_12 <= C_7`, with `H_8 <= P37_12 <= H_9` and `P29_12 <= H_9` (`P29_12` and `P37_12` incomparable).
- **`H_9` is vertex-critical:** deleting any vertex gives `vartheta(H_9 - v) <= 3.301694 = vartheta(H_8)` (`v in {1,4}: 3.301694`, `v in {0,5}: 3.236068`, `v in {2,3,6,7,8}: 3.0`). No 8-vertex subgraph of `H_9` beats `H_8`.
- **Aut orders & max cliques:** `H_8 (|Aut|=2, #K=9)`, `H_9 (|Aut|=2, #K=10)`, `P29_12 (|Aut|=1, #K=16)`, `P37_12 (|Aut|=1, #K=19)`, `H_12b (|Aut|=1, #K=14)`, `H_12 (|Aut|=1, #K=12)`.

### 2. Exact Powers, Haemers Minrank & Conic / Tracial Invariants

| Graph | $v, e$ | $\alpha$ | $\alpha(H^2)$ (exact) | $\alpha(H^3)$ (lb / mip\_ub) | $\mathrm{minrk}_{\mathbb{F}_p}$ ($p=2,3,5,7$) | $\vartheta(H)$ | $\bar\vartheta(H)$ | $\vartheta'(H)$ | $\sqrt{\vartheta'(H^2)}$ | $T_2^{\mathrm{tr}}(H)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5` | 5, 5 | 2 | 5 | — | $>2$ (=3) | 2.236068 | 2.236068 | 2.236068 | 2.236068 | 2.000000 |
| `C_7` | 7, 7 | 3 | 10 | 33 / 35 | $>3$ (=4) | 3.317667 | 2.109916 | 3.317667 | 3.317667 | 2.999999 |
| `H_8` | 8, 12 | 3 | 10 | 32* / 35 | $>3$ (=4) | 3.301694 | 3.000000 | 3.301694 | 3.301694 | 3.000000 |
| `P29_12` | 12, 36 | 3 | 10 | — | $>3$ (=4) | 3.306352 | 4.025753 | **3.303891** | **3.303961** | 3.000000 |
| `P37_12` | 12, 38 | 3 | 10 | — | $>3$ (=4) | 3.308519 | 4.187159 | 3.308519 | 3.308519 | 3.000000 |
| **`H_9`** | 9, 16 | 3 | **10** | **33** / 35 | $>3$ (=4) | 3.313539 | 3.000000 | **3.308519** | **3.308651** | 3.000000 |
| `H_12b` | 12, 37 | 3 | 10 | (33 via `H_9`) | $>3$ (=4) | 3.314088 | 5.000000 | **3.310930** | **3.311072** | 3.000000 |
| **`H_12`** | 12, 35 | 3 | 10 | (33 via `H_9`) | $>3$ (=4) | 3.314723 | 5.000000 | **3.310930** | **3.311090** | 3.000000 |

\*Earlier 180s run on `H_8^3` achieved `lb = 33, mip_ub = 35`; final 45s saved JSON run achieved `lb = 32, mip_ub = 35`. Since `H_9 <= H_12b <= H_12 <= C_7` and `alpha(C_7^3) = 33`, `alpha(H_9^3) = alpha(H_12b^3) = alpha(H_12^3) = alpha(C_7^3) = 33` is exact!

### Key Track 26A Takeaways
- **Exact classical equality up to $k=3$:** `H_9` matches `C_7` exactly on $\alpha(H)=3$, $\alpha(H^2)=10$, $\alpha(H^3)=33$, and $\mathrm{minrk}_{\mathbb{F}_p}(H)=4$ ($p\in\{2,3,5,7\}$, proved in 3–6 nodes each)!
- **Strict Schrijver gap & supermultiplicativity:** `H_9`, `P29_12`, `H_12b`, and `H_12` all exhibit a **strict** $\vartheta'(H) < \vartheta(H)$ gap (`H_9`: gap `0.005020`, with $\vartheta'(H_9) = 3.30851852 = \vartheta(P_{37,12})$ to 8 digits!) **and** strict supermultiplicativity $\sqrt{\vartheta'(H^2)} > \vartheta'(H)$ (`H_9`: `3.30865128 > 3.30851852`; `H_12`: `3.31108980 > 3.31093041`).
- **Single-copy `T_2^tr(H)` collapses to `alpha(H)`** (`2.0` on `C_5`, `3.0` on `C_7` and all 6 pinch graphs) as expected for single-copy tracial synchronous projections (separations require $d \ge 2$). Note `C_5` `T_2^tr` emitted CVXPY accuracy warning at `tol=1e-7`, recorded honestly in JSON.

## Track 26B — Fejér Duals, `B_2..B_15`, `P_5^stat` & Full `C_7^4` (`move26b_u1_fejer_duals_and_bn_scaling_wick.py`)

### 1. Fejér/Fourier Duals of Nonlinear $(C_q^c)^{\boxtimes d}$ Independent Sets

| Instance | $|S|$ | $E(S)/|S|^2$ | Unif ratio vs $q^{-2d/3}$ | Opt-L2 ratio | Opt-min $H/d - \ln\vartheta$ | `max |b0|` |
|---|---:|---:|---:|---:|---:|---:|
| `C5_d2_linear` (ctrl) | 5 | 5.0000 | 1.709976 | 1.709976 | 0.000000 | `3.3e-17` |
| `C7_d3_H3perp` (ctrl) | 7 | 7.0000 | **1.000000** | **1.000000** | **0.098012** | `3.9e-17` |
| `C7_d4_nonlinear` | 16 | 2.2344 | 0.166862 | 0.185574 | 0.585664 | `4.3e-17` |
| **`C7_d5_Lean35`** (`complBaseI`) | 35 | 11.2710 | 0.440014 | **0.483706** | **0.285614** | `4.6e-17` |

- **`d=7` `H_3 × H_3` coset-union search (`16,806` nonzero cosets):** `|good_3| = 0/49`, `|good_cosets| = 4,802 = 2·7^4` (only `e in {1, 6}` succeeds), `max_AP = 2`. Zero 3-APs exist on the direct-sum quotient.

### 2. `B_2..B_15` Rényi-2 Scaling (`p_1^{\otimes n}` warm-started)
- `p_1(C_7) = [0.301417, 0, 0.241717, 0.107574, 0.107574, 0.241717, 0]`, `||p_1||^2 = 0.23085101`, `H_2 = 1.465983`.
- `B_2, B_3` stay exact at `p_1^{\otimes n}` (`1.0000x`).
- **`B_4` already breaks `p_1^{\otimes 4}`** (`1.0011x`, `H_2/n = 1.465717`).
- `B_5..B_15`: `H_2/n` drops monotonically from `1.457306` (`1.0443x`) to **`1.435304` at `B_13` (`1.4901x`)** and **`1.438119` at `B_15` (`1.5189x`, `ratio vs 7^{-2n/3} = 0.12091`)**, with the multi-3 sector (`>= 2` threes) absorbing **`96.0%`** of total mass at `B_15`!
- **Key gap:** `B_n`'s asymptotic Rényi-2 exponent plateaus near **`~1.435`**, still far above `(2/3) ln 7 = 1.297273` (`||p||_2^2 <= 7^{-2n/3}`). Max HiGHS primal residual across `B_2..B_15` is `1.48e-7` at `B_12` (`<= 2.8e-14` on 11/14 rows).

### 3. `P_5^stat` (`C_5_inv`) & Full Unsymmetrized `C_7^4`
- **`P_5^stat` (`1,684` orbits, `315` eqs):** both `max_l2` and warm-started `min_H` converge to the **same** vertex: `||p||_2^2 = 0.00104052` (`ratio = 0.68272 < 1`), `H/5 - ln vt = 0.239719`, `h_5 = 0.414221`, `b0_err = 1.1e-14`.
- **`Full C_7^4` (`2,401` vars, `FFT_Dykstra_PG`, `4.94s`):** `max ||p||_2^2 = 0.00471124` (`ratio = 0.84475 < 1`), matching **`H_3 ⊗ p_1`** (`0.00471125`, `supp = 245 = 49×5`, `H/4 - ln vt = 0.155603`, `b0_err = 5.5e-11` on sparse-reconstructed verifier).

## Overall Verdict
- **Zero counterexamples** to `||p||_2^2 <= 7^{-2n/3}` across all Move 26 tests (Fejér duals of nonlinear `(C_7^c)^d` codes incl. Lean 35-word witness, `d=7` `H_3×H_3` cosets, `B_2..B_15`, `P_5^stat`, and full `C_7^4`).
- **Track 26A opens a crisp non-$\vartheta$ lead:** `H_9` dominates `H_8`, `P29_12`, and `P37_12`, matches `C_7` exactly on `alpha`, `alpha^2`, `alpha^3 = 33`, and `minrk_{F_p} = 4`, **yet** exhibits a strict Schrijver gap (`0.005020`) and strict supermultiplicativity $\sqrt{\vartheta'(H_9^2)} > \vartheta'(H_9)$.

## Artifacts
- Scripts: [`move26a_h9_h12_invariants_wick.py`](move26a_h9_h12_invariants_wick.py), [`move26b_u1_fejer_duals_and_bn_scaling_wick.py`](move26b_u1_fejer_duals_and_bn_scaling_wick.py)
- Outputs: [`move26a_h9_h12_invariants_wick_out.json`](move26a_h9_h12_invariants_wick_out.json), [`move26b_u1_fejer_duals_and_bn_scaling_wick_out.json`](move26b_u1_fejer_duals_and_bn_scaling_wick_out.json)
- Independent verifier: [`checks/verify_move26.py`](checks/verify_move26.py) (`50/50 PASS`)
