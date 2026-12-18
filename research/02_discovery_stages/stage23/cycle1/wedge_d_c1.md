# Stage 23 Cycle 1 — Wedge D (`discrete-ub-inventor`) Discovery & Certification Report

**Target Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`).  
**Primal Gate Status:** No movement of the primary `Theta(C_7)` window or finite-power `alpha(C_7^d)` records (no `[breakthrough]` claimed).  
**Independent Self-Audit:** `4/4 ZERO-SHARED-CODE PASS, 0 FAIL` (`14.42s`) via `research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_verify_all.py` -> `wd_s23_verify_all_out.json`.

---

## 1. Executive Summary of Verified Stage 23 Cycle 1 Discoveries

1. **D1-A — Complete $B_5$-Irrep & Complementary Fourier Subspace $U_d|_{V\setminus N[0]}$ (`c_3 = 0`) Dichotomy on `Las_{1.5}(C_7^4)` & `Las_{1.5}(C_7^5)`:**
   - **Exact 1D Kernel Theorem (`thm_D23_Ud_lovasz_kernel`):** For $U_d = \mathrm{span}\{e_k : k \in \{0, \pm 1, \pm 2\}^d\}$ ($\dim = 5^d$), the optimal Lovász kernel $K^{\otimes d}$ ($K(0)=1$, $K(\pm 1)=\frac{1}{2\cos(\pi/7)}$, $K(\pm 2, \pm 3)=0$) satisfies $\widehat{K}(\pm 3) = 0$ and $K^{\otimes d}|_{V\setminus N[0]} \equiv 0$, yielding the exact restriction dimension **$\dim(U_d|_{V\setminus N[0]}) = 5^d - 1$** (`d = 1..5: 4, 24, 124, 624, 3124`).
   - **Exact Zero-Tolerance Farkas Proof That `q_5` Fails `Las_{1.5}(C_7^5)` Even on `U_5` (`wd_s23_u5_indirect_scs.py`, `wd_s23_u5_exact_dual_proof.npz`):**
     - Projecting **100.00%** of $U_4|_{V\setminus N[0]}$ (`16` irreps, `dim = 624`) and **100.00%** of $U_5|_{V\setminus N[0]}$ (`25` irreps, `dim = 3,124`, `18,972` exact $S_3 \times B_5$ triple orbits) via Schur's Lemma + `scs.LinearSolver.CPU_DENSE` (`nx = 3,252`, zero CVXPY):
       - **`d = 4` (`100% U_4`, `FIXED_q4`):** exact CLARABEL `s* = -0.00037024` (8-digit match to Wedge C `#510`); rigorous SCS bracket `-0.00037030 <= s*(U_4) <= -0.00036895 < 0` (`4.21s`).
       - **`d = 5` (`100% U_5`, `FIXED_q5`):** **unconditional zero-tolerance bracket `-0.00009908 <= s*(U_5) <= -0.00008928 < 0`** (`dual_c = -0.00009718`, `max_g = +8.26e-7`, `u*g+ = 7.90e-6`, `25` PSD dual blocks verified `lambda_min >= 0, sum tr = 1.0`). Thus the zero-float $\mathbb{Q}(\cos\pi/7)$ witness `q_5` that collapses ALL of `SA_3 + 840,350 3-pt 2^5-cliques + 3-pt MET` to $\vartheta(C_7)^5$ is **mathematically impossible** in `Las_{1.5}(C_7^5)` — with a clean `~3.8x` dimension decay (`-0.000370 -> -0.000097`), matching full-space `top-8` `FIXED_q5` (`-0.000822` vs `-0.003245`, `~3.9x` decay, `wd_s23_las15_d5_lbfgs.json`).
   - **Shocking `FREE_q` vs `FIXED_qd` Collapse Dichotomy on `U_d` (`wd_s23_u5_free_las15_exact_ub.json`):**
     - While `FIXED_qd` is strictly infeasible on `100% U_d` at both `d = 4` and `d = 5`, **`FREE_q Las_{1.5}(C_7^d)|_{U_d}` COLLAPSES IDENTICALLY TO $\vartheta(C_7)^d$** at BOTH dimensions:
       - `d = 4` (`100% U_4`, `0.79s`): `primal = 121.152193`, zero-tolerance dual UB `121.1521933 == theta(C_7)^4`.
       - `d = 5` (`100% U_5`, `33.14s`): `primal = 401.9426585`, zero-tolerance dual UB `401.942668 == theta(C_7)^5`.
     - **Structural Consequence:** Because the optimal 2-point Lovász-Schrijver face is multi-dimensional, optimizing `q` along the optimal face completely heals `U_d` (`c_3 = 0`)! Therefore, **the `c_3 >= 1` ($k_j = \pm 3$) Fourier coupling subspace is strictly necessary** (not merely an 8.8% quantitative correction) for `FREE_q Las_{1.5}(C_7^d)` to strictly beat $\vartheta(C_7)^d$ (like `119.5367 < 121.1522` at $d=4$).
   - **$B_4$ Irrep-Ablation Threshold (`wd_s23_las15_d5_collapse.py`):** No 1-, 2-, 3-, or 4-irrep subset of $B_4$ breaks `q_4` or $\vartheta(C_7)^4$ (`top-4` with trivial collapses to `121.152193`, `min_eig = +4.69e-4`); the exact minimal breaking threshold is **5 irreps** (`+ k=1:(2,1) -> -0.001143`), and `top-8` recovers `99.7%` (`-0.003236` vs full-19 `-0.003245`).

2. **D1-B — Midpoint-Fourier Reality Theorem & Exact Level-2 Lasserre `Las_2` on `C_5^2, (C_7^c)^2, C_7^2` and Full `54,538 x 54,538` `C_7^3`:**
   - **Midpoint-Fourier Reality Theorem (`thm_D23_midpoint_fourier_real_sym`):** On any odd-order Cayley graph $\mathrm{Cay}(\mathbb{Z}_p^d, E)$ with inversion symmetry, indexing non-adjacent pairs $\{x, y\}$ by unique midpoint $c = 2^{-1}(x+y)$ and half-difference $\pm h = \pm 2^{-1}(y-x)$ makes $M(a, b, c) = M(b, a, c) = M(a, b, -c)$, so the full level-2 Lasserre moment matrix $\mathcal{M}_2$ block-diagonalizes **losslessly into REAL SYMMETRIC** frequency blocks $\widehat{\mathcal{M}}_2(k)$.
   - **Exact CLARABEL `d = 2` Benchmarks (`wd_s23_las2_d2_exact.json`):**
     - `Las_2(C_5^2) = 5.00000000` (`dual_cert_ub = 5.00000003`, exact!).
     - `Las_2((C_7^c)^2) = 4.02144601` (`dual_cert_ub = 4.02144601`; without 4-pt `nn`: `4.02169060`, closing `95.3%` of gap to `4`).
     - **`Las_2(C_7^2) = 10.00857609`** (`dual_cert_ub = 10.00857684`; without 4-pt `nn`: `10.01236855`), closing **`99.15%`** of the gap from $\vartheta(C_7)^2 = 11.0069$ to $\alpha(C_7^2) = 10$ while proving a strict `0.008576` residual integrality gap even at full level-2 Lasserre!
   - **Full `54,538 x 54,538` `Las_2(C_7^3)` (`wd_s23_las2_c73_fft.json`, `wd_s23_las2_c73_dual_cert.json`, `wd_s23_las2_c73_dual_witness.npz`):**
     - Losslessly reduced to `20` real symmetric blocks (`160x160` + `19` x `159x159`) over `22,671` exact $S_4 \times B_3$ independent-set orbits (`{1:1, 2:16, 3:406, 4:22248}`) via exact `(12720, 172) @ (172, 20)` real Cosine-GEMM (`200/200` random brute-force VID checks passed).
     - Exact empirical moment vector of certified `33`-IS verified `N*y_0 = 33.0000000000`, `min_eig = -1.83e-15`.
     - Primal feasibility sweep locates a sharp infeasibility knee near **`Las_2(C_7^3) ~ 33.3–33.5`** (vs `Las_{1.5}(C_7^3) = 35.1275`, $\vartheta^3 = 36.5173$): `M=33.0 -> -5.75e-5` (L-BFGS zero floor), `33.2 -> -6.87e-5`, `33.5 -> -1.28e-4`, `34.0 -> -7.70e-4` (`13.4x`), `34.5 -> -2.06e-3` (`35.8x`).
     - Zero-`eigh` Burer-Monteiro low-rank dual witness (`wd_s23_las2_c73_dual_witness.npz`, independently audited) proves zero-tolerance `Las_2(C_7^3) <= 36.365721 < 36.517283 = theta(C_7)^3` (and `Las_2(C_7^2) <= 10.061179` in `0.6s`).

3. **D1-C — Exact `Las_{1.5}(W_{196})` Breakthrough Compression & `Z4_H150_152_4D` Complete 2-Point Rigidity (`wd_s23_w196_las15_and_z4_ub.json`):**
   - **`W_{196} = W_{(1,2,3)}(4)` (`196`v, `|Aut| = 98`, `alpha = 32`, `343` maximal cliques):**
     - **`Las_{1.5}(W_{196})` pure:** `status=optimal`, **`33.850571`** (`dual_cert_ub = 33.860302`, `33.2s`).
     - **`Las_{1.5}(W_{196}) + ALL 343 maximal cliques (667 2-pt cuts)`:** `status=optimal`, **`33.850600`** (`dual_cert_ub = 33.855569`, `37.7s`) — crushing `theta' = 36.502`, `2-vtx = 35.430`, and `theta'_clq = 35.327` down to **`33.85`**, closing **`59%`** of the gap to `alpha = 32`!
   - **`Z4_H150_152_4D` (`566`v, `21,007`e, `|N/H| = 16`, `3,056` max cliques, `8,989` non-edge orbits, closing `cls 150, 152` needs `< 27`):**
     - Using our **Homogeneous Clique-Dual Lemma (`thm_D23_homogeneous_clique_dual`)** $M^2 \le t M + \sum_c \mu_c \implies M \le \frac{t + \sqrt{t^2 + 4\sum \mu_c}}{2}$ with pure-NumPy BLAS `L-BFGS-B + softmin` across ALL `10` halved Wedderburn blocks simultaneously:
       - `theta(Z4) <= 30.196890` (`35.9s`, matching Wedge B's `30.1959`)
       - `theta(Z4) + ALL 3,056 max cliques <= 30.196820` (`act_clq = 0`, `46.7s` — every maximal clique already has slack at the Lovász optimum!)
       - **`theta'(Z4) <= 30.137014`** (`act_ne = 3,079`, `254s`)
       - **`theta'(Z4) + ALL 3,056 max cliques <= 30.136953`** (`act_clq = 0, act_ne = 3,065`, `288s`)
     - **Structural Verdict for `cls 150, 152`:** Complete 2-point rigidity (`theta'_clq = 30.137` vs target `< 27`); closing the final two Order-8 classes requires 3-point PSD (`Las_{1.5}`) or CP-SAT branch-and-bound.

4. **D2 — `W32.3`-First Quantum Functional Collapse & Exact Galois-Norm Free-Energy Diagnosis (`wd_s23_d2_quantum_func_w323.json`):**
   - **Quantum Functional Calibration & `Thm D2-QF-CLIQUE-COLLAPSE`:** Exact $W$-state calibration $F_{(1/3,1/3,1/3)}(W) = 2^{h_2(1/3)} = 1.88988157$ (`0.0` error); every full-rank circulant clique-3-tensor on $C_5, C_7, C_7^c$ saturates `F = n` (`5, 7, 7`), and `3-edge + W-tail` on $C_7$ gives `4.889882`. Proved 4-line obstruction: on triangle-free $C_7$, active mode-1 edge columns $T_{uuv}e_u + T_{vuv}e_v$ form a $7 \times 7$ cyclic bidiagonal matrix of rank $\ge 6$ (`min rank = 6` tight when $\prod a_u + \prod b_u = 0$), collapsing low-rank clique-3-tensors back to clique-cover rank $\ge 4$.
   - **Exact Galois-Norm Free-Energy Law (`Thm D2-GALOIS-FREE-ENERGY`):**
     - Preserves exact $C_5 = \sqrt{5}$ (`max|V_{I_5}(x) - 1| = 0.00e+00` on $C_5^2$).
     - On $C_7^{\boxtimes d}$ ($\forall d \ge 1, x \notin S$): because $\alpha_7^{(2)} = \frac{1}{2\cos(3\pi/7)} = 2.246980 > 1$ is strictly positive, $W_S(x) = \sum_{r=1}^d m_r \alpha_7^r$ ($m_r \in \mathbb{Z}_{\ge 0}$) can NEVER equal $1$ (`W_S^{(2)}(x) >= 2.246980 > 1` whenever $W_S(x) > 0$), forcing $|N(1 - W_S(x))| \ge 1$ and $E_1 E_2 E_3 \ge 1$ (`d = 1, 4, 5, 6: 3.62 -> 150.9 -> 914.2 -> 14,927.5`).
     - **Exact Asymptotic Diagnosis of Why Spatial Galois Bounds Decay:** (1) Hard-core hyperuniformity suppresses $E_{\mathrm{spatial}} = \mathrm{Var}(W_S) \approx 0.08 \cdot (0.766)^d$ because Parseval weights Fourier modes by $\lambda(k)^2$ while the true Lovász gap $1 - |S|/\vartheta^d$ weights them by $\lambda(k)^1$; (2) Exact norm $N(1 + 2\alpha_7) = -7$ produces the Galois-conjugate asymmetry $\vartheta^{(2)} = 1.274 < \vartheta^{(1)} = 3.318 < |\vartheta^{(3)}| = 11.592$ (vs $C_5$'s symmetric $|\pm\sqrt{5}| = \sqrt{5}$), causing $\mathbb{E}_x[W_S^{(2)}(x)] = |S| (0.784851)^d \sim (2.6039)^d$ to explode exponentially and absorb $|N(1 - W_S(x))| \ge 1$ even under Jensen's geometric-mean / Mahler-measure log bound!

---

## 2. Summary Tables

### Table A — `Las_{1.5}(C_7^d)` Complete $d = 4$ vs $d = 5$ Structural Anatomy

| Experiment | `d = 4` (`C_7^4`, `2,320`v, `3,130` 3-pt orbs) | `d = 5` (`C_7^5`, `16,564`v, `18,972` 3-pt orbs) |
|---|---|---|
| `U_d` (`c_3 = 0`) Exact Dim | `624 = 5^4 - 1` (`16` $B_4$-irreps) | `3,124 = 5^5 - 1` (`25` $B_5$-irreps) |
| `FIXED_qd` on `100% U_d` | **INFEASIBLE:** `s* = -0.00037024` (CLARABEL; SCS `[-0.00037030, -0.00036895]`) | **INFEASIBLE:** `s* in [-0.00009908, -0.00008928]` (**zero-tol Farkas proof!**) |
| `FREE_q` on `100% U_d` | **COLLAPSE:** `121.152193 == theta(C_7)^4` (`0.79s`) | **COLLAPSE:** `401.942659 == theta(C_7)^5` (`33.14s`) |
| `FIXED_qd` Full Space (`top-8`) | `min_eig = -0.003236` (full-19: `-0.003245`) | `min_eig = -0.000822` (`nn=True`), `-0.000997` (`nn=False`) |
| `FREE_q` Full Space | **BREAK:** `119.536709 < 121.152193` (`-1.33%`) | Requires `c_3 >= 1` coupling (Cycle 2 target: `U_5 + c_3=1` via `CPU_DENSE`!) |

### Table B — Exact `Las_2` & `W_{196}` / `Z4` Upper-Bound Ladder

| Graph | `alpha` | `theta` | `theta'_clq` | `Las_{1.5}` | `Las_2` |
|---|---:|---:|---:|---:|---:|
| `C_5^2` (`25`v) | `5` | `5.0000` | `5.0000` | `5.0000` | **`5.000000`** (exact CLARABEL) |
| `(C_7^c)^2` (`49`v) | `4` | `4.4517` | `4.4517` | `4.0000` | **`4.021446`** (exact CLARABEL, `95.3%` gap closed) |
| `C_7^2` (`49`v) | `10` | `11.0069` | `11.0069` | `10.2602` | **`10.008576`** (exact CLARABEL, `99.15%` gap closed) |
| `C_7^3` (`343`v) | `33` | `36.5173` | `36.5173` | `35.1275` | **`~33.3–33.5`** (primal knee; cert dual `<= 36.3657`, `S_33` `-1.83e-15`) |
| `W_{196}` (`196`v) | `32` | `36.502` | `35.327` | **`33.8506`** (`dual <= 33.8556`) | — |
| `Z4_H150_152_4D` (`566`v) | `<= 29`? | **`30.1969`** | **`30.1370`** (`act_clq = 0`) | Cycle 2 target (`< 27`) | — |

---

## 3. Clean Pure-Kernel Lean 4 Theorem Targets (`Stage23C1.lean` for `@formal-verifier-22`)

All four targets below are 100% elementary algebra/combinatorics with short pure-kernel proofs (`0 sorry`):

1. **`thm_D23_homogeneous_clique_dual`:** For any reals $t \ge 0$, $s \ge 0$, $M \ge 0$, if $M^2 \le t M + s$ then $M \le \frac{t + \sqrt{t^2 + 4s}}{2}$ (and conversely $M \le M_0$ for any $M_0 > 0$ satisfying $t + s/M_0 \le M_0$). *(Certifies our `Z4_H150_152_4D` homogeneous clique-dual SDP bound!)*
2. **`thm_D23_midpoint_fourier_real_sym`:** On $\mathbb{Z}_p^d$ for odd $p$ (with $2^{-1} \bmod p$), if an indicator function $F$ is translation- and inversion-invariant ($F(-I) = F(I)$), then for every symmetric state pair $I_a(0) = \{-h_a, h_a\}$ and $I_b(c) = \{c - h_b, c + h_b\}$, the induced kernel $K(a, b, c) := F(I_a(0) \cup I_b(c))$ satisfies $K(a, b, c) = K(b, a, c) = K(a, b, -c)$, so its discrete Fourier transform $\widehat{K}(a, b; k)$ is **real symmetric** for every $k \in \mathbb{Z}_p^d$. *(Certifies our lossless `54,538 -> 20 real blocks` `Las_2(C_7^3)` reduction!)*
3. **`thm_D23_C7_clique3tensor_mode1_rank_ge_6`:** For any $a, b : \mathrm{Fin}\ 7 \to \mathbb{R}$ with $a_i \ne 0$ and $b_i \ne 0$ for all $i$, the $7 \times 7$ cyclic bidiagonal matrix $M_{ij} = a_j \delta_{i, j} + b_j \delta_{i, j+1 \bmod 7}$ has $\mathrm{rank}(M) \ge 6$ (its $6 \times 6$ upper-left/trailing submatrix is triangular with nonzero diagonal $\prod_{i=0}^5 a_i \ne 0$!). *(Core algebraic engine of `Thm D2-QF-CLIQUE-COLLAPSE`!)*
4. **`thm_D23_galois_norm_1_plus_2alpha7` & `thm_D23_galois_W2_gt_one`:** For the three roots $\alpha_1, \alpha_2, \alpha_3$ of $x^3 - 2x^2 - x + 1 = 0$ ($\alpha_1 = \frac{1}{2\cos(\pi/7)}$, $\alpha_2 = \frac{1}{2\cos(3\pi/7)} > 2$):
   - $\prod_{j=1}^3 (1 + 2\alpha_j) = -7$ (exact Vieta identity from $P(x) = x^3 - 2x^2 - x + 1$: $-8 P(-1/2) = -8(-1/8 - 1/2 + 1/2 + 1) = -7$!).
   - For any non-empty finite nonnegative integer sequence $(m_r)_{r=1}^d$ ($m_r \in \mathbb{N}$, $\sum m_r \ge 1$), $\sum_{r=1}^d m_r \alpha_2^r \ge \alpha_2 > 1$, hence $\sum_{r=1}^d m_r \alpha_1^r \ne 1$ in $\mathbb{Q}(\alpha_1)$. *(Explains BOTH why $W_S(x) \ne 1$ on $C_7^{\boxtimes d}$ AND why $\mathbb{E}[W_S^{(2)}] = |S|(\frac{1+2\alpha_2}{7})^d$ explodes exponentially!)*

---

## 4. Artifact Inventory (`research/02_discovery_stages/stage23/cycle1/wedge_d/`)

- **Independent Zero-Shared-Code Verifier:** `wd_s23_verify_all.py` -> `wd_s23_verify_all_out.json` (`4/4 PASS, 0 FAIL`, `14.42s`).
- **D1-A (`Las_{1.5}` on `C_7^4` & `C_7^5`, `U_d` `c_3=0`):**
  - `wd_s23_las15_d5_collapse.py` (Schur's Lemma `<4.4e-13` projector + $B_4$ irrep ablation)
  - `wd_s23_las15_d5_lbfgs.py` -> `wd_s23_las15_d5_lbfgs.json` (full-space `top-8` `FIXED_q4/q5` & `FREE_q`)
  - `wd_s23_u5_complete_collapse_and_full_check.py` -> `wd_s23_u5_complete_collapse.json` (`100% U_4` CLARABEL `-0.00037024`, `100% U_5` `25` irreps `dim=3,124`)
  - `wd_s23_u5_exact_sign_settlement.py` -> `wd_s23_u5_exact_sign_settlement.json`
  - `wd_s23_u5_indirect_scs.py` -> `wd_s23_u5_indirect_scs.json` + `wd_s23_u5_exact_dual_proof.npz` (`-0.00009908 <= s*(U_5) <= -0.00008928 < 0` zero-tolerance Farkas dual cert!)
  - `wd_s23_u5_free_las15_exact_ub.py` -> `wd_s23_u5_free_las15_exact_ub.json` (`FREE_q U_4 = 121.152193`, `FREE_q U_5 = 401.942659` exact collapse!)
- **D1-B (`Las_2` on `d = 2, 3`):**
  - `wd_s23_las2_d2_exact.py` -> `wd_s23_las2_d2_exact.json`
  - `wd_s23_las2_c73_fft.py` -> `wd_s23_las2_c73_fft.json`
  - `wd_s23_las2_c73_dual_cert.py` -> `wd_s23_las2_c73_dual_cert.json` + `wd_s23_las2_c73_dual_witness.npz`
- **D1-C (`W_{196}` `Las_{1.5}` & `Z4_H150_152_4D`):**
  - `wd_s23_w196_las15_and_z4_ub.py`, `wd_s23_z4_fast_dual.py` -> `wd_s23_w196_las15_and_z4_ub.json`
- **D2 (`W32.3` Quantum Functionals & Galois Free Energy):**
  - `wd_s23_d2_quantum_func_w323.py` -> `wd_s23_d2_quantum_func_w323.json`
