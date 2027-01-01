# Move 119 Track 1 — Galois Co-PSD Umbrella ($\sigma_1 \leftrightarrow \sigma_3$) Intertwining & Disjoint-Mode $\mathcal{O}_K$-Integral Obstruction

**Campaign:** Move 119 (`2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5`) · **Certified Corridor (UNCHANGED):** `3.258858884021` (Ocean, `computer-assisted (exact arithmetic)`) `< Θ(C_7) <= 3.3176672073940954` ($\vartheta(C_7)$, `proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Verifier:** [`checks/check_track1.py`](../checks/check_track1.py) (`PASS`, exit `0`, single-threaded `python3 -B -W error`, zero multiprocessing, zero dense matrices `> 500`, zero raw exhaust written).  
**Prior-Art Check:** Ran `scripts/atlas_query.py --search` (`0` hits for `co-PSD umbrella sigma_3 Schur-Hadamard Galois SDP` and `Thm 16.4`) and `scripts/archive_search.py` (`co-PSD`: 3 hits incl. M119 README; `umbrella sigma_3`: 10 hits incl. M118 Track 2 `TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md` and `cycle4_packing.md` `Thm P4-2B`; `Schur-Hadamard`: 10 hits incl. Stage 37; `Thm 16.4`: 10 hits).  
**Closed Bucket & Broken Assumption (One Sentence):** Breaks **M118 Track 2's dual-$M_7$ / single-embedding assumption** (and **`Thm P4-2B`'s pure-$\{0,\pm 3\}$ umbrella relaxation**) by coupling both PSD Galois embeddings $\sigma_1(U_7^{\mathrm{umbrella}})$ (`{0,±3}`) and $\sigma_3(U_7^{\mathrm{umbrella}})$ (`{0,±2}`, `op = 2.862937 < 3.258859 < 3.317667`) via Schur–Hadamard products, exact $\mathcal{O}_K$-traces, minor norms, and Co-PSD SDPs.

---

## Executive Verdict: **`CLOSED`** (for Co-PSD / Schur-Hadamard / `O_K`-Trace / Minor-Product Routes Alone)

Every Co-PSD, Schur–Hadamard, Boolean-Schur operator-cap, Dual-$M_3$, free $K$-valued Co-PSD, Banaszczyk-suppressed $\mathcal{O}_K$-trace, and minor-norm-product relaxation tested here **either collapses mathematically to exact $\vartheta(C_7)^n$** (by a 1-line Schur-product / support proof, confirmed by both `CLARABEL` and `SCS` on $C_7^1, C_7^2, C_7^3$ and $C_5^2$) **or fails asymptotically** because the non-PSD conjugate $\sigma_5(U_7^{\mathrm{umbrella}})$ inflates the algebraic product to `(op1 * op3 * op5) = 110.1020` per coordinate. **Zero corridor movement.**

| Sub-attack | Verdict | Key Finding |
|---|---|---|
| **1. Exact $\mathcal{O}_K$ Algebra & Schur–Hadamard Identities** | `proved (written)`, `checked` | $U_1 U_3 = \frac{\sigma_1(\vartheta_7)\sigma_3(\vartheta_7)}{7} J$ (rank-1, `err=2.22e-16`). Pairwise Schur products give exact Galois row sums $\pm\sigma_j(1+2u) \in \{+0.603875, -5.493959, -2.109916\}$ (product `-7`). **`H_{13} = U_1 \circ U_3` is strictly PSD (`min=0.335126`) with `op_norm = 2.109916 = \vartheta(\overline{C_7})`!** Automatic $C_5$ immunity confirmed (`1` PSD embedding). |
| **2. Disjoint-Mode Gram, Hadamard & Primal Wake Spectra (`I_3..d6_M1120`)** | `checked` | On real optimal witnesses, $\sigma_3$ Gram `op^(1/d)` is **smaller** than $\sigma_1$ (`1.4227–1.4446` vs `1.5488–1.5658`), $H_{13}$ collapses to `1.1331–1.1632` with `97%` effective rank (`355.9/367` on `I_367`), and primal wake $W_3$ has `op^(1/d) = 2.0019–2.0640` (vs dual $M_7$'s `3.84–4.27`) and flat `sv5/sv1 = 0.949–0.976`. |
| **3. Banaszczyk-Suppressed $\mathcal{O}_K$-Trace $T_\xi$ & Minor Norms `|N(D)| >= 1`** | **`CLOSED`** (`proved (written)`, `checked`) | On `I_3, I_10, I_33`, totally positive units $\xi$ produce **strictly PSD, full-rank** integer matrices $T_\xi \in \mathbb{Z}^{M\times M}$ (`lmin = 14306, 14.15, 4.08`). Asymptotically, `rank(T_xi) <= 3*3^n` forces singularity for $n \ge 14$ at `3.258859`, **but** `op1*op3*op5 = 110.1020` (unweighted 3-emb GM `4.7929`, $\sigma_5$-suppressed $\sigma_1\sigma_3$ GM `10.4930`) overwhelms `|N(D)| >= 1` (`I_10` actual `sv_prod^(1/rn) = 2.5023`). |
| **4. Co-PSD Galois SDP (`CLARABEL` + `SCS`), `P_opt`, `B_2 + C_2`, `Dual-M_3`** | **`CLOSED`** (`proved (written)`, `checked`) | **1-line Schur collapse:** $P \succeq 0, U_3 \succeq 0 \implies P \circ U_3^{\otimes n} \succeq 0$ identically; $P_{E}=0 \implies P \circ \sigma_3(M_7)^{\otimes n} = \mathrm{diag}(P) \succeq 0$ identically. **Even ALL valid Boolean-Schur operator caps (`P o K <= op(K)^n diag(P)`) + `P_{ij} <= P_{ii}` / `a_z <= 1` collapse to exact $\vartheta_7^n$** (`3.31766721`, `11.00691570`, `36.51728327`) because `P_opt = (1/7^n) U_1^{\otimes n}` satisfies every single one with positive slack! **`B_2 + C_2` and `p_mix` also pass every single cap.** |

---

## Calibration & Hygiene (`checked`)

- `calibration_suite.py`: `selftest = PASS`, `W32.3 = PASS`, Haemers $G_{27}$ exact rational rank `= 7`.
- Verified independent sets: `I_3, I_3^2, I_3^3, I_3^4, I_10, I_33, I_108, I_367, d6_1109, d6_M1120` (all $C_7$) + `C5_2, C5_4_KF` ($C_5$).
- `CLARABEL` and `SCS` agreed to `1e-7` on every SDP; `d=6` (`M=1109, 1120`) used separable 1D FFT + 45-step reorthogonalized Lanczos (zero dense matrices `> 500`).

---

## Part 1 — Exact $\mathcal{O}_K$ Algebra, Disjoint-Mode Identities & $C_5$ Immunity (`proved (written)`, `checked`)

Let $c = 2\cos(\pi/7)$ with minimal polynomial $c^3 - c^2 - 2c + 1 = 0$ ($\operatorname{disc} = 49$), $\mathcal{O}_K = \mathbb{Z}[c]$, fundamental units $\varepsilon_1 = c$ ($N = -1$) and $\varepsilon_2 = c - 1$ ($N = +1$). For $U_7^{\mathrm{umbrella}} = I + d_2 A_2 + d_3 A_3$ ($d_2 = c - 1$, $d_3 = 2c - c^2$):

| Embedding | $c$ | $u = 1/c$ | $d_2$ | $d_3$ | Fourier eigs `m=0..6` | Nonzero modes | PSD | `op_norm` |
|---|---:|---:|---:|---:|---|---|:---:|---:|
| **$\sigma_1$** | `1.80193774` | `0.55495813` | `0.80193774` | `0.35689587` | `[3.317667, 0, 0, 1.841166, 1.841166, 0, 0]` | `{0, ±3}` | `true` | `3.317667` |
| **$\sigma_3$** | `0.44504187` | `2.24697960` | `-0.55495813` | `0.69202147` | `[1.274127, 0, 2.862937, 0, 0, 2.862937, 0]` | `{0, ±2}` | `true` | **`2.862937`** |
| **$\sigma_5$** | `-1.24697960` | `-0.80193774` | `-2.24697960` | `-4.04891734` | `[-11.591794, 9.295897, 0, 0, 0, 0, 9.295897]` | `{0, ±1}` | `false` | `11.591794` |

**Exact New Identities:**
1. **Disjoint-mode matrix product:** Because $\{0,\pm 3\} \cap \{0,\pm 2\} = \{0\}$, $U_1 U_3 = \frac{\sigma_1(\vartheta_7)\sigma_3(\vartheta_7)}{7} J$ (rank-1, `max err = 2.22e-16`), and for every symmetric pair $G_1, G_3$, $\mathbf{1}^\top (G_1 \circ G_3)\mathbf{1} = \operatorname{Tr}(G_1 G_3)$.
2. **Exact Galois row sums of pairwise Schur products:** Using $N_{K/\mathbb{Q}}(1+2u) = -7$ and $\sigma_j(\vartheta_7) = 7/\sigma_j(1+2u)$,
   - $\mathbf{1}^\top (U_1 \circ U_3)\mathbf{1}/7 = |\sigma_5(1+2u)| = +0.60387547$ (exact $\mathcal{O}_K$: `d2 = (1,1,-1) = -sigma_3(c)`, `d3 = (-3,0,1) = -(1+sigma_5(c))`, `dc = (-3,2,0)`),
   - $\mathbf{1}^\top (U_1 \circ U_5)\mathbf{1}/7 = -\sigma_3(1+2u) = -5.493959$,
   - $\mathbf{1}^\top (U_3 \circ U_5)\mathbf{1}/7 = -\sigma_1(1+2u) = -2.109916$.
3. **Schur–Hadamard spectrum table (`row0[0..3]`, `fft[0..3]`):**

| Matrix | `row0[0..3]` | `fft[0..3]` | `dc_eig` | `min_eig` | `op_norm` | PSD |
|---|---|---|---|---:|---:|:---:|
| **`U_1 ∘ U_3` (`H_13`)** | `[1, 0, -0.445042, +0.246980]` | `[0.603875, 0.753020, 2.109916, 0.335126]` | `0.603875` | **`0.335126`** | **`2.109916`** ($=\vartheta(\overline{C_7})$) | `true` |
| `U_1 ∘ U_1` | `[1, 0, 0.643104, 0.127375]` | `[2.540958, 0.484271, 0.0, 1.745251]` | `2.540958` | `0.000000` | `2.540958` | `true` |
| `U_3 ∘ U_3` | `[1, 0, 0.307979, 0.478894]` | `[2.573744, 0.0, 1.042213, 1.170915]` | `2.573744` | `0.000000` | `2.573744` | `true` |
| `U_1^2 ∘ U_3` | `[1, 0, -0.356896, 0.088146]` | `[0.462500, 1.000000, 1.753020, 0.515729]` | `0.462500` | `0.462500` | `1.753020` | `true` |
| `U_1 ∘ U_3^2` | `[1, 0, 0.246980, 0.170915]` | `[1.835790, 0.582105, 0.768086, 1.231914]` | `1.835790` | `0.582105` | `1.835790` | `true` |
| `U_1^2 ∘ U_3^2` | `[1, 0, 0.198062, 0.060999]` | `[1.518122, 0.801938, 0.719169, 1.219833]` | `1.518122` | `0.719169` | `1.518122` | `true` |
| `U_1^3 ∘ U_3^0` | `[1, 0, 0.515729, 0.045459]` | `[2.122378, 0.688564, 0.127375, 1.622873]` | `2.122378` | `0.127375` | `2.122378` | `true` |
| `U_1^0 ∘ U_3^3` | `[1, 0, -0.170915, 0.331405]` | `[1.320979, 0.478894, 1.721233, 0.639383]` | `1.320979` | `0.478894` | `1.721233` | `true` |
| `U_1 ∘ U_5` | `[1, 0, -1.801938, -1.445042]` | `[-5.493959, 4.405813, 2.445042, -0.603875]` | `-5.493959` | `-5.493959` | `5.493959` | `false` |
| `U_3 ∘ U_5` | `[1, 0, 1.246980, -2.801938]` | `[-2.109916, 5.493959, -4.740939, 3.801938]` | `-2.109916` | `-4.740939` | `5.493959` | `false` |
| `U_5 ∘ U_5` | `[1, 0, 5.048917, 16.393732]` | `[43.885298, -30.787463, 12.344814, 0.0]` | `43.885298` | `-30.787463` | `43.885298` | `false` |

4. **Automatic $C_5$ immunity:** $U_5^{\mathrm{umbrella}}$ has eigenvalues `[2.236068, 0, 1.381966, 1.381966, 0]` at $\sigma_1$ (PSD) and `[-2.236068, 3.618034, 0, 0, 3.618034]` at $\sigma_2$ (indefinite) — **only 1 PSD embedding**.
5. **Cross-embedding base blocks are indefinite:** `min_eig([[U_1, J], [J, U_3]]) = -4.778282`, `min_eig([[U_1, H_13], [H_13, U_3]]) = -1.118208`, `min_eig([[U_1, U_1U_3], [U_3U_1, U_3]]) = -2.052968`.

---

## Part 2 — Disjoint-Mode Gram, Hadamard & Primal Wake Spectra on Witnesses (`checked`)

All rows verified exact for `|I| <= 367` and 45-step reorthogonalized Lanczos for `d=6` (`M=1109, 1120`). The exact Fourier identity $\frac{1}{|I|}\mathbf{1}_I^\top U_k^{\otimes d}\mathbf{1}_I = \frac{|I|}{7^d}\sum_m \widehat{U_k^{\otimes d}}(m) p_I(m)$ holds to `< 1e-10` on every witness.

| Model (`d, M`) | `G1 op^(1/d)` | `G1 quad^(1/d)` | `G3 op^(1/d)` | `G3 quad^(1/d)` | `G3 quad/dc` | `G5 lmin` | `H13 op^(1/d)` | `H13 erank` | `W1 op^(1/d)` | `W3 op^(1/d)` (`sv5/sv1`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`I_3`** (`1, 3`) | `2.326512` | `2.307181` | `2.203729` | `0.721403` | `1.321120` | `-4.7923` | `1.764874` | `2.59` | `2.524091` | `2.491413` (`0.319`) |
| **`I_3^4`** (`4, 81`) | `2.326512` | `2.307181` | `2.203729` | `0.721403` | `1.321120` | `-616.79` | `1.764874` | `45.22` | `2.524091` | `2.491413` (`0.377`) |
| **`I_10`** (`2, 10`) | `1.681428` | `1.590599` | `1.675573` | `0.765686` | `1.330259` | `-26.6525` | `1.368965` | `8.88` | `2.278960` | `2.149386` (`0.364`) |
| **`I_33`** (`3, 33`) | `1.631251` | `1.595409` | `1.575593` | `0.831027` | `1.423407` | `-150.58` | `1.292282` | `29.36` | `2.263542` | `2.091178` (`0.769`) |
| **`I_108`** (`4, 108`) | `1.548792` | `1.543574` | `1.459371` | `1.119960` | `1.908675` | `-701.91` | `1.187922` | `101.12` | `2.254615` | `2.017038` (`0.927`) |
| **`I_367`** (`5, 367`) | `1.555811` | `1.554967` | `1.422728` | `1.240770` | `2.092394` | `-4595.53` | `1.133138` | `355.92` | `2.264320` | `2.001875` (`0.976`) |
| **`d6_1109`** (`6, 1109`) | `1.651875` | `1.643640` | `1.505209` | `1.118946` | `1.910759` | `-22072.45` | `1.189949` | `390.63`* | `2.299784` | `2.064046` (`0.976`) |
| **`d6_M1120`** (`6, 1120`) | `1.565804` | `1.553513` | `1.444626` | `1.067808` | `1.820437` | `-20089.23` | `1.163163` | `452.25`* | `2.259034` | `2.021393` (`0.949`) |

_*For `d=6`, `erank` reports `tr/lmax` from Lanczos (`I_3..I_367` report entropy effective rank).*  
- **Rank caps confirmed:** On `I_10, I_33, I_108, I_367`, `rank(G_1) = rank(G_3) = rank(G_5) = 3^d` (`9, 27, 81, 243`), while `rank(H_13) = M` (full rank: `10, 33, 108, 367`).
- **`C_5` controls:** Both `C5_2` and `C5_4_KF` give $G_1 = I$ and $G_2 = I$ identically (`op_root = 1.0`, `quad_root = 1.0`, `lmin = 1.0`).
- **Cross-embedding 2×2 blocks fail soundness on real `I_n`:** `blk(G1, J, G3)` has `min_eig = -1.658 (I_3) .. -104.41 (I_108)`; `blk(G1, H13, G3)` has `min_eig = -0.959 (I_3) .. -1.302 (I_108)`.
- **Comparison with Lovász `P_opt = (1/7^d) U_1^{\otimes d}` and M118 surrogates (`B_2 + C_2`, `p_mix`):**
  - `P_opt` per-coordinate metrics: `tr(P^2)^(1/d) = 0.362994` (exponentially non-Boolean vs `1.0` for `P_IS`), `⟨J, P o U_3⟩^(1/d) = 0.603875`, `⟨J, P o H_13⟩^(1/d) = 0.462500`, `op(P o U_3 / diag)^(1/d) = 2.109916 < 2.862937`, `op(P o H_13 / diag)^(1/d) = 1.753020 < 2.109916`, `tr((P o U_3)^2)^(1/d) = 0.216875`.
  - **Note on `Tr(P^2)`:** Do not confuse a single Boolean set's `P_IS` (`Tr(P_IS^2) = 1`) with shift-averaged circulant `P_avg` (`Tr(P_avg^2) = sum p^2`). For `B_2 + C_2` (`d=4`, `M_eff = 101.76`, `M_eff^(1/4) = 3.176111`), `P_avg` gives `U1_J_dot^(1/4) = 1.528548` (matching `I_108`'s `1.5436`), `U3_J_dot^(1/4) = 0.976429` (`I_108`: `1.1200`), `U3_op^(1/4) = 1.393750` (`I_108`: `1.4594`), `H13_op^(1/4) = 1.219937` (`I_108`: `1.1879`), `M1_min_eig = M3_min_eig = 1.0`, **`violates_U3_op_cap = violates_H13_op_cap = violates_U1_op_cap = false`**.
  - Same for `pmix_d1..d4` (`M_eff^(1/4) = 3.195930` at `d=4`): all valid caps pass (`violates_* = false`, `M1 = M3 = I`, `U3_min_eig = 0.150894`).

---

## Part 3 — Banaszczyk-Suppressed $\mathcal{O}_K$-Trace & Minor Norm Product (`CLOSED`)

For $X_n = (U_7^{\mathrm{umbrella}})^{\otimes n}|_{I_n} \in \mathcal{O}_K^{M\times M}$ and totally positive unit $\xi = \varepsilon_2^{-2k} \varepsilon_1^{2\ell} \in \mathcal{O}_K^\times$ ($\sigma_1, \sigma_3, \sigma_5 > 0$), $T_\xi := \operatorname{Tr}_{K/\mathbb{Q}}(\xi X_n) \in \mathbb{Z}^{M\times M}$ is exact integer symmetric:

| Model (`d, M`) | `T_{xi=1}` (`lmin`, `lmax`, `PSD`) | Suppressed $\xi$ (`s1, s3, s5`) | `s5 * op5^d` | `T_xi` (`lmin`, `lmax`, `rk`, `PSD`) | Small minor `|N(D)|` (`min, max`) |
|---|---|---|---:|---|---|
| **`I_3`** (`1, 3`) | `[-1.70, 6.00]`, `false` | `(0.2656, 46450.7, 8.11e-5)` | `0.00094` | `[14306.0, 102364.9]`, `3`, `true` | `r=1: [1,1]`, `r=2: [1,7]`, `r=3: [1,1]` |
| **`I_10`** (`2, 10`) | `[-24.82, 32.56]`, `false` | `(95.84, 14.16, 7.37e-4)` | `0.0990` | `[14.15, 278.53]`, `10`, `true` | `r=1: [1,1]`, `r=2: [1,203]`, `r=3: [1,203]` |
| **`I_33`** (`3, 33`) | `[-146.09, 134.27]`, `false` | `(9.09, 360.91, 3.05e-4)` | `0.4747` | `[4.08, 1413.55]`, `33`, `true` | — |

- **Exact asymptotic obstruction (`proved (written)`):**
  1. Because `rank(G_k) <= 3^n`, `rank(T_xi) <= 3 * 3^n`, forcing $T_\xi$ singular whenever $M > 3\cdot 3^n$ (all $n \ge 14$ at `3.258859`).
  2. However, any nonzero $r \times r$ minor $D \in \mathcal{O}_K$ obeys $|N_{K/\mathbb{Q}}(D)| \ge 1$, while the Hadamard cap gives $|\sigma_1(D)\sigma_3(D)\sigma_5(D)| \le (\mathrm{op}_1 \mathrm{op}_3 \mathrm{op}_5)^{rn} = 110.1020^{rn} \gg 1$ (on `I_10`, top-9 `sv_prod^(1/rn) = 2.5023`). Even with Dirichlet unit balancing, the unweighted 3-embedding geometric mean is `4.7929^n`, and suppressing $\sigma_5(\xi) \cdot 11.5918^n = O(1)$ forces $\sqrt{\sigma_1(\xi)\mathrm{op}_1 \cdot \sigma_3(\xi)\mathrm{op}_3} \approx 10.4930^n$ — far too large for lattice/determinant/trace bounds alone to beat `3.317667`.

---

## Part 4 — Co-PSD Galois SDPs (`CLARABEL` + `SCS`) (`CLOSED`)

**1-Line Collapse Proof (`proved (written)`):**
1. Since $U_1 \succeq 0$ and $U_3 \succeq 0$, Schur's product theorem implies $P \succeq 0 \implies P \circ U_1^{\otimes n} \succeq 0$ and $P \circ U_3^{\otimes n} \succeq 0$ identically for *every* $P$ in the Lovász/Schrijver cone.
2. Since $M_7 = I + u A_1$ vanishes at all distances $\ge 2$, every $P$ vanishing on edges of $C_7^{\boxtimes n}$ satisfies $P \circ \sigma_3(M_7)^{\otimes n} = \operatorname{diag}(P) \succeq 0$ identically.
3. For any $K$-valued matrix $X = A + Bc + Ec^2$ with $\sigma_1(X) \succeq 0$ and $\sigma_3(X) \succeq 0$ (and no $\sigma_5$ constraint), $\sigma_1(X)$ and $\sigma_3(X)$ decouple over $\mathbb{R}$ and maximize at exact $\vartheta_7^n$.
4. Even adding all valid Boolean-Schur operator caps ($P \circ K^{\otimes n} \preceq \|K\|_{\mathrm{op}}^n \operatorname{diag}(P)$ for $K \in \{U_1, U_3, H_{13}, U_1^2 \circ U_3, U_1^2 \circ U_3^2\}$, plus $P \circ H_{13}^{\otimes n} \succeq 0.335126^n \operatorname{diag}(P)$, plus $P_{ij} \le P_{ii}$ / $a_z \le 1$) cannot cut `P_opt = (1/7^n) U_1^{\otimes n}` because `op(U_1 o U_3) = 2.109916 < 2.862937`, `op(U_1 o H_13) = 1.753020 < 2.109916`, and `min(U_1 o H_13) = 0.462500 > 0.335126`!

| SDP (`CLARABEL` / `SCS`) | `C_7^1` (`N=7`) | `C_7^2` (`N=49`) | `C_7^3` (`343`, 20 orb) | `C_5^2` (`N=25`) |
|---|---:|---:|---:|---:|
| Target $\vartheta^d$ | `3.31766721` | `11.00691570` | `36.51728327` | `5.00000000` |
| Base $\vartheta'$ | `3.31766721` / `.27` | `11.00691570` / `.66` | `36.51728327` / `.27` | `5.00000000` / `.00` |
| `+ P ∘ U_3^{⊗d} ⪰ 0` | `3.31766721` / `.21` | `11.00691571` / `.70` | `36.51728328` / `.27` | (`U_1`: `5.00000000`) |
| `+ P ∘ M_3^{⊗d} ⪰ 0` | `3.31766721` / `.18` | `11.00691571` / `.69` | `36.51728327` / `.27` | — |
| `+ ALL Boolean-Schur op caps` | `3.31766721` / `.21` | `11.00691570` / `.70` | `36.51728327` / `.27` | — |
| `+ op caps & P_{ij} <= P_{ii}` / `a_z <= 1` | `3.31766721` / `.21` | `11.00691570` / `.70` | `36.51728327` / `.27` | — |
| Free $K$-valued Co-PSD | `3.31766721` / `.21` | `11.00691570` / `.70` | — | — |
| `DIAG` (**UNSOUND**) `P ∘ U_5^{⊗d} ⪰ 0` | `1.44504187` | `4.95645948` | `16.62047985` | — |
| `DIAG` (**UNSOUND**) `[[P∘U_1, P∘H_13],[·, P∘U_3]] ⪰ 0` | `1.00000001` | — | — | — |

`P_opt` slacks on `U_3` hi / `H_13` hi / `H_13` lo: **`+0.107574 / +0.050985 / +0.018196`** (`d=1`) and **`+0.076422 / +0.028136 / +0.002073`** (`d=2`).

---

## Bottom Line: What Changes Next

- **Close cleanly:** Do not pursue Co-PSD $P \circ U_3^{\otimes n} \succeq 0$, $P \circ \sigma_3(M_7)^{\otimes n} \succeq 0$, Boolean-Schur operator caps $P \circ K^{\otimes n} \preceq \|K\|_{\mathrm{op}}^n \operatorname{diag}(P)$, free $K$-valued Co-PSD without $\sigma_5$, or `|N(D)| >= 1` / Banaszczyk-suppressed $\mathcal{O}_K$-trace alone.
- **Keep for cross-track reference:** The exact algebraic facts $U_1 U_3 = \frac{\sigma_1(\vartheta_7)\sigma_3(\vartheta_7)}{7} J$, $H_{13} = U_1 \circ U_3$ having `op_norm = \vartheta(\overline{C_7}) = 2.109916`, and the strong compression of $G_3$ (`1.42–1.44`) and $H_{13}$ (`1.13–1.16`, `97%` erank) on optimal `C_7` witnesses. Any genuinely new Galois bound must enforce **nonlinear $\{0,1\}$ Booleanity** (e.g., coupled idempotence $g^2 = g$ across Galois orbits as in Track 2) rather than linear/PSD Hadamard relaxations on $P$.
