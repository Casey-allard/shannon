# Chair T1 Memo — Algebraic & Operator-Algebraic Synthesis (Convocation 9)

_Chair: **T1 (Algebraic Operator Theorist)** · Date: 2026-12-24 · Targets: **Paradox 1** (`Thm T1-1*-NoGo` escape, multi-body non-pair-cancellation on `H_9^k`, `C_5^5[(1,1,1,1,1)]` `vt'=29.0018 < vt=30`, `S3` escape past Buckets `16+38+39`) & **Move 37B Track M `S`-expansion** (`(3,1)=34.7749`, `(6,1)=1258.1080 > 367*vt_7`). **Compute Law:** 100% zero `matmul` (`@`, `np.dot`, `np.matmul`, `np.einsum`, dense GEMM) — ternary bitshift + XOR + popcount + `uint8 Z/256Z` bit-sliced kernels only._

---

## Executive Summary of Proved Results & Catches

1. **`Thm T1-Krawtchouk-Lock` (`proved`, exact integer check `k = 2..10`) + `Cor T1-1*-NoGo-AllSeeds` (`proved`):** On `{1,4}^k`, **any** positive-semidefinite additive correction `Z_k = (d I_{14} - a X_{14})^{\otimes k} + P_k` with `P_k \succeq 0` — even fully non-factorized and `S_k`-entangled — is locked identically to `\frac{1}{2}((d+a)^k + (d-a)^k)` (exact Krawtchouk dual LP certificate). Moreover, applying `Thm T1-1*-NoGo` to `G^{\boxtimes m}` kills **every** finite-block factorized `Thm T1-1*` seed of any size `m \ge 1`. **Exact escape (`Thm T1-PSD-Slack-Gap`):** beating `Thm T1-1*-NoGo` strictly requires **`Y_k - Y_1^{\otimes k}` to be indefinite** (borrowing PSD slack from `Y_1^{\otimes k} - J_k`), or exiting the PSD cone altogether.
2. **`Prop T1-S5-Cayley-K4` (`proved`, live bit-packed check):** Move 37C's `C_5^5[(1,1,1,1,1)]` (`vt' = 29.001813 < vt = 30.000001`, `alpha = 25`) is identically the **left Cayley graph `Cay(S_5, S_{12})`** (`S_{12} = S_{12}^{-1}`, `D_5`-conjugation-invariant, 3 generator orbits: 5 adjacent 5-cycle transpositions, 5 disjoint adjacent pairs, 2 cyclic 5-shifts). Right cosets `K_4 g` of `K_4 = \langle (0,1),(2,3)\rangle` partition `V` into **30 exact disjoint `K_4` cliques**, proving `\omega = 4` and `\vartheta = \overline{\chi}_f = 120/4 = 30` **exact** — with **no** `H_9`-style single-pair involution. It is a **22× wider relative `vt' < vt` gap** (`3.33%` vs `H_9`'s `0.15%`) for testing genuine non-Abelian, non-factorizable Schrijver separation.
3. **`Thm T1-TrackM-Supermult-Concavity` + Live Catch of `8/20` Supermultiplicativity Violations in Move 37B:** `\Psi_{d,k}(C_7)` is **provably supermultiplicative** (`\Psi_{d_1+d_2,k_1+k_2} \ge \Psi_{d_1,k_1}\Psi_{d_2,k_2}`), and tensoring with the exact `u_1`-face uniform law `p_* = \frac{1}{7}\mathbf{1}_{C_7}` preserves `\delta` and `\mathcal{E}_{d,k}` identically, so `\Psi_{d,k}/\vartheta_7^d` **must be non-decreasing in `d` for every fixed `k`**. Move 37B missed `u_1`-face tensor seeds and hit suboptimal local minima on **`8/20` pairs**, including **`(6,1): 1258.1080 < (2,0)\times(4,1) = 1273.3322`** (`+15.22`, cutting `log_tot_rt` from `0.009701` to `\le 0.007696`) and **`(6,5): 1109.8475 < (1,0)\times(5,5) = 1217.5839`** (`+107.74`, trivial `367 \cdot \vartheta_7`).

---

## 1. Attack on Paradox 1 — `Thm T1-1*-NoGo`, Multi-Body Escape & `S3`

- **Scope tag:** `H_9/H_12` (Sections 1.1–1.2, 1.4) · `Unrestricted Theta < vartheta` / `S3` (Section 1.3).
- **Broken closed bucket(s) & hidden assumption:**
  - **Buckets 38 & 39** (sub-/super-PSD sandwich & finite positive-map factorization): `Thm T1-1*` escaped uniform-diagonal single-copy factorization by putting diagonal slack `s` on `{1,4}`, but **failed** asymptotically because of its hidden **positive-correction assumption** `Z_k^* - Y_1^{\otimes k} \succeq 0` (`P_k \succeq 0`) and **worst-case `m = k` diagonal**.
  - **Bucket 16** (submodular dimension rank `\ge 3.5`): bypassed completely by non-rank conic / non-conic operators.

### 1.1 `Theorem T1-Krawtchouk-Lock` (`proved`, exact Krawtchouk identity verified for `k = 2..10`)

Let `d := t - s > 0`, `a > 0`, and restrict `H_9^{\boxtimes k}` to the `2^k`-vertex hypercube `{1,4}^k` (an independent set of size `2^k`, since `F_1 = (1,4)` is a non-edge of `H_9`). On `{1,4}^k`, the product dual equals `(d I_{14} - a X_{14})^{\otimes k}`.

**Theorem.** *For every `k \ge 2`, consider the `Z_2^k`-invariant (non-factorized, arbitrarily `S_k`-entangled) positive-correction SDP:*
$$M^*(k; d, a) \;:=\; \min\Big\{\, Z_{00} \;:\; Z = (d I_{14} - a X_{14})^{\otimes k} + P_k,\quad P_k \succeq 0,\quad Z(w) \le 0 \ \forall\, w \ge 2 \text{ even} \,\Big\},$$
*where `Z(w)` is the entry at Hamming distance `w`. Then **identically**:*
$$M^*(k; d, a) \;=\; \frac{(d + a)^k + (d - a)^k}{2}.$$

**Proof.**
1. *Upper bound (primal feasibility):* Take `P_k = \sum_{S \subseteq [k],\, |S| \ge 2 \text{ even}} a^{|S|} d^{k-|S|} I_{14}^{[k]\setminus S} \otimes (I_{14}^{\otimes S} - X_{14}^{\otimes S}) \succeq 0`. Every even-distance `w \ge 2` entry of `Z` cancels identically to `0`, and `Z(0) = d^k + \sum_{w \ge 2 \text{ even}} \binom{k}{w} d^{k-w} a^w = \frac{1}{2}((d+a)^k + (d-a)^k)`.
2. *Lower bound (exact Krawtchouk LP dual):* Because the Hamming scheme `{0,1}^k` is self-dual, the LP dual maximizes `d^k + \sum_{w \ge 2 \text{ even}} x(w) d^{k-w} a^w` over `x(w) \ge 0` subject to `1 + \sum_{w \ge 2 \text{ even}} x(w) K_r(w)/\binom{k}{r} \ge 0` for all `r = 0, \dots, k`, where `K_r(w) = \sum_j (-1)^j \binom{w}{j}\binom{k-w}{r-j}` is the binary Krawtchouk polynomial. Choose `x(w) := \binom{k}{w} > 0` for all even `w \ge 2`. By reciprocity `\binom{k}{w} K_r(w) / \binom{k}{r} = K_w(r)` and the generating identities `\sum_{w=0}^k K_w(r) = 2^k \delta_{r,0}` and `\sum_{w=0}^k (-1)^w K_w(r) = 2^k \delta_{r,k}`:
   $$1 + \sum_{\substack{w \ge 2 \\ w \text{ even}}} \binom{k}{w} \frac{K_r(w)}{\binom{k}{r}} \;=\; \sum_{\substack{0 \le w \le k \\ w \text{ even}}} K_w(r) \;=\; \begin{cases} 2^{k-1} & r \in \{0, k\}, \\ 0 & 0 < r < k \end{cases} \;\ge\; 0.$$
   Its objective value is `d^k + \sum_{w \ge 2 \text{ even}} \binom{k}{w} d^{k-w} a^w = \frac{1}{2}((d+a)^k + (d-a)^k)`, matching the primal identically. `\square`

**Live zero-matmul check (`k = 2..10`, pure integer arithmetic):** Exact match `dual_ev = [2^{k-1}, 0, ..., 0, 2^{k-1}]` on all `k = 2..10` (`k=2: [2,0,2]`, `k=4: [8,0,0,0,8]`, `k=6: [32,0,0,0,0,0,32]`). At Move 35A's `H_9` optimum `(t = 3.309673, s = 0.014, a = 0.16588)`, **`d + a = 3.461553 > vt(H_9) = 3.313539`** (`excess = +0.148014`), compared to the true independence number `alpha(H_9^k[{1,4}^k]) = 2^k` (root `2.0000`).

### 1.2 `Corollary T1-1*-NoGo-AllSeeds` & `Theorem T1-PSD-Slack-Gap` (`proved`)

**Corollary (`T1-1*-NoGo-AllSeeds`).** *No finite-block factorized `Thm T1-1*` dual built from **any** `m`-copy seed `(Y_m, W_m)` on `G^{\boxtimes m}` (`m \ge 1`) can certify `\lim_{k\to\infty} \vartheta'(G^{\boxtimes k})^{1/k} < \vartheta(G)`.*

**Proof.** Apply Move 37A's `Thm T1-1*-NoGo` to the graph `G' := G^{\boxtimes m}` and its optimal Lovász primal `X_0(G') = X_0(G)^{\otimes m}` (`\vartheta(G') = \vartheta(G)^m`). The Cauchy–Schwarz pairing on `X_0(G')` forces `R_m^* \ge \vartheta(G') = \vartheta(G)^m`, hence `(R_m^*)^{1/m} \ge \vartheta(G)` for every fixed `m \ge 1`. `\square`

**Theorem (`T1-PSD-Slack-Gap` — Exact Necessary Condition to Escape `NoGo`).** *Let `Y_k` be any valid Schrijver dual for `G^{\boxtimes k}` (`Y_k \succeq J_k`, `Y_k|_{\overline{E}(G^k)} \le 0`, `\operatorname{diag}(Y_k) \le R \mathbf{1}`) achieving `R < \vartheta(G)^k`. Then:*
1. *(Indefinite correction):* `Y_k - Y_1^{\otimes k}` **cannot** be positive semidefinite on any `H_9`-like `{1,4}^k` face (where `P_k \succeq 0` locks to `((d+a)^k+(d-a)^k)/2 \gg \vartheta^k`); `Y_k` must be **indefinite relative to `Y_1^{\otimes k}`**, borrowing PSD slack from `(d-a)^{k-r}(d+a)^r \gg 1` in `Y_1^{\otimes k} - J_k` (driving `{1,4}^k` toward the true optimum `2^k I_{2^k}`).
2. *(Exact `odd-F_1` primal-dual mass floor):* Pairing `Y_k` against `X_0(G)^{\otimes k}` gives
   $$\sum_{\substack{(u,w)\in\overline{E}(G^k)\\ X_0^{\otimes k}[u,w] < 0}} \big(-Y_k[u,w]\big)\big(-X_0^{\otimes k}[u,w]\big) \;\ge\; \vartheta(G)^k - R \;>\; 0.$$
   For `H_9`, `X_0[1,4] = -0.0171225`, so `Y_k` must maintain nonzero negative weight on `odd-F_1` pairs even as `k \to \infty` without letting the `m = k` diagonal blow up past `\vartheta(H_9)^k`.

*(Honest status on `H_9`: `vt'(H_9^k)^{1/k}` climbs `3.308519 -> 3.308651 -> 3.308771` (`k=1,2,3`), with consecutive gap ratios `0.9735, 0.9754` — consistent with slow `c/(k + k_0)` decay `k_0 \approx 36`, NOT yet proving `\Theta'(H_9) < \vartheta(H_9)`. Move 37A's primal `M_2` stayed at `3.268946 < vt'(H_9)` because `tr(V_{\text{raw}}) = 1.0685 > 1`.)*

### 1.3 `Proposition T1-S5-Cayley-K4` — Exact Structure of `C_5^5[(1,1,1,1,1)]` (`proved`, live bit-packed check)

Move 37C found `C_5^5[(1,1,1,1,1)]` (`N = 120`, `alpha = 25`, `vt = 30.000001`, **`vt' = 29.001813`**). Bit-packed ternary inspection (`3` bits per coordinate in `uint16`, zero matmul) completely resolves its algebra:

- **Exact graph:** It is the **left Cayley graph `Cay(S_5, S_{12})`** (strong-product adjacency: `(u_i - v_i) \bmod 5 \in \{0,1,4\}` for all `i`, so `deg = 12`, `non-deg = 107`, matching Move 37C's `m = 107`). Note `S_{12} = S_{12}^{-1}` and `S_{12}` is **invariant under conjugation by `D_5`** (`Aut \supseteq D_5 \times S_5`, order `1200`).
- **Exact 3 orbits of `S_{12}`:**
  1. `T_1` (5 generators, Hamming wt 2): adjacent 5-cycle transpositions `(i, i+1)` (diff `(1,4)`).
  2. `T_2` (5 generators, Hamming wt 4): disjoint adjacent pairs `(i, i+1)(i+2, i+3)`.
  3. `Z_2` (2 generators, Hamming wt 5): cyclic 5-shifts `(+1,+1,+1,+1,+1)` and `(4,4,4,4,4)` (degree `0` inside `N(id)`).
- **Induced neighborhood `N(id)`:** degree distribution `{4: 5, 2: 5, 0: 2}`; `15` triangles at `id`; common neighbors of non-neighbors `{0: 45, 1: 22, 2: 40}` (`45 + 22 + 40 = 107`).
- **Exact `K_4` partition & `\vartheta = 30` proof:** The Klein-four subgroup `K_4 = \langle (0,1), (2,3)\rangle \le S_5` partitions `S_5` into **30 exact vertex-disjoint `K_4` cliques via right cosets `K_4 g`** (`120/120` covered), and exhaustive bitmask search in `N(id)` proves **`\omega(Cay(S_5, S_{12})) = 4`**. Hence:
  $$\alpha = 25 \;<\; \vartheta' = 29.001813 \;<\; \vartheta = \overline{\chi}_f = \frac{120}{4} = 30 \quad \text{(EXACT)}.$$
- **Why this breaks Paradox 1 open:** Unlike `H_9` (`|Aut| = 2`, single negative pair `F_1 = (1,4)`), `C_5^5[S_5]` is **vertex-transitive** with a **`3.33%` relative `vt' < vt` gap** (**`22.0×` wider** than `H_9`'s `0.15%`!) and zero `H_9`-style involution. Thus `C_5^5[S_5]` is the sharpest testbed for **non-Abelian, multi-body Schrijver separation** (`vt'(G^2)^{1/2}` vs `30`). *(Scope caveat: `C_5^5[S_5]` is a uniform fixed-type graph on `C_5`, so `vt'(G^2)^{1/2} < 30` tests non-multiplicative Schrijver asymptotics, NOT directly `\Theta(C_7) < \vartheta(C_7)`.)*

### 1.4 Honest `S3` Status (Escaping Buckets `16 + 38 + 39` Simultaneously)

- **Zero live global Vrana spectral point `< \vartheta(C_7)` is claimed here.** Both `Thm T1-Krawtchouk-Lock` and `Prop T1-S5-Cayley-K4` belong to the `H_9` / Schrijver-asymptotics domain (`S_+ \cap \mathbb{R}_+`-dual, **not** `\boxtimes`-submultiplicative on all graphs — recall `\vartheta'` is NOT multiplicative on strong products and equals `\vartheta` on `C_7`).
- By **Buckets 16 + 38 + 39**, any surviving `S3` global functional on `C_7` must simultaneously avoid (i) submodular dimension rank, (ii) any cone comparable to `S_+^n`, and (iii) any finite positive-map factorization. The **only** active algebraic candidate in our portfolio that satisfies (i)–(iii) *automatically* is **Track M's non-DNN asymptotic mixed functional `\Theta_{\mathrm{mix}}(\theta)`** (by `Prop T1-M0` + `Thm T1-2`), if proved strictly below `\vartheta(C_7)` for some `\theta \in (0,1)`.

---

## 2. Algebraic Structure & Exact Audit of Move 37B Track M (`S`-Expansion)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (Seam `S1` × Seam `S6` Track M).
- **Broken closed bucket(s) & hidden assumption:** Escapes **Bucket 16** (non-rank), **Bucket 27** (proportional rank `k/d \to \theta`), **Buckets 38/39** (non-DNN & non-conic by `Prop T1-M0`), and Move 31B's `C_5^4` nonlinear keying kill. Breaks Move 37B's hidden assumption that random + Lean-product seeds suffice for `Psi_{d,k}` without explicit `u_1`-face tensor lifts `p \otimes (\frac{1}{7}\mathbf{1}_{C_7})^{\otimes m}`.

### 2.1 `Theorem T1-TrackM-Supermult-Concavity` (`proved`)

Recall `M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}` and `\Psi_{d,k}(C_7)^{-1} = \min_{p\in\Delta(\mathbb{Z}_7^d)} p^T M_{d,k} p`, with exact `Thm T1-2` expansion `\vartheta_7^d p^T M_{d,k} p = 1 + \delta_d(p) + \mathcal{E}_{d,k}(p)`.

**Theorem.** *For all integers `d_1 \ge k_1 \ge 0` and `d_2 \ge k_2 \ge 0`:*
1. *(Exact supermultiplicativity):* `\Psi_{d_1+d_2,\, k_1+k_2}(C_7) \ge \Psi_{d_1,k_1}(C_7) \cdot \Psi_{d_2,k_2}(C_7)`.
2. *(Exact `u_1`-face invariance):* With `p_* := \frac{1}{7}\mathbf{1}_{C_7}` (`p_*^T L_{u_1} p_* = \vartheta_7^{-1}`), tensoring `p \mapsto p \otimes p_*^{\otimes m}` preserves both `\delta` and `\mathcal{E}` identically:
   $$\delta_{d+m}\!\big(p \otimes p_*^{\otimes m}\big) = \delta_d(p), \qquad \mathcal{E}_{d+m,k}\!\big(p \otimes p_*^{\otimes m}\big) = \mathcal{E}_{d,k}(p), \qquad \Psi_{d+m,k}(C_7) \ge \vartheta_7^m\,\Psi_{d,k}(C_7).$$
   In particular, for every fixed `k \ge 0`, **`\Psi_{d,k}(C_7)/\vartheta_7^d` is monotone non-decreasing in `d`**, and `\Psi_{d,k}^{1/d} \to \vartheta_7` unconditionally as `d \to \infty` (`k` fixed).
3. *(Concavity & linear chord for `\Theta_{\mathrm{mix}}(\theta)`):* The asymptotic log-rate `f(\theta) := \lim_{d\to\infty} \frac{1}{d}\ln\Psi_{d,\lfloor\theta d\rfloor}(C_7)` is **concave** on `[0,1]` with `f(0)=\ln\vartheta_7` and `f(1)=\ln\Theta(C_7)`, so
   $$f(\theta) \;\ge\; (1-\theta)\ln\vartheta(C_7) + \theta\ln\Theta(C_7) \;\ge\; (1-\theta)\ln\vartheta(C_7) + \theta\ln C_{23}.$$
   Consequently, `f'(0^+) < 0` holds iff there exists `\gamma > 0` such that `\inf_{d \ge k} (\vartheta_7^d / \Psi_{d,k}(C_7)) \ge e^{\gamma k}` for all `k \ge 1` (necessarily `\gamma \le \ln(\vartheta_7/C_{23}) = 0.01789031`).

**Proof.** Parts (1)–(2) follow directly from `(p_A \otimes p_B)^T (M_{d_1,k_1} \otimes M_{d_2,k_2})(p_A \otimes p_B) = (p_A^T M_{d_1,k_1} p_A)(p_B^T M_{d_2,k_2} p_B)` and `(L_{u_1} p_*)_x = (1+2u_1)/7 = \vartheta_7^{-1}`. Part (3) is Fekete's lemma plus `\Psi_{d,0}=\vartheta_7^d`, `\Psi_{d,d}=\alpha(C_7^{\boxtimes d})`. `\square`

### 2.2 Live Audit Catch: `8/20` Supermultiplicativity Violations in Move 37B

Running our exact zero-matmul audit script on `move37b_trackm_global_lograte_wick_out.json` (with exact base cases `\Psi_{1,0} = \vartheta_7`, `\Psi_{1,1} = 3`) immediately flags **`8/20` strictly suboptimal entries** in Move 37B:

| `(d, k)` | Move 37B `psi_lb` | Proven Product LB | Source | Gain (`\Delta`, ratio) | Corrected `log_tot_rt` |
| :--- | :---: | :---: | :--- | :---: | :---: |
| `(4, 2)` | `110.0692` | **`110.5369`** | `(1,0)×(3,2)` | `+0.4678` (`1.00425×`) | `\le 0.022924` |
| `(4, 3)` | `108.0000` | **`109.4830`** | `(1,0)×(3,3)` | `+1.4830` (`1.01373×`) | `\le 0.025320` |
| `(5, 1)` | `381.9534` | **`383.8035`** | `(1,0)×(4,1)` | `+1.8501` (`1.00484×`) | `\le 0.009236` |
| **`(6, 1)`** | **`1,258.1080`** | **`1,273.3322`** | `(2,0)×(4,1)` | **`+15.2242`** (`1.01210×`) | **`\le 0.007696`** (was `0.009701`) |
| `(6, 2)` | `1,216.4428` | **`1,232.8527`** | `(1,0)×(5,2)` | `+16.4100` (`1.01349×`) | `\le 0.013081` |
| `(6, 3)` | `1,205.0661` | **`1,223.2114`** | `(1,0)×(5,3)` | `+18.1453` (`1.01506×`) | `\le 0.014389` |
| `(6, 4)` | `1,130.0185` | **`1,219.5873`** | `(1,0)×(5,4)` | `+89.5689` (`1.07926×`) | `\le 0.014884` |
| **`(6, 5)`** | **`1,109.8475`** | **`1,217.5839`** | `(1,0)×(5,5)` (`367·\vartheta_7`) | **`+107.7363`** (`1.09707×`) | **`\le 0.015158`** (was `0.030599`) |

**Fixed-`k=1` ratio `\Psi_{d,1}/\vartheta_7^d`:** `d=1: 0.904250 -> d=2: 0.937380 -> d=3: 0.952285 -> d=4: 0.954871` (Move 37B's reported `0.950268 -> 0.943455` at `d=5,6` was **impossible** by Theorem 2.1(2)!). Also note the linear chord `\sqrt{\vartheta_7 \cdot C_{23}} = 3.288122` (`\ln = 1.190317`) gives `1,263.83` at `d=6, k=3`, strictly above Move 37B's `1,205.07` (and our corrected `(1,0)×(5,3) = 1,223.21`).

### 2.3 Algebraic Origin of `(2,1) = 7+\vartheta_7` vs `(3,1) = 34.7749` & `P_4`/`P_5` Fiber Maximality

- **Verified exact scalar identity:** `\Psi(P_4, L_{u_1}) = \vartheta_7 - 1 = 2.317667207394` (`diff = 4.44e-16`), with positive symmetric equilibrium `w = (a,b,b,a)`.
- **New `P_5` non-negativity obstruction:** Exact scalar solution of `L_{u_1}|_{P_5} w = \mathbf{1}` gives `w = (1.801938, -1.445042, 2.603875, -1.445042, 1.801938)` (`sum = \vartheta_7`), whose negative entries at indices `{1, 3}` force the simplex optimum to collapse to `I_3` (`3.0`). Thus **`P_4` is the unique maximal connected proper path fiber** of `L_{u_1}`!
- **Exact bitmask check:** `\alpha(C_7 \boxtimes P_4) = 6` (not `7`), so `7 + \vartheta_7` (`10.3176672074`) is achieved with `E_{2,1} = 0` by `8` isolated vertices + `1` `P_4` fiber (`12` verts), whereas Move 37B's `n_supp = 14, E_{2,1} = 0.022640` is a distinct degenerate minimizer on the indefinite `Q_{C_7}` landscape.
- **Why `(3,1) = 34.7749` beats `Thm U20-2` (`34.2248`) and `30 + 2(\vartheta_7-1)`:** In Fourier space on `\mathbb{Z}_7^{d-1}\times\mathbb{Z}_7`, `\lambda_L(\xi_j) \ge 0` (zero on `{3,4}`), while `\lambda_Q(\xi_d) = -0.801938 < 0` **exclusively on `\xi_d \in \{3,4\}`**. Allowing `E_{3,1} = 0.014836 > 0` lets cross-slice phase shifts `\phi(x) \in \mathbb{Z}_7` funnel energy out of `\xi' = 0` into `(\xi' \in \{0,1,2,5,6\}^{d-1},\, \xi_d \in \{3,4\})`.

---

## 3. Calibration Compass Checks (Zero-Matmul)

| Benchmark | Result (`Thm T1-Krawtchouk-Lock` / `Prop T1-S5-Cayley-K4` / `Thm T1-TrackM-Supermult`) |
| :--- | :--- |
| **`C_5^4` nonlinear keyed-flat** (25 pts, `\phi = [0,1,4,2,3]`) | **PASS** — zero-matmul ternary XOR/popcount evaluator gives `|\vartheta_5^4 p^T M_{4,k} p - 1| < 1e-14` for all `k = 0..4`. |
| **`W32.3` (`\vartheta(C_7)\vartheta(\overline{C_7}) = 7`)** | **PASS** — `Track M` `\Theta_{\mathrm{mix}}(\theta) \in [\Theta(C_7), \vartheta(C_7)]`; `Thm T1-1*` reduces identically to `\vartheta` on `C_7, \overline{C_7}` (`X_0 \ge 0`, `F_1 = \emptyset`). |
| **`G_{27}` (Haemers)** | **PASS** — `X_0(G_{27}) \ge 0` gives `F_1 = \emptyset` (`\Theta' = \vartheta = 9`); `Track M` `E_{d,k} \ge 0` vanishes identically on any `G_{27}^d` max IS. |
| **`H_8` (`3.301694`)** | **PASS** — `X_0(H_8) \ge 0`, `F_1 = \emptyset`, `Thm T1-1*` gives `3.301694` identically for all `k`. |

---

## 4. Zero-Matmul `uint8 Z/256Z` Ternary Bitshift + XOR + Popcount Kernel Designs & Moves 38–40 Blueprint

> **Strict Compute Law:** Zero `@`, zero `np.dot`, zero `np.matmul`, zero `np.einsum`, zero dense GEMM. All local falsifiers and `wick` 32c CPU Move 38–40 engines use bit-packed ternary planes + shift/XOR/popcount + `uint8 Z/256Z` lane arithmetic.

### Exact Bit Layouts

1. **`C_7^d` Ternary Coordinate & Relation Planes (for `M38-T1A`, `d \le 8`):**
   - **Vertex packing (`uint32` / `uint8[d]`):** coordinate `j` occupies 3 bits at offset `3j` (value `0..6` in `(v >> 3j) & 7`; for `d = 8`, 24 bits fit in a single `uint32`; `uint8` lane mod 256 handles `x_j` directly with `(a + 256 - b) & 255` lookup!).
   - **Ternary relation LUT (`64`-byte `uint8` table):** indexed by `(a << 3) | b` -> trit `0` (equal), `1` (cycle edge `min(|a-b|, 7-|a-b|) == 1`), `2` (non-edge).
   - **Bit-plane accumulation (`uint64` / `uint8` mask):**
     - `x = u ^ v`: early-exit skips matching coordinates via `tz = (x & -x).bit_length() - 1; lane = tz // 3`.
     - `non_edge = any(trit == 2)` -> entry `0` immediately (sparse skip!).
     - Otherwise `r = (edge_bits & L_mask).bit_count()` (`L_mask = (1 << (d - k)) - 1`), and weight is fetched from 9-entry LUT `u1_pow[r]` (`Q` coords contribute `1` on both trit `0` and `1`).
   - **Mod-`Z/256Z` fixed-point / RNS gradient engine:** Quantize simplex weights `p_i` onto `uint8` byte lanes `p_i \in \mathbb{Z}/256\mathbb{Z}` (or 4-limb `uint8[4]` base-256 unsigned integers = 32-bit exact fixed-point) and evaluate `M_{d,k} p` using **shift-add + popcount-indexed LUTs + byte-lane mod-256 carry propagation** — zero floating GEMM, zero BLAS.

2. **`Cay(S_5, S_{12})` & `H_9^k` Bit-Parallel Adjacency / `odd-F_1` Parity Packing (for `M38-T1B/C`):**
   - **`S_5` vertex (`uint16`):** 5 digits in `{0..4}` at 3-bit lanes `0, 3, 6, 9, 12` (15 bits total); strong product `G^{\boxtimes 2}` (`14,400` verts) fits in a single **`uint32`** (30 bits!).
   - **Adjacency bitset:** `uint64[2]` per vertex of `Cay(S_5, S_{12})` (`120` bits); triangle/common-neighbor counts = `(adj[u][0] & adj[v][0]).bit_count() + (adj[u][1] & adj[v][1]).bit_count()`.
   - **`H_9^k` `odd-F_1` parity tag (`uint8` lane):** pack each vertex's `{1,4}`-membership bit into `m_mask` (`k` bits, `k \le 8`), and its `1`-vs-`4` bit into `s_mask`. Then for any pair `(u, w)`:
     - `f1_mask = (m_mask[u] & m_mask[w]) & (s_mask[u] ^ s_mask[w])`
     - `f1_card = f1_mask.bit_count()` (`odd-F_1` iff `f1_card & 1 == 1`!)
     - Exact `(m(u), m(w), |S|)` `B_k`-orbit signature = `(m_mask[u].bit_count(), m_mask[w].bit_count(), f1_card)` in **3 bytes (`uint8[3]`)**, enabling lock-free parallel orbit bucketing across all 32 cores of `wick`.

### Weakest-Lemma Falsifier & Move 38–40 Proposals

- **Weakest-Lemma Falsifier (local Mac `< 5 s`, zero matmul):**
  - *Test F1 (already run, PASS):* Verify Krawtchouk dual identity `k = 2..10`, `8/20` Move 37B supermultiplicativity violations, `C_5^4` KF (`< 1e-14`), and `Cay(S_5, S_{12})` `K_4` partition (`30/30`).
  - *Test F2 (Move 38 gate):* Using the `uint32` bit-plane `C_7^d` kernel, test whether **`(4,1) \otimes p_*^{\otimes m}`** + `Z_7`-phase-shift perturbations push **`\Psi_{5,1} > 383.8035`** and **`\Psi_{6,1} > 1,273.3322`** — and specifically whether `\Psi_{d,1}/\vartheta_7^d` breaks past `0.955` toward `1.0` (refuting a constant `c_1 < 1` barrier) or saturates strictly below `1.0`.
- **Ranked Move 38 (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`):**
  1. **`M38-T1A` (`Track M`, zero-matmul `uint32`/`uint8 Z/256Z` coordinate/FW optimizer):** Re-run Move 37B's 8 violated `(d,k)` pairs seeded explicitly with `(d_1,k_1) \otimes (d_2,k_2)` and `u_1`-face uniform lifts `p \otimes p_*^{\otimes m}` (plus `P_4`-fiber phase-shift seeds), and extend **`(7,1), (7,2)`** (`N = 823,543`, sparse support `< 50k`) using the exact `L_mask`/`edge_bits`/`popcount` kernel. *Success:* monotonic `\Psi_{d,k}/\vartheta_7^d` across all `d \le 7`, testing whether `k = 1` climbs past `0.96+` and pinning `(6,3)` above the `1,263.83` `C_{23}` chord or certifying a tighter `\tau_{d,k}^{log}(\eta)` slope.
  2. **`M38-T1B` (`Paradox 1`, `C_5^5[S_5]` & `H_9^k` non-factorized bit-parallel engine):** Use the `uint32` packed `Cay(S_5, S_{12})` + `uint8[3]` `odd-F_1` orbit compressor to measure (a) the exact `D_5 \times S_5` orbit-compressed `vt'(C_5^5[S_5])` (confirming `29.001813` vs exact `29.0`), (b) `H_9^k` (`k = 2, 3`) **indefinite-difference** `Y_k - Y_1^{\otimes k}` spectral signature (confirming `Thm T1-PSD-Slack-Gap`), and (c) `C_5^5[S_5]^{\boxtimes 2}` (`14,400v`, compressed by `S_5 \wr \mathbb{Z}_2` + `D_5`) via zero-matmul primal/dual coordinate ascent (or explicitly flagging if any eigensolve step is needed, separating pure-bitwise combinatorial/orbit compression from solver backend).
  3. **`M39-T1` (`Track M` `S`-expansion `d \to \infty` lower/upper):** Test whether `f(\theta)` beats the linear chord `(1-\theta)\ln\vartheta_7 + \theta\ln C_{23}` at `\theta = 1/3, 1/2, 2/3`, and test whether a **zero-matmul `Z/256Z` multi-body parity-syndrome functional** on `C_7^d` produces any valid non-conic upper bound `< \vartheta(C_7)^d`.

---

## 5. Prior-Art Search Log (`AGENTS.md` Rule 2)

| Command Run | Result & Broken Assumption |
| :--- | :--- |
| `atlas_query.py --search "Schrijver non-conic Vrana positive map Wedderburn Track M"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "copositive multi-body operator algebra spectrum H_9"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "Krawtchouk supermultiplicativity Fekete Track M"` | `0` buckets, `0` seams. |
| `archive_search.py "T1-1* NoGo Wedderburn H_9 Schrijver C_5^5"` | `8` hits (Moves 35/37, Conv 8/9). None had `Thm T1-Krawtchouk-Lock`, `Cor T1-1*-NoGo-AllSeeds`, or `Cay(S_5, S_{12})` `K_4` partition. |
| `archive_search.py "Track M U20-2 Psi_d,k S-expansion"` | `8` hits (Stage 26 `U20-2`, Move 34C, Conv 8 `T1-2`). None checked Fekete supermultiplicativity of Move 37B (`8/20` violations) or `P_5` negativity. |
| `archive_search.py "Bucket 16 38 39 Vrana positive map submodular"` | `8` hits confirming finite-family locks (`S3` open). |
| `archive_search.py "Krawtchouk PSD slack indefinite H_9"` | `8` hits (Conv 7/8 `T1-1`, Move 30/37). Zero hits on Krawtchouk LP lock or indefinite-slack theorem. |
| `archive_search.py "Fekete supermultiplicativity Psi_{d,k} Track M"` | `8` hits (`ShannonC7/Fekete.lean`, `Stage 33/36`). Zero hits applying Fekete to Track M `Psi_{d,k}`. |
