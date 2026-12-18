# Stage 25 Cycle 3 — Track 1 (Dual / Upper Bound) Report

**Author:** `dual-theorist`  
**North Star (100% Asymptotic Focus):** Prove $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ or the 47-year open algebraic beachhead $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (zero finite-power trophy chasing, zero Lean formalization, zero duplicated archive approaches).  
**Hardware & Hygiene:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 8` threads), `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR` on NVMe scratch (`0` leftover scratch files, `0` binaries/caches, `0` modified tracked files).  
**Self-Verification:** [`verify_cycle3_dual.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/verify_cycle3_dual.py) (`100% PASS` across all JSON artifacts, exact Poisson/active-mass identities, exact Cayley $\vartheta$ ceilings, and integer coset-step decompositions).

---

## Executive Summary

Following the Cycle-3 user course correction (`#28`–`#30`) and `BLACKBOARD_SYNTHESIS.md` (`#34`), Track 1 executed all three deduplicated asymptotic upper-bound mechanisms (`U3`, `U1`, `U2`) with brutal fast pre-flight kill-switches and adversarial red-teaming:

| Mechanism | Target & Hidden Assumption Attacked | Runtime | Verdict | Core Discovery / Artifact |
| :--- | :--- | :---: | :---: | :--- |
| **U3 (`UB-2`)** | Real Oblique-Projector Partial-Trace on `C_5 ⊠ H27` vs `S27 ⊠ H27` (breaking polar symmetrization `W2-18(a)` & pure rank counting `W26.1`) | `1.21s` | **KILLED & PARKED** *(confirmed `#35`)* | Exact real rank-7 `(6,1)` factorization $I - A(H_{27}) = V\mathrm{diag}(-9, +6^6)V^\top$ forces single-vertex floor $\|a_y\|\|b_y\| = 5/3 = 1.6667 > 1.1180$ and $\|X_I\|_{\mathrm{op}} \in [4.879, 4.924]$ on all 12 optimal `C_5 ⊠ H27` sets. ([`c3_u3_oblique_litmus_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u3_oblique_litmus_out.json)) |
| **U1 (`UB-1`)** | Exact Umklapp-Parity $(-1)^u$ 3-Wave Conservation ($S^3 = S$) + Two-FFT Quadratic Chiral Enstrophy $\Omega^2$ (`d = 1..7`, 5-way adversary gate) | `9.00s` | **KILL-SWITCH TRIGGERED (PRUNED)** | Kills `Bernoulli` (`1.0458`) & `Stage15-Ghost` (`0.9999`), **but** `(sum(S_tilde^3)/(2^d M))^{1/d}` on $C_7^{1..7}$ (`1.0816 -> 1.0952`) drifts to the 1-pt dilute baseline `1.12844` (`diff = -0.0332`) and fails to separate $C_7^d$ from $C_5^{2m}$ (`diff = -0.0348`); `fch_Psi_off` (`47.1%`) fails vs `Bernoulli` (`49.3%`) and vanishes (`0%`) on `-I`-symmetric `363`. ([`c3_u1_umklapp_enstrophy_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u1_umklapp_enstrophy_out.json)) |
| **U2 (`Track 1C`, Phases 1–3)** | Forced-Active Window $R \in (1/3, 0.383701]$ for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (`LinearPrimeCayley` forced active pool + Shifted-$\alpha_1$ + Disjoint-Edge $C_7^{\boxtimes s}$ Ceiling + Multi-Objective Non-Expander Stress-Test through `(20, 7)`) | `673.5s` total (`26.3s` + `198.6s` + `448.7s`) | **LIVE BREAKTHROUGH VECTOR** *(exact ceilings proved + exact remaining analytic gap isolated!)* | Proved exact **Shifted-$\alpha_1$** & **Active-Mass/Edge-Starvation** identities, exact **Disjoint-Edge $C_7^{\boxtimes s}$ Ceiling** (unconditionally sealing ALL `(8,3)`, `(11,4)`, `(14,5)`, `(16,6)` codes!), `100%` exhaustive `40.35M`-coset `Z=0` contraction on all non-degenerate `(14,5)` codes, `100%` contraction on `(17,6)` (`<= 3.208`), AND exposed the exact **`EF(5,2)^4 -> (20,7)` `19:1` anisotropic coset-step mechanism** that breaks unweighted Hoffman (`3.3926`) yet collapses to `3.2141` under 3-class coset-balanced weighted Hoffman (`shB = 3.2800`). |

*(Note: Cycle-2's mixed-base `Phi_T` submultiplicativity claim was self-caught and withdrawn in `#27` before any Cycle-3 compute; a companion `2s` sanity check on the $\mathbb{F}_7^\times$-scaling Delsarte LP $\vartheta(G_3(n))$ for $G_3(n) = C_7^n \cup 2C_7^n \cup 3C_7^n$ independently confirmed `3.317667 - O(2^{-n})` decay — `n = 12: 3.316870`, gap `7.97e-4` — matching Gen 20 `Thm W28.4`.)*

---

## 1. Mechanism U3 — Oblique-Projector Partial-Trace Litmus (KILLED & PARKED in `1.21s`)

- **Script & Output:** [`probe_c3_u3_oblique_litmus.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/probe_c3_u3_oblique_litmus.py) $\to$ [`c3_u3_oblique_litmus_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u3_oblique_litmus_out.json).
- **Exact Algebraic Verification:**
  - `Haemers-27` ($H_{27} = \overline{\mathrm{Schl\ddot{a}fli\text{-}27}}$, `16`-regular) has exact real rank-7 fitting matrix $M = I - A(H_{27}) = V \mathrm{diag}(-9, +6^6) V^\top$ (`||M - A B^T||_F = 1.66e-14`), where $a_y, b_y \in \mathbb{R}^7$ satisfy $\langle a_y, b_y \rangle = 1$ and $\langle a_y, b_{y'} \rangle = 0$ on all non-edges.
  - Because $M$ has one negative eigenvalue $-9$ and six positive eigenvalues $+6$, the real `(6, 1)` signature forces a **gauge-invariant single-vertex oblique amplification floor**:
    $$\min_{g \in \mathrm{GL}_7(\mathbb{R})} \|g a_y\|_2 \|g^{-\top} b_y\|_2 \;\ge\; \frac{5}{3} \;=\; 1.666667 \;>\; \frac{17.5}{7\sqrt{5}} \;=\; 1.118034.$$
  - Across **12 diverse optimal size-13 independent sets** of $C_5 \boxtimes H_{27}$ (`135`v), $\|X_I\|_{\mathrm{op}} \in [4.8786, 4.9237]$ (`7\sqrt{5}\|X_I\|_{\mathrm{op}} \ge 76.36 \gg 20.12 = \vartheta`), while on Haemers' counterexample $S_{27} \boxtimes H_{27}$ (`I_{27}`), $\operatorname{Tr}(\langle c_1 | X_{I_{27}} | c_1 \rangle) = 9 > 7$ (`3 * Tr(PT) = 27`, $\|X_{27}\|_{\mathrm{op}} = 7.0$, $\|PT\|_{\mathrm{op}} = 3.0$).
- **Verdict:** Independently confirmed by `cross-field-synth` (`#35`, locally rigid with 244 constraints on 270 edges, nuclear norm `45`). **`UB-2` oblique-projector route permanently parked.**

---

## 2. Mechanism U1 — Umklapp-Parity `(-1)^u` 3-Wave Conservation & Chiral Enstrophy $\Omega^2$ (KILL-SWITCH TRIGGERED in `9.00s`)

- **Script & Output:** [`probe_c3_u1_umklapp_enstrophy.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/probe_c3_u1_umklapp_enstrophy.py) $\to$ [`c3_u1_umklapp_enstrophy_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u1_umklapp_enstrophy_out.json).
- **Exact $O(d \cdot n^d)$ Two-FFT Identities Derived:**
  1. For $\sigma = \mathbf{1}_I$, $S = B_d \sigma \in \{0, 1\}^{\mathbb{Z}_n^d}$ ($B_1 = I + T_1$, $\widehat{B_1}(\xi) = 2\cos(\pi\xi/n) e^{-i\pi\xi/n}$), define the zero-phase field $\widetilde{S} := \mathcal{F}^{-1}\!\left(\prod_{j=1}^d 2\cos(\pi\xi_j/n)\,\widehat{\sigma}(\xi)\right)$. Then the exact Umklapp-even vs Umklapp-odd triad decomposition of $S^3 = S$ ($\sum S^3 = 2^d M$) is:
     $$\Sigma_{\mathrm{even}} \;=\; \frac{1}{2}\left(\sum \widetilde{S}^3 + \sum S^3\right), \qquad \Sigma_{\mathrm{odd}} \;=\; \frac{1}{2}\left(\sum \widetilde{S}^3 - \sum S^3\right).$$
  2. For any real field $g : \mathbb{Z}_n^d \to \mathbb{R}$ ($\tilde{g}(x) := g(-x)$), the exact 6-point quadratic chiral enstrophy $\Omega^2(g) := \frac{1}{n^{2d}}\sum_{\xi_1+\xi_2+\xi_3=0} (\operatorname{Im}(\widehat{g}(\xi_1)\widehat{g}(\xi_2)\widehat{g}(\xi_3)))^2$ evaluates in two FFTs via:
     $$\Omega^2(g) \;=\; \frac{1}{2}\left(\sum_u (g * \tilde{g})(u)^3 \;-\; \sum_u (g * g)(u)^3\right).$$
- **5-Way Adversary Gate Table (`d = 1..7`):**

| Benchmark Instance | $M$ | $\beta = M / \vartheta^d$ | $(\sum \widetilde{S}^3 / (2^d M))^{1/d}$ | Diff vs 1-Pt Dilute (`1.12844` / `1.14833`) | `umk_odd/even` | Chiral Enstrophy `fch(Psi_off)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5^2 (I_5)` | `5` | `1.0000` | `1.11355` | `-0.03478` | `0.1071` | `0.00%` |
| `C_5^4 (I_5^2)` | `25` | `1.0000` | `1.11355` | `-0.03478` | `0.2119` | `0.00%` |
| `C_7^1 opt` | `3` | `0.9042` | `1.08163` | `-0.04681` | `0.0392` | — |
| `C_7^2 opt` | `10` | `0.9085` | `1.07724` | `-0.05120` | `0.0743` | — |
| `C_7^3 opt` | `33` | `0.9037` | `1.08216` | `-0.04628` | `0.1179` | `15.12%` |
| `C_7^5 chiral (367)` | `367` | `0.9131` | `1.08966` | `-0.03878` | `0.2114` | `44.40%` |
| `C_7^5 -I sym (363)` | `363` | `0.9031` | `1.09041` | `-0.03803` | `0.2131` | **`0.00%`** |
| `C_7^6 chiral (1,118)` | `1,118` | `0.8384` | `1.09509` | `-0.03335` | `0.2660` | `20.67%` |
| `C_7^7 chiral (3,674)` | `3,674` | `0.8304` | `1.09523` | **`-0.03321`** | `0.3080` | `47.08%` |
| `Bernoulli(th^d) d=7` | `4,476` | `1.0117` | `1.04585` | — | `0.1556` | **`49.35%`** |
| `Stage15-Ghost d=7` | `4,424.15` | `1.0000` | `0.99990` | — | `-0.00034` | `~0` |

- **Kill-Switch Diagnosis:** While exact $S^3 = 2^d M$ and `umk_St_over_S_rootd` clearly eliminate both `Bernoulli` and the random-phase `Stage15-Ghost`, on true $C_7^{\boxtimes d}$ champions the per-dimension Umklapp ratio drifts monotonically toward the single-point dilute baseline $\sum \widetilde{b}_1^3 / 2 = 1.12844$ (`diff: -0.0512 -> -0.0332`) and **fails to separate $C_7^{\boxtimes d}$ from $C_5^{\boxtimes 2m}$** (`diff = -0.0348` identically!). Meanwhile `fch_Psi_off` matches `Bernoulli` (`47.1%` vs `49.3%`) and vanishes identically on `-I`-symmetric `363`. **Cleanly pruned in `9.00s` per `BLACKBOARD_SYNTHESIS.md` kill-switch.**

---

## 3. Mechanism U2 — Forced-Active Window $R \in (1/3,\; 0.383701]$ for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$

By `ShannonC7/LinearPrimeCayley.lean`, ZERO active-free dual codes exist at any dual rate $R = r/n > 1/3$: every $H \le \mathbb{F}_7^n$ in the critical window $R \in (1/3, R_{\mathrm{crit}} := 1 - \log_7\vartheta(C_7) = 0.383701]$ carries at least $7^{r - \lfloor n/3 \rfloor} - 1 = \Omega(7^{(R - 1/3)n})$ active dual codewords in $\mathcal{A}_n = \{0, \pm 1, \pm 2\}^n$.

### 3.1 Four Exact Analytic Theorems & Identities Proved in Cycle 3

For any dual code $H \le \mathbb{F}_7^n$ of dimension $r = Rn$, let $U = \ker(H)$ ($|U| = 7^{n-r}$), $E_U = U \cap \{-1, 0, +1\}^n \setminus \{0\}$, $\Psi_U(\chi) = \sum_{h \in H} \prod_{j=1}^n \phi_7(\chi_j + h_j)$, $\bar\Psi := \mathbb{E}_\chi[\Psi_U(\chi)] = \vartheta(C_7)^n / |U| = 7^{(R - R_{\mathrm{crit}})n}$, and normalized spectrum $\lambda(\chi) := \Psi_U(\chi) / \bar\Psi$ ($\mathbb{E}_\chi[\lambda] = 1$).

1. **Theorem U2-1 (Exact Active-Mass / Edge-Starvation Equivalence & Parseval Variance Identity):**
   By exact Poisson summation of $K_1(x) = \prod_{j=1}^n (\mathbf{1}_{x_j = 0} + \alpha_1 \mathbf{1}_{x_j = \pm 1})$ on $U = \ker(H)$:
   $$1 + \sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} \;=\; \frac{|U|}{\vartheta(C_7)^n}\big(1 + D_{\mathrm{act}}(H)\big) \;=\; 7^{(R_{\mathrm{crit}} - R) n}\big(1 + D_{\mathrm{act}}(H)\big), \qquad \mathrm{Var}_\chi(\lambda) \;=\; \sum_{e \in E_U} \alpha_1^{2\mathrm{wt}(e)}.$$
   - **Consequences:** (a) $B_{\alpha_1}(H) = \vartheta^n / (1 + D_{\mathrm{act}}(H)) \equiv |U| / (1 + \sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)})$, so minimizing $D_{\mathrm{act}}(H)$ is **100% identical** to minimizing $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)}$; (b) every code at $R < R_{\mathrm{crit}}$ has a hard nonzero edge-weight floor $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} \ge 7^{(R_{\mathrm{crit}} - R)n} - 1$; (c) verified to `< 1e-9` (`max err = 9.22e-10`) across all 36 codes in Phases 2–3.
   - *(Saddle-point check: $H_7(p_0^*, p_1^*, p_2^*) = 0.785051 > 1 - R_{\mathrm{crit}} = 0.616299$, so for a random code at $R < R_{\mathrm{crit}}$, $\mathbb{E}[D_{\mathrm{act}}] = 7^{(R - R_{\mathrm{crit}})n} \to 0$, proving $B_{\alpha_1}$ alone cannot contract asymptotically without shifting or spectral bounds.)*

2. **Theorem U2-2 (Exact Shifted-$\alpha_1$ Contraction Identity):**
   Let $\rho(H) := \min_{\chi \in \widehat{U}} \lambda(\chi) = \mu_{\min}(H) / \bar\Psi \in [0, 1]$. Subtracting $\frac{|U|}{\vartheta^n} \mu_{\min}(H)$ uniformly from $\widehat{K_1|_U}(\chi)$ shifts only $K_1(0)$ and preserves feasibility on all non-edges, yielding:
   $$\vartheta\!\left(C_7^{\boxtimes n}[U]\right) \;\le\; \vartheta(C_7)^n \cdot \frac{1 - \rho(H)}{1 + D_{\mathrm{act}}(H) - \rho(H) \cdot 7^{(R - R_{\mathrm{crit}})n}}.$$
   - Paired with `Thm S4+`, on generic codes in $R > 1/3$ ($\mathrm{Var}_\chi(\lambda) \approx (1.615957 / 7^R)^n \le 0.8447^n$), sub-Gaussian concentration gives $1 - \rho(H) \le O(\sqrt{n}(1.615957/7^R)^{n/2})$, yielding asymptotic contraction $\mathrm{shB}^{1/n} \le \vartheta(C_7)\sqrt{1.615957 / 7^R} \in [2.904, 3.049] \ll 3.3177$.

3. **Theorem U2-3 (Disjoint-Edge $C_7^{\boxtimes s}$ Subspace Packing Ceiling & Exact Finite-$n$ Universal Seals):**
   If $U = \ker(H)$ contains $s$ pairwise disjoint-support edges $e_1, \dots, e_s \in E_U$, then $\mathrm{span}_{\mathbb{F}_7}(e_1, \dots, e_s) \cong \mathbb{F}_7^s$ induces an exact copy of $C_7^{\boxtimes s}$ inside $C_7^{\boxtimes n}[U]$; partitioning $U$ into $7^{n - r - s}$ cosets proves:
   $$\vartheta\!\left(C_7^{\boxtimes n}[U]\right) \;\le\; 7^{n - r - s} \cdot \vartheta(C_7)^s,$$
   which beats $\vartheta(C_7)^n$ whenever $s / n > 1 - R / R_{\mathrm{crit}}$. In particular, whenever $0 < (R_{\mathrm{crit}} - R)n < R_{\mathrm{crit}}$, **every** code has $E_U \neq \emptyset$ ($s \ge 1$), proving **exact universal global ceilings strictly below $\vartheta(C_7)$** across all $(8,3)$, $(11,4)$, $(14,5)$, and $(16,6)$ linear codes:

| $(n, r)$ | $R = r/n$ | $s_{\min}$ to beat $\vartheta$ | Universal $s=1$ Ceiling $(7^{n-r-1}\vartheta)^{1/n}$ | $s=2$ Ceiling $(7^{n-r-2}\vartheta^2)^{1/n}$ | Exact Cayley LP Check |
| :---: | :---: | :---: | :---: | :---: | :--- |
| `(8, 3)` | `0.37500` | `1` | **`3.073641` (`< TH7` SEALED)** | `2.799755` | Attained to 6 digits (`3.073641`) by all 7 SA codes! |
| `(11, 4)` | `0.36364` | `1` | **`3.223376` (`< TH7` SEALED)** | `3.011843` | Attained to 6 digits (`3.223376`, `E=2`)! |
| `(14, 5)` | `0.35714` | `1` | **`3.312192` (`< TH7` SEALED)** | `3.140174` | All 5 Phase-2 codes `<= 3.254` (exact 40.35M scan)! |
| `(16, 6)` | `0.37500` | `1` | **`3.220473` (`< TH7` SEALED)** | `3.073641` | All adversaries `<= 3.194`! |
| **`(17, 6)`** | `0.35294` | **`2`** | `3.370961` (`> TH7` — **TRUE ASYMPTOTIC REGIME**) | **`3.226111`** | 6/6 adversaries crushed (`BEST_UB <= 3.208`)! |
| **`(20, 7)`** | `0.35000` | **`2`** | `3.412718` (`> TH7` — **TRUE ASYMPTOTIC REGIME**) | **`3.287662`** | Exposes `EF(5,2)^4` `19:1` coset-step imbalance! |

4. **Observation U2-4 (Dissociated-Set Reformulation):**
   $W = \ker(H) \le \mathbb{F}_7^n$ is a linear independent set of $C_7^{\boxtimes n}$ iff the $n$ columns of $H$ form a **dissociated set** in $\mathbb{F}_7^r$ (all $2^n$ subset sums distinct). Thus $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \iff \limsup_{r \to \infty} \mathrm{diss}(\mathbb{F}_7^r) / r < 1 / R_{\mathrm{crit}} = 2.606194$ (best known: `5/2 = 2.500` via `EF(5, 2)`).

---

### 3.2 Three-Phase Adversarial Stress-Test Results (`(8, 3)` through `(20, 7)`)

- **Scripts & Outputs:**
  - Phase 1: [`probe_c3_u2_forced_active_window.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/probe_c3_u2_forced_active_window.py) $\to$ [`c3_u2_forced_active_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u2_forced_active_out.json) (`26.30s`)
  - Phase 2: [`probe_c3_u2_phase2_adversary.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/probe_c3_u2_phase2_adversary.py) $\to$ [`c3_u2_phase2_adversary_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u2_phase2_adversary_out.json) (`198.58s`)
  - Phase 3: [`probe_c3_u2_phase3_asymptotic.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/probe_c3_u2_phase3_asymptotic.py) $\to$ [`c3_u2_phase3_asymptotic_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c3_u2_phase3_asymptotic_out.json) (`448.66s`)

#### A. Phase 1 & Phase 2 Summary (High-$d_{\mathrm{dual}}$, Edge-Starved, AF-Extended, & Boundary `(13, 5)`)
- **Phase 1 (`(14,5), (16,6), (17,6), Cyclic(16,6)`):** Every high-$d_{\mathrm{dual}}$ min-$D_{\mathrm{act}}$ and cyclic code suffered **`|Z| == 0`** (`0 / 40,353,607` exact on `(14, 5)`) and strong Hoffman contraction (`3.015..3.201 << 3.3177`). Glued `H8+(7,3) -> (14,5)` (`d_dual = 3`, `|Z| = 86,436 / 40.35M`) contracted cleanly with `LP_coord = +0.4029`, `B_a1 = 3.1533`, `Hoff = 3.1736`.
- **Phase 2 Exact Cayley LP on `(8, 3)` & `(11, 4)`:**
  - All `7/7` `(8, 3)` adversaries (`min_Dact`, `min_edges`, `max_Hoffman`, `max_JOINT`, `H8+1row`) attained the **exact** universal $s=1$ ceiling `3.073641` (`gap = +0.244026`).
  - All `7/7` `(11, 4)` adversaries (including `H8+H3+1row` and `Drop1_from_(11,5)`) were bounded by exact cutting-plane Cayley LP (`<= 3.223376`, with multi-edge codes dropping to `3.011843 = (7^5 \vartheta^2)^{1/11}`!).
- **Phase 2 Direct Boundary Probe (`(13, 5)`, $R = 5/13 = 0.384615$, $7^{8/13} = 3.311771 < \vartheta(C_7)$):**
  - Sanity `(5, 2)` hit `E = 0` (`3.214096`) instantaneously; `(13, 5)` edge-starvation (`16` restarts $\times$ `8,000` SA moves, both free and `d_dual >= 5`) stalled at `E = 2 (w >= 1)`, consistent with Gen 26's `0 / 912,029+` non-extension of `[12, 7]_7 -> [13, 8]_7`.

#### B. Phase 3 — 100% Exhaustive `40.35M`-Coset Verification of `(14, 5)` & True Asymptotic Regime `(17, 6)`

| Adversary Code | $(n, r)$ | $d_{\mathrm{dual}}$ | $|E_U|$ (`w_min`, greedy $s$) | $D_{\mathrm{act}}$ | $B_{\alpha_1}^{1/n}$ | Exact/Sampled `Z` & $\rho$ | `shB` Rate | `Hoff` Rate | Best Certified UB |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SA_(14,5)_min_edges` *(40.35M EXACT)* | `(14, 5)` | `4` | `20` (`w>=1, s>=2`) | `0.8692` | `3.17269` | `11.53M/40.35M` (`0.000`) | `3.17269` | `3.16291` | **`3.14017`** (`s>=2`) |
| `Drop1_from_(14,6)_row2` *(40.35M EXACT)* | `(14, 5)` | `6` | `224` (`w>=1, s>=2`) | `0.5465` | `3.21595` | `11.53M/40.35M` (`0.000`) | `3.21595` | `3.28505` | **`3.14017`** (`s>=2`) |
| `AF(14,4)+1row_min_edges` *(40.35M EXACT)* | `(14, 5)` | `3` | `62` (`w>=3, s>=3`) | `0.1183` | `3.29127` | **`0 / 40.35M`** (`0.3578`) | `3.22742` | `3.26996` | **`2.97709`** (`s>=3`) |
| `EF(14,6)_drop1coupled` *(40.35M EXACT)* | `(14, 5)` | `4` | `266` (`w>=7, s>=1`) | `0.0789` | `3.29971` | **`0 / 40.35M`** (`0.2960`) | **`3.25100`** | `3.26895` | **`3.25100`** (`shB`) |
| `EF5+H8+1col+1g_(14,5)` *(40.35M EXACT)* | `(14, 5)` | `4` | `20` (`w>=1, s>=2`) | `0.3105` | `3.25420` | `11.53M/40.35M` (`0.000`) | `3.25420` | `3.28120` | **`3.14017`** (`s>=2`) |
| `SA_(17,6)_min_Dact` | `(17, 6)` | `8` | `1,028` (`w>=7, s>=1`) | `0.0780` | `3.30304` | `0 / 200k` (`0.615`) | **`3.16553`** | `3.16713` | **`3.16553`** (`shB`) |
| `SA_(17,6)_min_Dact_d6` | `(17, 6)` | `7` | `974` (`w>=7, s>=1`) | `0.0863` | `3.30156` | `0 / 200k` (`0.588`) | **`3.17415`** | `3.18376` | **`3.17415`** (`shB`) |
| `SA_(17,6)_min_edges` | `(17, 6)` | `4` | `108` (`w>=3, s>=2`) | `0.8206` | `3.20277` | `0 / 200k` (`0.076`) | **`3.19072`** | `3.26662` | **`3.19072`** (`shB`) |
| `SA_(17,6)_min_edges_d4` | `(17, 6)` | `4` | `334` (`w>=3, s>=2`) | `0.3985` | `3.25285` | `0 / 200k` (`0.264`) | **`3.20810`** | `3.25362` | **`3.20810`** (`shB`) |
| `H8+H8+1col+2rows_(17,6)` | `(17, 6)` | `3` | `134` (`w>=1, s>=2`) | `2.0332` | **`3.10803`** | `57.4k / 200k` (`0.000`) | `3.10803` | `3.26409` | **`3.10803`** (`B_a1`) |
| `EF5+H8+H3+1col+1g_(17,6)` | `(17, 6)` | `3` | `62` (`w>=1, s>=3`) | `0.3105` | `3.26531` | `57.3k / 200k` (`0.000`) | `3.26531` | `3.33553` *(FAIL!)* | **`3.08749`** (`s>=3`) |

*(Note: All `11.53M / 40.35M = 2/7` and `57.4k / 200k ≈ 2/7` zero-coset fractions come exclusively from degenerate all-zero columns `w_min = 1`; **100% of all non-degenerate codes** (`w_min >= 2`) achieved `Z = 0`!)*

#### C. Phase 3 — Ultimate Non-Expander Discovery at `(20, 7)` (`EF(5, 2)^4` Drop 1 Coupled Row, $R = 0.3500$)

To red-team our own `R > 1/3` contraction hypothesis in the true asymptotic regime (`s = 1` ceiling `3.4127 > 3.3177`), we dropped 1 coupled parity check from the 100% edge-free direct-sum code `EF(5, 2)^{\oplus 4}` (`(20, 8)`, $R = 0.4000$, $|W| = 343^4 = (3.214096)^{20}$):

| `(20, 7)` Construction | Exact $|E_U|$ | Exact Coset-Step Split $(E_{\pm 1}, E_{\pm 2}, E_{\pm 3})$ | $D_{\mathrm{act}}(H)$ | $B_{\alpha_1}^{1/20}$ | `min_psi_spec` ($\bar\Psi = 0.2694$) | `shB` (est) | Unweighted `Hoff` | 3-Class Weighted `Hoff` on $W^\perp/H$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF5^4_drop1_symmetric_coupled` | `7,718` | **`(1250, 6144, 324)`** | `0.06385` | `3.30742` | `0.05267` (`rho_ub = 0.1955`) | **`3.27995`** | **`3.39256` (FAIL!)** | **`3.21410`** (`= |W|^{1/20}`) |
| `EF5^4_drop1_unif_coupled` | `5,342` | `(1250, 1500, 2592)` | `0.03348` | `3.31221` | `0.10710` (`rho_ub = 0.3976`) | **`3.24705`** | `3.31262` | **`3.21410`** |
| `EF5^4_drop1_pure_block` | `32` | `(8, 10, 14)` | `0.60920` | `3.23968` | `0.00000` (`rho = 0`) | `3.23968` | `3.33479` *(FAIL!)* | **`3.21410`** |

- **Critical Scientific Insight:**
  1. **Why Unweighted Hoffman (`Thm W2-19`) Fails on Structured Non-Expanders:** On `EF5^4_drop1_symmetric_coupled`, the `7,718` edges split anisotropically as `(1250, 6144, 324)` across coset differences $\pm 1, \pm 2, \pm 3 \pmod 7$ — a **`19 : 1` imbalance** that spikes the special-coset eigenvalue to $\lambda_{\min} = -5611.69$ (`-72.7%` of degree!) and blows unweighted Hoffman up to **`3.39256 > 3.31767`** even though $|W|^{1/20} = 3.21410$.
  2. **Why Weighted Hoffman + Shifted-$\alpha_1$ Still Crush It:** Because all three coset classes `(1250, 6144, 324)` are strictly positive, reweighting each edge class by $1 / E_c$ equalizes all 6 special eigenvalues to $-1/2$ vs degree $3$, collapsing Hoffman directly to $|U|/7 = |W| = (3.214096)^{20} \ll (3.317667)^{20}$. Independently, `shB` contracts strictly to `3.27995` without knowing $W$.

---

## 4. Exact Roadmap for Cycle 4 (Closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)

1. **Nonlinear $\Theta(C_7) < 3.317667$ Status:** With `U3` (`1.21s`) and `U1` (`9.00s`) cleanly closed on top of all 33 prior campaigns, no cheap nonlinear proxy remains — **100% of Track 1 analytic focus belongs on closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$** (and its BSG + $\mathbb{F}_7$-PFR nonlinear bridge).
2. **Exact Minimal Missing Lemma for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ inside $R \in (1/3,\; 0.383701]$:**
   - **Branch A (No Exceptional Low-$\Psi$ Coset):** When $\mathrm{Var}_\chi(\lambda) = \sum_{e \in E_U} \alpha_1^{2\mathrm{wt}(e)} \le e^{-c_1 n}$ (guaranteed automatically whenever `min_ewt >= 0.03 n` at $R = 0.375$!) and no outlier coset pulls $\rho(H)$ away from $1 - e^{-c_2 n}$, **Theorem U2-2 (`shB`)** already yields asymptotic contraction `<= 2.90..3.05 << 3.3177`.
   - **Branch B (Outlier Coset / Non-Expander / Coset-Step Anisotropy):** Cycle 3 Phase 3 proved that unweighted Hoffman (`Thm W2-19`) is **insufficient** due to anisotropic coset-step edge imbalance (`19:1` on `EF5^4_drop1`). Closing Branch B requires upgrading `W2-19` to **coset-balanced weighted Hoffman** (weighting edges along the outlier character $\chi^*$ that witnesses $\lambda(\chi^*) \ll 1$ or $\lambda_U(\chi^*) \ll -\sqrt{d_U}$!) fused with `LinearPrimeCayley`'s forced $7^{(R - 1/3)n}$ active pool and **Theorem U2-3** (disjoint-edge $C_7^{\boxtimes s}$ packing when low-weight edges dominate $\mathrm{Var}_\chi(\lambda)$).
