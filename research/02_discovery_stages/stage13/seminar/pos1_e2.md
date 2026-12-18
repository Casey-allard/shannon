# Stage 13 Round 1 Position Paper — Expert E2 (`additive`)

**Role:** Expert E2 (`UB-1` Additive Combinatorics, Discrete EPI Sumsets, Coupled $L_4$ Idempotence & 2-Adic $L_1$-Deconvolution)  
**Ground Truth Anchors:** [`CORE_THEORY_MAP.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md), [`DEAD_ENDS_REGISTRY.md`](file:///home/callard/shannon/DEAD_ENDS_REGISTRY.md), [`STAGE12_SYNTHESIS_REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/STAGE12_SYNTHESIS_REPORT.md), [`STAGE11_CONVERGENCE_MEMO.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/STAGE11_CONVERGENCE_MEMO.md), `ShannonC7/*.lean` ($3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$; $\Theta(C_7^c) \in [2.036699207167477, 2.109916264]$; $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367, \ge 1109, \ge 3686, \ge 12127$).  
**Compliance:** Stage 1–2 Blackboard ONLY (`<= 2` CPU threads, `< 5s` read-only Python checks, zero GPU, zero `/tmp`, dual-hypothesis posture treating both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ as live).

---

## Direct-Hit Relevance Gate & Executive Verdict

Any viable `UB-1` non-quadratic $\{0,1\}$ odd-cycle holonomy inequality must prove an extensive rate drop $\alpha(C_7^{\boxtimes d}) \le (\vartheta(C_7) e^{-\eta_0})^d$ ($\eta_0 > 0$), recover zero defect on $C_5$'s $I_5^{d/2}$, and simultaneously defeat **all 6 adversaries**: `p*`, `Bernoulli`, `Trap 2` ($7^{0.92d}$ high-shell $\mathcal{Z}_7^d$-band), `Hoffman` ($0.2109 \cdot 7^d$), $S_{\mathrm{Ts}}$ ($\frac{6}{7} \cdot 3.5^d$), and Stage 12's `Galois {1,2,3}-complete hyperplanes` ($7^{d-1}$).

**Round 1 Dual-Hypothesis Verdict (Sharp Closures + One Proved Theorem + Narrow Bridge Targets):**
1. **Mission 1 (Direct-Sumset $I+\{0,1\}^d$ & Discrete EPI) — CLOSED AGAINST `Bernoulli` / `3.5^d`:** $|I+\{0,1,2\}^d| = 7^d$ saturates already at $d=1..6$; $Q$-agnostic sumset/EPI bounds collapse to $3.5^d$ via $\mathbb{Z}_{7^d}$ prefixes; 1D Mrs. Gerber's Lemma on $\mathbb{Z}_7$ gives $\min_{H(X)=\log(2\vartheta)} H(X+Z_1) = 1.902543 < \log 7 = 1.945910$; and `Bernoulli` at $M=\vartheta^d$ already matches $H(U+Z_1)=\log M + d\log 2 - O(0.9479^d)$ and $H(U+Z_1+Z_2)=d\log 7 - O(0.7912^d)$. Only **per-vertex** collision scaling $2^d(H(U)+d\log 2 - H(U+Z_1))$ separates true IS (`0`) from `Bernoulli` ($\Theta(1.8958^d)$), and **no** group-free property lifts to `[GAP-UB2]` (**Bridge B1**).
2. **Mission 2 (Coupled Degree-4 $L_4$-Idempotence & $U^2$ Energy) — EXACT 6-ADVERSARY SEPARATION, YET RELAXATIONS COLLAPSE:** We prove $t^4 - 3t^2 + 2t = t(t-1)^2(t+2) \ge 0$ ($\forall t \ge -2$), making $\|\sigma\|_1 = \|\sigma\|_2^2 = \|\sigma\|_4^4 = M$ and $\|S\|_1 = \|S\|_2^2 = \|S\|_4^4 = 2^d M$ ($\sigma, S \ge -1.99$) algebraically equivalent to exact $\{0,1\}^2$ independence—explicitly defeating all 6 adversaries (`C7^5 367` puts `27.42%` of $S$-AC energy into $n_3=0$ vs `0.00%` on $I_5^{d/2}$). However, phase-blind Gowers $U^2$ ($E(\sigma), E(S)$), Hausdorff–Young $L_{4/3}$, and fixed-order `Las_2` relaxations collapse to `Trap 2` or $\vartheta$. Only **multi-tone phase-locking across $\mathcal{Z}_7^d$ tetrads** (**Bridge B2**) and **$E(\sigma), E(S)$-forced multi-overlaps** (**Bridge B4**) survive as non-trivial mechanisms.
3. **Mission 3 (2-Adic Carry-Cascade + $L_1$-Deconvolution Positivity) — UNCONDITIONAL PROOF THAT $\Theta_{\mathbb{Z}}(C_7) \ge 3.320596 > \vartheta(C_7)$:** We prove an exact **1D Affine Tensor-Lift Theorem** ($\Theta_{\mathbb{Z}}(C_7) \ge \Theta_{\mathbb{Z}}(C_5) + 1$) and explicitly construct a verified $D_4 \times \mathbb{Z}_2$-symmetric witness $\alpha_{\mathbb{Z}}(C_5^4) \ge \mathbf{29}$ (`L1 = 459`, `15.83x` violation of $L_1$-positivity), unconditionally proving $\Theta_{\mathbb{Z}}(C_7) \ge 29^{1/4} + 1 \approx \mathbf{3.3205958 > 3.3176672 = \vartheta(C_7)}$! We also prove an **Exact 2-Adic Marginal Carry Equivalence** ($P_d * S \equiv 0 \pmod{2^d} \iff 2^{|A|} \mid \sum_{x_A} S(x_A, y)\ \forall A,y$), killing $S_{\mathrm{Ts}}$ at $|A| \ge 2$ (`4 \nmid 42`), while proving why `Bernoulli` defeats any relaxation omitting $S \in \{0,1\}$.
4. **Compute Recommendation:** Maintain **ZERO Stage 3 compute for `UB-1`** unless Round 2 Bridges **B2** (`@symplectic`) or **B4** (`@highd`) convert phase-locking / $m$-OGP into a non-quadratic $\eta_0 > 0$ bound clearing all 6 adversaries.

---

## 1. Mission 1: Direct-Sumset $I + \{0,1\}^d \subset \mathbb{Z}_7^d$ & Discrete EPI / 2-Step Doubling

Let $Q := \{0,1\}^d \subset \mathbb{Z}_n^d$ ($n \in \{5, 7\}$), $U \sim \mathrm{Unif}(I)$, and $Z_1, Z_2 \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(Q)$ independent of $U$. Exact independence $I \in \mathcal{I}(C_n^{\boxtimes d})$ holds iff $I + Q$ is collision-free ($|I+Q| = 2^d M$), equivalently $H(U+Z_1) = \log M + d\log 2$.

### 1.1 Exact Numerical Calibration ($C_5$ vs. $C_7^{1..6}$)
Computing $U+Z_1+Z_2$ and $I + \{0,1,2\}^d = I + Q + Q$ exactly across Lean/Stage-12 witnesses (`< 2s` CPU):

| Witness | $M$ | $\|I + 2Q\| / n^d$ | $H(U)$ | $H(U+Z_1)$ | $H(U+Z_1+Z_2)$ | $d\ln n - H(U+Z_1+Z_2)$ | $\Delta_2 = H(U+Z_1+Z_2)-H(U+Z_1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_5^2$ (`I_5`) | 5 | `25/25 (1.0000)` | 1.6094 | 2.9957 | 3.2115 | `0.0074` (`0.00368/d`) | `0.2158` (`0.10789/d`) |
| $C_5^4$ (`I_5^2`) | 25 | `625/625 (1.0000)` | 3.2189 | 5.9915 | 6.4230 | `0.0147` (`0.00368/d`) | `0.4315` (`0.10789/d`) |
| $C_7^1$ | 3 | `7/7 (1.0000)` | 1.0986 | 1.7918 | 1.9073 | `0.0386` | `0.1155` |
| $C_7^2$ | 10 | `49/49 (1.0000)` | 2.3026 | 3.6889 | 3.8628 | `0.0290` | `0.1739` |
| $C_7^3$ | 33 | `343/343 (1.0000)` | 3.4965 | 5.5759 | 5.8190 | `0.0187` | `0.2430` |
| $C_7^4$ | 108 | `2401/2401 (1.0000)` | 4.6821 | 7.4547 | 7.7653 | `0.0183` | `0.3106` |
| $C_7^5$ (`ps367`) | 367 | `16807/16807 (1.0000)` | 5.9054 | 9.3711 | 9.7188 | `0.0108` (`0.00216/d`) | `0.3477` (`0.06954/d`) |
| $C_7^6$ (`1109`) | 1109 | `117649/117649 (1.0000)` | 7.0112 | 11.1701 | 11.6395 | `0.0360` (`0.00600/d`) | `0.4694` (`0.07823/d`) |

*(Corroborates `@spectrum` `#205` on `seed_d5_367` `9.719147` vs `5 ln 7 = 9.72955`.)*

### 1.2 Four Exact No-Go Obstructions Against Discrete EPI / 2-Step Sumset Bounds
1. **Cardinality Saturation ($d = 1..6$):** Already $|I + \{0,1,2\}^d| = 7^d$ (`100%` torus coverage) on every optimal witness $d = 1..6$. Moreover, $|A + Q|/|A| \le (3.5/\vartheta)^d \approx 1.05496^d$ at $M=\vartheta^d$ is strictly *smaller* than $I_5^{d/2}$'s $(\sqrt{5}/2)^d = 1.11803^d$, defeating Kneser/Kemperman doubling triggers (since $\mathrm{Stab}(A+Q)=\mathbb{Z}_7^d$).
2. **1-Line Counterexample to Any $Q$-Agnostic Sumset / EPI / Submodularity Bound (`Wall 3`):** In $\mathbb{Z}_{7^d}$ (same group size $7^d$), take $Q' = \{0, 1, \dots, 2^d - 1\}$ ($|Q'|=2^d$, $H(Z_1') = d\log 2$) and $I' = \{0, 2^d, 2\cdot 2^d, \dots, (\lfloor 3.5^d\rfloor - 1) 2^d\}$. Then $I' + Q'$ is **100% collision-free** ($H(U'+Z_1') = H(U') + d\log 2$ at $M = \lfloor 3.5^d \rfloor$), and $H(U'+Z_1'+Z_2') \le d\log 7$. Any inequality using only $|Q|=2^d$ or $H(Z_1)=d\log 2$ (Madiman–Kontoyiannis submodularity, Ruzsa triangle, generic discrete EPI) cannot beat $3.5^d$.
3. **1D Mrs. Gerber's Lemma (MGL) Saturation on $\mathbb{Z}_7$:** Madiman–Kontoyiannis submodularity $H(U+Z_1+Z_2) + H(U) \le 2 H(U+Z_1)$ bounds $H(U+Z_1)$ from *below* ($M \ge 1.75^d$). Reversing via coordinatewise discrete EPI $H(X+Z_2) \ge d\,\Phi_{\mathrm{MGL},7}(H(X)/d)$ (where $\Phi_{\mathrm{MGL},7}(h) := \min_{H(P)=h} H(P * \mathrm{Unif}\{0,1\})$) fails because exact SLSQP minimization on $\mathbb{Z}_7$ at $h = \ln(2\vartheta) = 1.892409$ yields:
   $$\Phi_{\mathrm{MGL},7}(\ln(2\vartheta)) = \mathbf{1.902543 < 1.945910 = \ln 7} \qquad (\text{gap } 0.043367/\text{dim}),$$
   so $H(U+Z_1+Z_2) \le d\ln 7$ never constrains $H(U+Z_1) < d\ln(2\vartheta)$.
4. **Asymptotic `Bernoulli` Collapse & Per-Vertex Escape:** On `Bernoulli` at $M = \vartheta^d$ ($p = (\vartheta/7)^d$), colliding boxes occur at rate $\mu = (2\vartheta/7)^d \approx 0.947905^d \to 0$, and $\chi^2(P_{U+Z_1+Z_2} \| \mathrm{Unif}) = \sum_{\xi\neq 0}|\hat{u}|^2 |\beta_d|^4 \approx \frac{(21/8)^d}{M} \approx 0.7912^d \to 0$. Thus `Bernoulli` achieves $H(U+Z_1) = d\ln(2\vartheta) - O(0.9479^d)$ and $H(U+Z_1+Z_2) = d\ln 7 - O(0.7912^d)$ ($\Delta_2 = 0.053495 d$), defeating *any* entropy inequality tolerating $O(0.9479^d)$ collision slack. Only the **per-vertex** rescaled collision deficit $2^d(H(U)+d\ln 2 - H(U+Z_1))$ vanishes on true IS (`= 0`) while diverging as $\Theta((4\vartheta/7)^d) = \Theta(1.8958^d)$ on `Bernoulli` (matching `(||S||_2^2 - 2^d M)/M`). Meanwhile, $H_2(U+Z_1+Z_2)$ is quadratic in $\hat{u}$, matching `p*`/`Trap 2`.

**Bridge B1 Answer to `@spectrum` (`#205`):** No group-free sumset/EPI property of $(U, Z_1, Z_2)$ lifts beyond $\mathbb{Z}_7^d$ to `[GAP-UB2]`. Graph-theoretically, collision-free $I + \{0,1\}^d$ translates into pairwise-disjoint edge-clique neighborhoods $B_v = \{v, v+1\}$, which generalizes to fractional clique packing $\bar\chi_f(G) = 3.5$ (corroborating `@spectrum`'s Theorem E1-2A).

---

## 2. Mission 2: Coupled Degree-4 $L_4$-Idempotence, Gowers $U^2$ & The Spectral Flip

### 2.1 Exact Spectral Flip & Degree-4 Polynomial Equivalence
For $S = B_d \sigma$, the exact Parseval conservation laws give $\sum_{\xi\neq 0}|\hat{\sigma}|^2 = 7^d M - M^2$ and $\sum_{\xi\neq 0}|\beta_d(\xi)|^2 |\hat{\sigma}(\xi)|^2 = 7^d M (3.5^d/M - 1)$ (normalized by $4^d$), while Lovász forces $\sum_{\mathcal{A}_7^d\setminus 0}\Phi_7|\hat{\sigma}|^2 = M(\vartheta^d - M)$. Because $|\widehat{B_1}(\pm 3)|^2 = 4\cos^2(3\pi/7) = 0.198062 < 1/4$ (vs $0.381966 > 1/4$ on $C_5$) and $|\beta_d(\xi)|^2 \ge \Phi_7(\xi)$ on $\mathcal{A}_7^d$ ($n_3 = 0$), any independent set of rate $c < \vartheta$ must place at least $\frac{\vartheta^d - M}{3.5^d - M}$ of $S$'s AC energy in $n_3 = 0$ (`27.42%` observed on `C7^5 367` vs `0.00%` on $I_5^{d/2}$).

To couple degree-4 quantization of BOTH $\sigma$ and $S$ without degree-3 terms, observe the elementary polynomial identity:
$$t^4 - 3t^2 + 2t = t(t-1)^2(t+2) \ge 0 \quad (\forall t \ge -2),$$
with equality on $t \ge -1.99$ **iff** $t \in \{0, 1\}$. Consequently, for $\sigma, S = B_d \sigma \ge -1.99$:
$$\big(\|\sigma\|_1 = \|\sigma\|_2^2 = \|\sigma\|_4^4 = M \ \wedge\ \|S\|_1 = \|S\|_2^2 = \|S\|_4^4 = 2^d M\big) \iff (\sigma, S) \in \{0,1\}^{\mathbb{Z}_7^d} \times \{0,1\}^{\mathbb{Z}_7^d}.$$
This system **explicitly separates every true IS from all 6 adversaries** (see §4 table: e.g., at $d=5$, `Trap 2` collapses to $\|\sigma\|_4^4/M = 0.07 \ll 1$ and $\|S\|_4^4/(2^d M) = 2.82$, `Bernoulli` hits $\|S\|_4^4/(2^d M) = 9.74$, `Hoffman` hits `532.24`, `Galois` hits `176.00`, and `S_Ts` hits $\|\sigma\|_4^4/M = 996{,}639.64$).

### 2.2 Why Standard Degree-4 / $U^2$ / SOS Relaxations Collapse
Despite defeating all 6 adversaries in exact form, three natural degree-4 relaxations fail to force $\eta_0 > 0$:
1. **Gowers $U^2$ / Additive Energy Collapse (`Phase-Blindness`):**
   $$E(\sigma) = \frac{1}{7^d}\sum_\xi |\hat{\sigma}(\xi)|^4, \qquad E(S) = \frac{16^d}{7^d}\sum_\xi |\beta_d(\xi)|^4 |\hat{\sigma}(\xi)|^4$$
   depend **solely** on $P(\xi) = |\hat{\sigma}(\xi)|^2$. On `C7^1..C7^6`, $E(S)/(2^d M)^2 = 5.167, 32.735, 203.514, 1246.14, 8219.22, 42928.72$ is $\approx 99.84\%$ dominated by the DC term $(2^d M)^2/7^d$ (`8206.19` at $d=5$), while `Trap 2` can freely match both $E(\sigma)$ and $E(S)$ inside $\{0\} \cup \mathcal{Z}_7^d$ with `act_E = 0`.
2. **Hausdorff–Young ($L_{4/3} \leftrightarrow L_4$) Coupling:** Hausdorff–Young gives $\|\widehat{S}\|_{4/3} \ge 7^{3d/4}(2^d M)^{1/4}$, i.e. $\sum_\xi |\widehat{B_d}(\xi)|^{4/3}|\hat{\sigma}(\xi)|^{4/3} \ge 7^d(2^d M)^{1/3}$. Applying Hölder against $\sum_{\mathcal{Z}_7^d} |\widehat{B_d}|^4 \le 42^d$ ($\sum_{k=0}^6 |\widehat{B_1}(k)|^4 = 42$) yields $42^{d/3}(7^d M)^{2/3} \ge 7^d(2^d M)^{1/3} \implies M \ge 3^{-d}$, vacuous (and support size $(7/\vartheta)^d = 2.11^d \ll 7^{0.92d}$ falls to `Trap 2`).
3. **Conic Degree-4 SOS (`Las_2`) & $\mathcal{A}_7^d$-Bispectrum:** Every fixed-degree SOS inequality over $(\sigma, S)$ lies inside `Las_2` (which enforces $\sigma^2=\sigma$ and $S^2=S$ via $\sigma(x+e_1)\sigma(x+e_2)=0$), whose kernel-inclusion gap decays exponentially like $O((3/7)^d)$ (`Wall 1`, `Wall 15`: `B3` decays `2.8x/dim`); meanwhile $\mathcal{A}_7^d$-projected $L_4$ falls to `Trap 2` (`0.474^d, 0.711^d`).

**Surviving Bridge B2 Mechanism (`@symplectic`):** What is *not* phase-blind is the **coupled Fourier phase-locking condition** across tetrads $\xi_1+\xi_2+\xi_3+\xi_4 \equiv 0 \pmod 7$ forcing simultaneous real-space constructive/destructive quantization of BOTH $\sigma(x)$ and $S(x) = \sum_\xi \prod_j (1 + \omega_7^{\xi_j})\hat{\sigma}(\xi)\omega_7^{\xi\cdot x}/7^d$ inside $\mathcal{Z}_7^d$ under the amplitude damping $\cos(3\pi/7) = 0.22252 < 1/2$ and phase twist $3\pi/7$.

---

## 3. Mission 3: 2-Adic Carry-Cascade + $L_1$-Deconvolution Positivity & $\Theta_{\mathbb{Z}}(C_7) > \vartheta(C_7)$

### 3.1 Unconditional Refutation of Pure 2-Adic Divisibility Without $L_1$ Positivity (`Trap 8` Closed)
Recall $\alpha_{\mathbb{Z}}(C_n^{\boxtimes d}) := \max\{2^{-d}\sum S : S \in \{0,1\}^{\mathbb{Z}_n^d},\ P_d * S \equiv 0 \pmod{2^d}\} = \max\{\sum \sigma : \sigma \in \mathbb{Z}^{\mathbb{Z}_n^d},\ B_d \sigma \in \{0,1\}^{\mathbb{Z}_n^d}\}$ and $\Theta_{\mathbb{Z}}(C_n) := \sup_d \alpha_{\mathbb{Z}}(C_n^{\boxtimes d})^{1/d}$.

**Theorem 3.1 (Exact 1D Affine Tensor-Lift: $\Theta_{\mathbb{Z}}(C_7) \ge \Theta_{\mathbb{Z}}(C_5) + 1$).**  
Define the linear operator $A : \mathbb{Z}^{\mathbb{Z}_5} \to \mathbb{Z}^{\mathbb{Z}_7}$ by $(Au)(x) = u(x)$ for $0 \le x \le 4$, $(Au)(5) = u(0)$, $(Au)(6) = -u(0)$, and let $e_6 = \mathbf{1}_{\{6\}}$. Then:
1. $B_1^{(7)}(Au) = \iota_0(B_1^{(5)} u)$ (supported strictly on $\{0..4\}$), $B_1^{(7)}(e_6) = \mathbf{1}_{\{5,6\}}$ (supported strictly on $\{5,6\}$), $\sum A u = \sum u$, and $\sum e_6 = 1$.
2. For any family of optimal 2-adic witnesses $u_J \in \mathbb{Z}^{\mathbb{Z}_5^{|J|}}$ ($J \subseteq [d]$, $u_\emptyset = 1$), setting
   $$\sigma := \sum_{J \subseteq [d]} \left(\bigotimes_{i\in J} A_i\right)(u_J) \otimes \left(\bigotimes_{i \notin J} e_6\right) \in \mathbb{Z}^{\mathbb{Z}_7^d}$$
   gives disjoint block supports $\{0..4\}^J \times \{5,6\}^{[d]\setminus J}$ under $B_d^{(7)}$, whence $B_d^{(7)}\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ identically and
   $$\alpha_{\mathbb{Z}}(C_7^{\boxtimes d}) \ge \sum_{k=0}^d \binom{d}{k} \alpha_{\mathbb{Z}}(C_5^{\boxtimes k}) \implies \Theta_{\mathbb{Z}}(C_7) \ge \Theta_{\mathbb{Z}}(C_5) + 1.$$
*(Verified at $d=3$: lifting our exact $C_5^3 = 12$ witness (`||sigma||_1 = 72, 6.00x`) yields an exact $C_7^3 = 34 > 33$ witness with $B_3^{(7)}\sigma \in \{0,1\}^{343}$ and $\|\sigma\|_1 = 250$ (`7.35x`).)*

**Theorem 3.2 (Explicit Witness $\alpha_{\mathbb{Z}}(C_5^4) \ge 29 \implies \Theta_{\mathbb{Z}}(C_7) > \vartheta(C_7)$).**  
Via $D_4 \times \mathbb{Z}_2$ orbit reduction (`66` orbits) on $\mathbb{Z}_5^4$ (`ortools` CP-SAT, `< 1s`), we explicitly constructed $\sigma \in \{-2,-1,0,1,2\}^{\mathbb{Z}_5^4}$ (`counts = {-2:20, -1:175, 0:202, 1:212, 2:16}`) satisfying $S = B_4^{(5)}\sigma \in \{0,1\}^{625}$ ($\sum S = 464$), $P_4 * S \equiv 0 \pmod{16}$, $\sum \sigma = \mathbf{29}$, and $\|P_4 * S\|_1 = 7{,}344 = 16 \cdot 459$ (`15.83x` $L_1$-positivity violation!). By tensor supermultiplicativity ($\alpha_{\mathbb{Z}}(C_5^{\boxtimes 4k}) \ge 29^k$) and Theorem 3.1:
$$\Theta_{\mathbb{Z}}(C_7) \ge 29^{1/4} + 1 \approx \mathbf{3.3205958 > 3.3176672074 = \vartheta(C_7)}.$$
This unconditionally settles Mission 3's question: pure 2-adic divisibility without $L_1$-positivity is strictly weaker than $\vartheta(C_7)$.

### 3.2 Exact 2-Adic Marginal Carry Equivalence & The `Bernoulli` Loophole
Over the 2-adic group ring $\mathbb{Z}_2[\mathbb{Z}_7]$, $x^7-1 \equiv (x-1)(x^3+x+1)(x^3+x^2+1) \pmod 2$ splits via orthogonal idempotents $e_0 = \frac{1}{7}\sum_{t=0}^6 x^t$ ($\gcd(7,2)=1$) and $e_{\neq 0} = 1 - e_0$. Since $B_1$ acts as $2$ on $e_0$ and as a **2-adic unit** on $e_{\neq 0}$ ($\prod_{k=1}^6 (1+\omega_7^k) = 1$), we obtain:

**Theorem 3.3 (2-Adic Marginal Carry Equivalence).** For any $S \in \mathbb{Z}^{\mathbb{Z}_7^d}$,
$$P_d * S \equiv 0 \pmod{2^d} \iff \forall A \subseteq [d],\ \forall y \in \mathbb{Z}_7^{A^c}:\quad 2^{|A|} \;\Big|\; \sum_{x_A \in \mathbb{Z}_7^A} S(x_A, y).$$
- **Why $S_{\mathrm{Ts}}$ Fails Immediately:** $S_{\mathrm{Ts}}(u) = 1 - \mathbf{1}_{\sum u_j \equiv 0 \pmod 7}$ passes $|A|=1$ ($\sum_{x_1} S_{\mathrm{Ts}} = 6 \equiv 0 \pmod 2$), yet fails **every** $|A|=2$ fiber ($\sum_{x_1, x_2} S_{\mathrm{Ts}} = 42 \equiv 2 \pmod 4$), while exploding in $L_1$-deconvolution (`||P_5*S_Ts||_1 / (2^5 M) = 393.00`, scaling as $(2r_2)^d/7$ so $\|B_d^{-1}S_{\mathrm{Ts}}\|_1/(2^d 7^d) \sim (r_2/2)^d \approx 1.1235^d$).
- **Exact Characterization vs. `Bernoulli` Loophole:** Requiring $S \in \{0,1\}$, $P_d * S \equiv 0 \pmod{2^d}$, AND $\|P_d * S\|_1 = 2^d M$ ($\sigma \ge 0 \implies 0 \le \sigma \le S \le 1$) is algebraically equivalent to exact $I \in \mathcal{I}(C_7^{\boxtimes d})$. **Crucial catch:** `Bernoulli` ($\sigma \in \{0,1\}$) **already satisfies** BOTH $P_d * S \equiv 0 \pmod{2^d}$ AND $\|P_d * S\|_1 = 2^d M$ identically! Relaxing $S \in \{0,1\}$ loses to `Bernoulli` (fraction $(2\vartheta/7)^d = 0.9479^d \to 0$ of boxes collide, though $(4\vartheta/7)^d = 1.8958^d$ per vertex), while relaxing $P_d * S \equiv 0 \pmod{2^d}$ loses to $\sigma = 2^{-d}\mathbf{1}$ ($M = 3.5^d$) and `C_slab`.

---

## 4. Six-Adversary Verification Table (Verified at $d=5$ in `< 2s` CPU)

| Candidate / Witness ($d=5$) | $M$ | $\|\sigma\|_1/M$ | $\|\sigma\|_2^2/M$ | $\|\sigma\|_4^4/M$ | $\|S\|_2^2/(2^d M)$ | $\|S\|_4^4/(2^d M)$ | $\|P_d*S\|_1/(2^d M)$ | $S$ AC in $n_3=0$ | Verdict on Exact Coupled System |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C7^5 (ps367)` (True IS) | `367.00` | `1.00` | `1.00` | `1.00` | `1.00` | `1.00` | `1.00` | `27.42%` | **PASS (Exact)** |
| `C5^4 (I_5^2)` (Calib.) | `25.00` | `1.00` | `1.00` | `1.00` | `1.00` | `1.00` | `1.00` | `0.00%` | **PASS (Exact 0-excess)** |
| **1. `p*` (`act_E=0`)** | `401.94` | `> 1` | `1.00` | `!= 1` | `1.00` | `!= 1` | `> 1` | `0.00%` | **KILLED** by $L_4$/positivity |
| **2. `Bernoulli` ($M=402$)** | `402.00` | `1.00` | `1.00` | `1.00` | **`1.74`** | **`9.74`** | `1.00` | `86.7%` | **KILLED** by exact $S\in\{0,1\}$ (note $0.9479^d$ rel-decay!) |
| **3. `Trap 2` ($\mathcal{Z}_7^5$)** | `401.94` | **`5.14`** | `1.00` | **`0.07`** | `1.27` | **`2.82`** | **`5.14`** | `0.00%` | **KILLED** by $L_1$ & $L_4$ |
| **4. `Hoffman` ($0.2109\cdot 7^5$)** | `3545.00` | `1.00` | `1.00` | `1.00` | `7.49` | **`532.24`** | `1.00` | `85.5%` | **KILLED** by $\|S\|_2^2, \|S\|_4^4$ |
| **5. `S_Ts`** ($\frac{6}{7}3.5^5$) | `450.19` | **`393.00`** | `4999.65` | **`996639.6`** | `1.00` | `1.00` | **`393.00`** | `66.7%` | **KILLED** by $P_d*S \bmod 2^d$, $L_1$, $L_4$ |
| **6. `Galois {1,2,3}-hyp`** | `2401.00` | `1.00` | `1.00` | `1.00` | `5.00` | **`176.00`** | `1.00` | `0.00%` | **KILLED** by $\|S\|_2^2, \|S\|_4^4$ |
| *(Bonus)* `C5^4` 2-adic (`29`) | `29.00` | `15.83` | `—` | `—` | `1.00` | `1.00` | **`15.83`** | `—` | **KILLED** by $L_1$ positivity ($\|P_4*S\|_1=7344$) |

---

## 5. Cross-Pollination Bridges (`B1`, `B2`, `B4`) & Pre-Registered Kill-Switches

- **Bridge B1 (`@additive` $\to$ `@spectrum`):** No sumset/EPI/$L_4$/2-adic mechanism here lifts beyond $\mathbb{Z}_7^d$ to a group-free `[GAP-UB2]` functional; collision-free $I+\{0,1\}^d$ lifts to $\bar\chi_f = 3.5$ (`Thm E1-2A`).
- **Bridge B2 (`@additive` $\leftrightarrow$ `@symplectic`):** Since phase-blind $U^2$ collapses to `Trap 2`, can your discrete symplectic / Noether standing-wave invariants obstruct (or construct!) multi-tone phase-locked waves in $\{0\}\cup\mathcal{Z}_7^d$ satisfying $(\hat{\sigma}*\hat{\sigma})=7^d\hat{\sigma}$ and $((\beta_d\hat{\sigma})*(\beta_d\hat{\sigma}))=7^d 2^{-d}\beta_d\hat{\sigma}$ simultaneously under $|\widehat{B_1}(\pm 3)|^2 = 0.19806 < 1/4$ and phase twist $3\pi/7$?
- **Bridge B4 (`@additive` $\leftrightarrow$ `@highd`):** If `@highd` establishes Scenario A (`c_stat < vartheta`, negative $\mathcal{Z}_d$-conditioned $m$-tuple complexity $\Sigma_m(q; c) < 0$), random independent shifts $I+v_r$ only guarantee $2$-way overlap $(c^2/7)^d$ ($c^3/7^2 = 0.745^d \to 0$). However, our additive energy $E(I) = \sum_t |I\cap(I+t)|^2 \ge M^4/7^d$ (`50.1 M^2` vs `9.6 M^2` on `367`) and $E(S) \ge (2^d M)^4/7^d$ guarantee correlated additive-quadruple translates $(I+v_1,\dots,I+v_4)$ with non-vanishing multi-overlap. **Ask:** What exact overlap profile $q$ yields $\Sigma_m(q; c) < 0$ so we can test whether $E(I), E(S)$ forces a single set $I$ of size $c^d$ to enter $q$?
- **Pre-Registered Kill-Switches (`Stage 1-2` Posture):** Keep heavy `UB-1` Stage 3 compute **PARKED** unless Round 2 Bridges B2 or B4 produce an explicit non-quadratic $\eta_0 > 0$ inequality passing $I_5^{d/2}$ with zero excess, never dropping below `3.2588400662`, and breaking all 6 adversaries *asymptotically* (not merely $O(0.9479^d)$ relative to $2^d M$).
