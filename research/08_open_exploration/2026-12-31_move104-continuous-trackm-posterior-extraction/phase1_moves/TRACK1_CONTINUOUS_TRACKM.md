# Track 1 — `S1` $\leftrightarrow$ `S6` (`Track M`) Continuous Non-Conic Positivity & Fluid-Collapse Dual Attack

**Campaign:** Move 104 (`2026-12-31_move104-continuous-trackm-posterior-extraction`) · **Milestone:** 1 · **Seams:** `S1` (Upper, $\Theta < \vartheta$) $\leftrightarrow$ `S6` (`Track M`)  
**Source Baseline:** `f5274628bb3ddc662f433bac0f0723ef9f8512e7` (`origin/main`)  
**Builds on:** [`S1_HARD_PHASES_AND_TRACKM.md`](../../2026-12-31_move103-s1-s3-s4-cross-seam-push/phase1_moves/S1_HARD_PHASES_AND_TRACKM.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md), [`PROOF_NOTE_M91.md`](../../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md), [`PROOF_NOTE_M94.md`](../../2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/PROOF_NOTE_M94.md)  
**Standalone Verifier:** [`checks/check_track1_continuous_trackm.py`](../checks/check_track1_continuous_trackm.py) (`PASS`, `-W error`, single-threaded)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

### 1.1 Prior-Art Lookup & Broken Assumption Statement
- **Queried:** `atlas_query.py --open-seams`, `atlas_query.py --search`, and `archive_search.py` for `"Track M mixed-mode Bochner"`, `"fluid collapse Fejer Markov keyed"`, `"linear capacity C_7"`, and `"C_5^4 KF C_{4,2}"`.
- **Closed Prior-Art Buckets Referenced:** `B09` (Fourier hypercontractivity & Motzkin–Straus saddle), `B12` ($U^2$/$L^4$ additive energy), `B17`–`B19`, `B27` (fixed-$k$ Track M collapse), `B35` (Kelley–Meka), `B45` ($u_1$-face positivity kills), `B49`/`S2` (6-block tracial collapse), `M91` `Thm 91-2a` (fixed-level Parrilo $\mathcal{K}_1$ collapse), `M103` (universal `DNN` collapse to $T^d$ and $\mathcal{P}_d$ $u_1$-face drop below $\alpha(C_7^3)=33$).
- **Broken Closed Assumptions:** We drop fixed-$k$ (`B27`), conic `PSD`/`DNN` relaxations (`M103`), $0/1$ indicator flatness (`HARD_PHASES` retired), and exact $u_1$-face restriction $\mathcal{P}_d$ (`M103`), attacking continuous simplex minimizers $p \in \Delta(\mathbb{Z}_7^d)$ directly on $(M_{d,k})_{\mathrm{sym}}$ ($k/d \to \theta \in (0,1)$) and $K_s^{\otimes d}$ ($s \in (u_1, 1)$).

### 1.2 Implication Challenge (`AGENTS.md` Rule 2)
- **Quantifiers & Rates:** Let $\Psi_{d,k}^{\mathrm{sym}}(C_7) := (\min_{p \in \Delta} p^\top (M_{d,k})_{\mathrm{sym}} p)^{-1} \ge \alpha(C_7^d)$ and $m_d(s) := \min_{p \in \Delta} p^\top K_s^{\otimes d} p$ for $K_s = I + sA_7$. By `S6_TRACKM_EQUIVALENCE.md`, proving $\limsup_{d\to\infty} \frac{1}{d}\ln \Psi_{d,k}^{\mathrm{sym}}(C_7) < \ln\vartheta_7$ at proportional $k/d \to \theta \in (0,1)$ is equivalent to $\liminf_{d\to\infty} \frac{1}{d}\ln m_d(s) > -\ln\vartheta_7$ on an interval in $(u_1, 1)$ and **immediately proves $\Theta(C_7) < \vartheta(C_7)$**. Conversely, constructing a continuous family $p_d \in \Delta(\mathbb{Z}_7^d)$ achieving $\frac{1}{d}\ln(p_d^\top K_s^{\otimes d} p_d) \to -\ln\vartheta_7$ at fixed $s \in (u_1, 1)$ refutes `S1` $m_d(s)$ and `Track M` $\Theta_{\mathrm{mix}}$ without settling $\Theta(C_7) = \vartheta(C_7)$ (continuous densities need not round to $0/1$ codes).
- **Adversarial Audit (`self` independent reviewer, `532ca779`):** Audited every identity, `C_5^4` KF exact arithmetic, Markov reciprocal conventions, $E_{\mathrm{add}}$ Cauchy–Schwarz bounds, and warm-started `M91` Fiber-Gram off-face minimums (`0.315819` at $m=2$), confirming the exact separation between settled obstructions and the first missing implication (§4).

---

## 2. Part (a) — Fluid-Collapse Falsifiers & Dimensional Scaling ($d=2..5$)

### 2.1 Candidate Continuous Families on $K_s^{\otimes d}$ ($s \in (u_1, 1)$)
1. **Product Distributions $q^{\otimes d}$ (`proved (written proof, independently reviewed)`):**  
   Since $K_s = (1-\lambda)L_{u_1} + \lambda Q_{C_7}$ with $\lambda = \frac{s-u_1}{1-u_1} \in (0,1)$, and every $q \in \Delta(\mathbb{Z}_7)$ satisfies $q^\top L_{u_1} q \ge \vartheta_7^{-1}$ and $q^\top Q_{C_7} q \ge \alpha(C_7)^{-1} = 1/3$,
   $$m_1(s) = \min_{q \in \Delta(\mathbb{Z}_7)} q^\top K_s q \ge \frac{1-\lambda}{\vartheta_7} + \frac{\lambda}{3} > \vartheta_7^{-1} \qquad \forall s \in (u_1, 1].$$
   Hence $\frac{1}{d}\ln((q^{\otimes d})^\top K_s^{\otimes d} q^{\otimes d}) \ge \ln m_1(s) > -\ln\vartheta_7$ uniformly in $d$. Exact 1D optimization confirms the 4-vertex $K_2 \sqcup 2K_1$ minimizer gives $m_1(s)^{-1} = \frac{2(2+s)}{1+s}$ for $s \ge 1/\varphi \approx 0.618034$ (`3.212121` at $0.65$, `3.176471` at $0.70$, `3.142857 = 22/7` at $0.75$, `3.111111` at $0.80$, `3.052632` at $0.90$), and a 5-vertex $K_2 \sqcup K_2 \sqcup K_1$ minimizer gives `3.258065` at $s = 0.60$.
2. **Doubly-Stochastic Circulant Smoothing $W^{\otimes d} p$ (`proved (written proof, independently reviewed)` for Lemma X4; `numerical` on $\{0,\pm 3\}^k$):**  
   Any circulant smoothing kernel $W_i \in \mathrm{Circ}(\Delta(\mathbb{Z}_7))$ multiplies $|\widehat{p}(\xi)|^2$ by $\prod_i |\widehat{w_i}(\xi_i)|^2 \le 1$ while fixing $\widehat{w_i}(0)=1$. If $w_i$ kills the positive-eigenvalue modes $\xi_i \in \{\pm 1, \pm 2\}$, `Lemma X4` (`M102`) forces $|\widehat{w_i}(\pm 3)|^2 \le u_1^2 < u_1$. On the $\{0,\pm 3\}^k$ Fourier subspace (equivalently the $u_1$-face $\mathcal{P}_k$), `HiGHS` + Frank–Wolfe gives $\min_{p \in \mathcal{P}_k} p^\top Q^{\otimes k} p = 2.793251^{-1}$ ($k=1$, `0.358006`), $8.064574^{-1} = 2.839819^{-2}$ ($k=2$), and $22.072533^{-1} = 2.805115^{-3}$ ($k=3$), far below $\vartheta_7^k$. *(Scope caveat: when $W$ leaves $\{\pm 1, \pm 2\}$ active or $p$ is correlated across coordinates, no general all-$d$ no-go holds from `Lemma X4` alone, though Fejér smoothing of $I_{33}$ at $s=0.70$ degrades monotonically `3.2075 -> 3.1146 -> 3.0003 -> 2.9254`.)*
3. **Linear Subspaces $H \le \mathbb{F}_7^d$ (`proved (written proof, independently reviewed)` collision identity):**  
   For any $p_H = \mathbf{1}_{x_0+H}/|H|$ and $s > u_1$,
   $$p_H^\top K_s^{\otimes d} p_H = p_H^\top L_{u_1}^{\otimes d} p_H + \frac{1}{|H|}\sum_{h \in H \cap (\{0,\pm 1\}^d \setminus \{0\})} \left(s^{\mathrm{wt}(h)} - u_1^{\mathrm{wt}(h)}\right).$$
   Every colliding vector adds strictly positive excess above $p_H^\top L_{u_1}^{\otimes d} p_H \ge \vartheta_7^{-d}$ (`d3_k2` gives `3.074535`, `d4_k2` gives `2.645751` at $s=0.70$). Collision-free linear codes give $p_H^\top K_s^{\otimes d} p_H = |H|^{-1}$ (e.g., `(5,3)` gives `3.2141`, and on $K_{0.70}$ `d5_k3` gives `2.971630`); note global $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ remains open only for high-rate active-free codes with $d^* \ge 6$ (`cycle35`).
4. **Stationary 1-Step Markov Chains on $\mathbb{Z}_7^d$ (`numerical`):**  
   For any row-stochastic $P \in \mathbb{R}_{\ge 0}^{7 \times 7}$, the pair transfer operator $T_P$ ($(T_P)_{(x,y),(x',y')} = P(x,x')P(y,y')K_s(x',y')$, i.e. $T_P(M) = P(K_s \circ M)P^\top$) controls the asymptotic rate via $\rho(T_P)$. Multi-start `L-BFGS-B` (`18`–`25` starts on the $49$-parameter softmax) yields $\min_P \rho(T_P) = m_1(s)$ to `< 1e-6` (`0.31132081` vs `0.31132075`, inv `3.212121` at $s=0.65$; `0.31818208` vs `0.31818182`, inv `3.142855` at $s=0.75$; `0.32456153` vs `0.32456140`, inv `3.081080` at $s=0.85$), matching $C_5$ (`min_P rho(T_P)^{-1} = m_1(s)^{-1} = 2.176470` at $0.70$ and `2.000000` at $1.00$). Note this is **not** a proof for arbitrary $P$ or multi-step/time-inhomogeneous chains.
5. **Single-Layer Nonlinear Keyed-Flat Distributions $p(x_1, x_2) = p_A(x_1) p_B(x_2 - f(x_1))$ (`proved (written proof, independently reviewed)` diagonal bound; `numerical` on $C_7^4$):**  
   Because $K_s \ge 0$ entrywise and is circulant, dropping $x_1 \neq x_1'$ terms yields the exact lower bound
   $$p_{\mathrm{KF}}^\top K_s^{\otimes (d_1+d_2)} p_{\mathrm{KF}} \ge \left(\sum_{x_1} p_A(x_1)^2\right)\left(p_B^\top K_s^{\otimes d_2} p_B\right).$$
   For sparse $p_A$ (`supp <= 10` in $d_1=2$, e.g. $I_{10}$ or $p_{2,1}^*$), $\sum p_A^2$ keeps the product below $\vartheta_7^4$; explicitly testing quadratic shifts on $C_7^4$ at $s=0.70$ gives `(p_KF^T K_{0.70} p_KF)^{-1/4} = 3.162278` (`IS10 x IS10`) and `3.215621` (`p21_sym x p21_sym`), both `< vartheta_7`. *(Loophole explicitly preserved: if $\|p_A\|_2^2 \le \vartheta_7^{-d_1}$ via dense support $\ge 12$, or in multi-layer/tree-keyed families $p(x_1,\dots,x_r) = \prod_t p_t(x_t - f_t(x_{<t}))$, diagonal truncation loses exponentially in depth $r$ and cannot rule out collapse.)*

### 2.2 Seeded Dimensional Scaling of $\Psi_{d,k}^{\mathrm{sym}}(C_7)$ ($d = 2..5$) vs $C_5$, $G_{27}$, and Nulls (`numerical`)
Non-convex unseeded Frank–Wolfe/softmax gets trapped **below** $\alpha(C_7^d)$ for $d \ge 4$ (`86.15 < 108` at `(4,2)`, `265.98 < 367` at `(5,2)`) and even below $25$ on $C_5(4,2)$ (`22.25 < 25`). Seeding Pairwise Frank–Wolfe (using exact FFT matrix-free circulant contractions, plus `L-BFGS-B` softmax at $d \le 3$) with verified IS witnesses (`I_10, I_33, I_108, I_367`) and perturbed Dirichlet starts yields clean KKT primal lower bounds that **beat uniform and random-Dirichlet null controls** at every $(d,k)$:

| Target $(d,k)$ | $\alpha_{\mathrm{seed}}$ | $\Psi_{d,k}^{\mathrm{sym}}$ LB | $d$-th Root | KKT Slack | Unif Null | Dirichlet Max | `unc` | $\delta_{\mathrm{face}}$ | $\mathcal{C}_{d,k}^{\mathrm{mix}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_7 (2,1)$ | `10` | `10.286208` | `3.207212` | `2.4e-14` | `7.7412` | `7.2922` | `0.126404` | `0.000126` | `-0.029313` |
| $C_7 (3,1)$ | `33` | `33.294550` | `3.217049` | `1.4e-07` | `25.6828` | `24.4284` | `0.038615` | `0.000327` | `-0.008907` |
| $C_7 (3,2)$ | `33` | `33.000000`* | `3.207534` | `1.4e-17` | `18.0629` | `17.5296` | `0.053419` | `0.000247` | `-0.023363` |
| $C_7 (4,1)$ | `108` | `110.160771` | `3.239715` | `5.0e-05` | `85.2070` | `82.7285` | `0.011730` | `0.000112` | `-0.002764` |
| $C_7 (4,2)$ | `108` | `108.500756` | `3.227440` | `1.4e-11` | `59.9265` | `58.8626` | `0.016472` | `0.000036` | `-0.007291` |
| $C_7 (4,3)$ | `108` | `108.235629` | `3.225467` | `2.9e-10` | `42.1467` | `41.7661` | `0.019825` | `0.000002` | `-0.010587` |
| $C_7 (5,1)$ | `367` | `373.205287` | `3.268809` | `6.3e-05` | `282.6885` | `278.2817` | `0.003537` | `0.000030` | `-0.000888` |
| $C_7 (5,2)$ | `367` | `369.330729` | `3.261993` | `1.0e-05` | `198.8163` | `196.7422` | `0.005025` | `0.000010` | `-0.002328` |
| $C_7 (5,3)$ | `367` | `368.159492` | `3.259922` | `5.9e-06` | `139.8286` | `138.8149` | `0.007041` | `0.000005` | `-0.004330` |

*\*Note: `I_33` is itself an exact KKT point on $C_7(3,2)$; `M103` `check_s1_hard_phases_trackm.py` reached `33.254304` (`3.215753`) on a separate perturbed branch. Direct `S1` $m_d(s)^{-1/d}$ (`d=1..5`) likewise climbs monotonically toward $\Theta(C_7)$ (`s=0.60`: `3.2581 -> 3.2746 -> 3.2640 -> 3.2664 -> 3.2751`; `s=0.70`: `3.1765 -> 3.2224 -> 3.2127 -> 3.2317 -> 3.2628`).*  
- **Calibration Controls:** `C_5 (5,2)` seeded from `C_5^4 KF x I_2` reaches `53.235500` (`root = 2.214319 < sqrt(5)` because $d=5$ is odd, while even $d=2m$ hits $5^m$); `G_27 (2,1)` reaches `42.142857 = 295/7` (`36 < 42.1429 < 54 < 81`), and `G_27 (3,1)`, `(3,2)` reach `315.321169` (`< 9^2 \cdot 7 = 567`) and `216.000000` (`< 9 \cdot 7^2 = 441`).

---

## 3. Part (b) — Non-Conic Bochner, Cubic-Galois, `M94` Separators & `M91` Fiber-Gram Tests

### 3.1 Exact 3-Term Fourier–Gram Decomposition & Mandatory `C_5^4` KF Calibration
For any $p \in \Delta(\mathbb{Z}_q^d)$ (`\widehat{p}(0)=1`), $\lambda_Q(0)=3$ and $\lambda_L(0) = q/\vartheta_q$ yield the exact identity (`proved (written proof, independently reviewed)`):
$$p^\top (M_{d,k})_{\mathrm{sym}} p = \underbrace{\binom{d}{k}^{-1} \sum_{|S|=k} \vartheta_q^{-(d-k)} p_{Q,S}^\top Q_{C_q}^{\otimes k} p_{Q,S}}_{\mathrm{unc}(p)} \;+\; \underbrace{\binom{d}{k}^{-1} \sum_{|S|=k} \left(\frac{3}{q}\right)^k \!\left(p_{L,S^c}^\top L_{u_1}^{\otimes(d-k)} p_{L,S^c} - \vartheta_q^{-(d-k)}\right)}_{\delta_{\mathrm{face}}(p) \ge 0} \;+\; \mathcal{C}_{d,k}^{\mathrm{mix}}(p).$$
- **Mandatory `C_5^4` KF Exact Calibration (`computer-assisted (exact arithmetic)`):** Evaluating `c5_nonlinear_keyed_flat_4d()` (`pts = (u, 2u, v+u^2, 2v)`) in `fractions.Fraction`:
  - $S=(0,1)$: `unc = 1/25`, `C_mix = 0`.
  - $S \in \{(0,2), (0,3), (1,2), (1,3)\}$: `unc = 9/125`, `C_mix = -4/125`.
  - $S=(2,3)$: because $u^2 \bmod 5 \in \{0,1,4\}$ has multiplicities $(1,2,2)$, $p_{Q,(2,3)}$ is **not** uniform, giving `unc = 41/625` and `C_mix = -16/625`.
  - **Exact Symmetrized Average:** $\mathrm{unc} = \mathbf{41/625}$, $\delta_{\mathrm{face}} = \mathbf{0}$, $\mathcal{C}_{4,2}^{\mathrm{mix,sym}}(p_{\mathrm{KF}}) = \mathbf{-16/625} = -0.0256$, total $= \mathbf{1/25} = \vartheta_5^{-4}$ (`exact KKT`, `Psi_{4,2}^{sym} = 25.0`). *(This corrects the `-2/75` figure from assuming 5 uniform subsets.)*

### 3.2 Exact Failure Modes of Candidate Coupling Inequalities
1. **Autocorrelation Bochner LP Collapse (`proved (written proof, independently reviewed)`):**  
   Define $r_{\mathrm{Lov}}(\Delta) := \frac{7}{\vartheta_7} (X_{\mathrm{Lov}})_{0,\Delta}$ on $\mathbb{Z}_7$. Then $r_{\mathrm{Lov}} \ge 0$, $\sum_\Delta r_{\mathrm{Lov}}(\Delta) = 1$, $\widehat{r_{\mathrm{Lov}}}(k) \ge 0$, and $R := r_{\mathrm{Lov}}^{\otimes d}$ (corresponding to $(X_{\mathrm{Lov}}/\vartheta_7)^{\otimes d} \in \mathrm{DNN}_{7^d}$) satisfies $\langle (M_{d,k})_{\mathrm{sym}}^{\mathrm{circ}}, R \rangle = \vartheta_7^{-d}$ **identically for all $(d,k)$** (`err <= 6.9e-18`), even though $X_{\mathrm{Lov}} \notin \mathcal{CP}_7$! *(Proof that $X_{\mathrm{Lov}} \notin \mathcal{CP}_7$: since $(X_{\mathrm{Lov}})_{ij}=0$ on $E(C_7)$, any atom $b_r \ge 0$ in a $\mathcal{CP}_7$ decomposition must be supported on an IS of $C_7$ of size $\le \alpha(C_7)=3$, forcing $\langle J_7, X \rangle \le 3\mathrm{Tr}(X)$ for all edge-zero $X \in \mathcal{CP}_7$, whereas $\langle J_7, X_{\mathrm{Lov}} \rangle = \vartheta_7 \mathrm{Tr}(X_{\mathrm{Lov}}) = 3.317667 > 3.0 = 3\mathrm{Tr}(X_{\mathrm{Lov}})$.)*  
   **Consequence:** Any inequality using *only* autocorrelation Bochner positivity ($R \ge 0$ and $\widehat{R} = |\widehat{p}|^2 \ge 0$) **cannot** separate $C_7$ from $\vartheta_7^{-d}$.
2. **Exact Failure of $\delta_{\mathrm{face}}$-Based Coupling Bounds on `C_5^4` KF (`proved (written proof, independently reviewed)`):**  
   Any inequality claiming $|\mathcal{C}_{d,k}^{\mathrm{mix}}(p)|$ is bounded by a function of $\delta_{\mathrm{face}}(p)$ vanishing at $\delta_{\mathrm{face}}=0$ **fails immediately on `C_5^4` KF**, where $\delta_{\mathrm{face}}(p_{\mathrm{KF}}) = 0$ identically while $\mathcal{C}_{4,2}^{\mathrm{mix}}(p_{\mathrm{KF}}) = -16/625$ cancels the full uncoupled excess. Even on $C_7^2$, the strictly positive near-uniform density $p(x_1,x_2) = \frac{1}{49}(1 + 0.2\cos(2\pi(x_1+3x_2)/7))$ has $\delta_{\mathrm{face}}(p) = 0$ identically while $\mathcal{C}_{2,1}^{\mathrm{mix}}(p) = -0.00027692 < 0$.
3. **Evaluation of `M94`'s Three $C_5$-vs-$C_7$ Separators on Continuous Minimizers $p^*$ (`numerical` + `proved (written proof, independently reviewed)`):**  
   On the seeded $C_7$ minimizers $p^*$ (`d=2..5`) vs `C_5^4` KF:
   - `E/M^2` ($E_{\mathrm{add}}(p)/\|p\|_2^4$) climbs `5.283` (`2,1`) $\to$ `10.280` (`3,1`) $\to$ `22.250` (`4,2`) $\to$ `51.514` (`5,2`) vs `9.000` on `C_5^4` KF;
   - `all3_frac` (3-color Fourier energy impossible on $C_5$) climbs `0.000` (`2,1`) $\to$ `0.0936` (`3,1`) $\to$ `0.4292` (`4,2`) $\to$ `0.6155` (`5,2`);
   - Galois potentials: $v_1$ is strictly non-constant (`v1_T_std` in `0.070..0.168`, `W_+` in `0.461..0.714`) vs $v_1 \equiv 1, v_2 \equiv 1$ identically on `C_5^4` KF.  
   **Obstruction (`proved (written proof, independently reviewed)`):** By Cauchy–Schwarz, $|\mathcal{C}_{d,k}^{\mathrm{mix}}(p)| \le (1+2u_1^2)^{(d-k)/2} 3^{k/2} E_{\mathrm{add}}(p)^{1/2}$; since $E_{\mathrm{add}}(p)^{1/2} \ge \|p\|_2^2 \ge \vartheta_7^{-d}$ and $(1+2u_1^2)^{(d-k)/2} 3^{k/2} \gg 1$ exponentially in $d$, raw $L^4$/$E_{\mathrm{add}}$ Cauchy–Schwarz is exponentially too loose to control $-\mathcal{C}_{d,k}^{\mathrm{mix}}(p)$.
4. **Lifting `M91`'s Fiber-Gram Bridge ($\mathcal{P}_n \leftrightarrow \mathcal{G}_m$) Off $\mathcal{P}_n$ (`proved (written proof, independently reviewed)` identity + `numerical`):**  
   For $S=\{0\}$ and unfolding $P_S \in \mathbb{R}_{\ge 0}^{7 \times 7^m}$ ($d = m+1$), $G(p) := P_S L_{u_1}^{\otimes m} P_S^\top \in \mathrm{DNN}_7$ gives the exact factorization
   $$p^\top M_{m+1, 1} p = \langle J_7, G(p) \rangle \cdot \frac{\langle Q_7, G(p) \rangle}{\langle J_7, G(p) \rangle}, \qquad \langle J_7, G(p) \rangle = p_{L, S^c}^\top L_{u_1}^{\otimes m} p_{L, S^c} \ge \vartheta_7^{-m}.$$
   Relaxing `M91`'s $u_1$-face condition $K(u_1) G = \vartheta_7^{-1} J$ allows `min ||G - X_Lov/T||_F^2` to drop from `8.961e-5` ($m=1$) to `2.491e-5` ($m=2$, vs `M91` on-face `frob_H = 0.005543`), and warm-started `min <Q_7, G>/<J_7, G>` drops from `0.321552` ($m=1$) to `0.315819` ($m=2$, still `+0.0144` above $1/\vartheta_7 = 0.301417$). Crucially, at these off-face minimizers the $L$-marginal factor $p_L^\top L_{u_1}^{\otimes m} p_L$ rises above $\vartheta_7^{-m}$ (`1.0311x` at $m=1$, `1.0464x`/`1.0425x` at $m=2$), keeping $\Psi_{3,1}$ at `33.43 < 34.86`. Moreover, fixed $k=1$ remains governed by `B27` rather than proportional $k/d \to \theta \in (0,1)$.

---

## 4. Settled Claims vs. First Unproved Implication

- **Settled:**
  1. Exact 3-term decomposition and `C_5^4` KF exact calibration (`-16/625`) (`proved (written proof, independently reviewed)` + `computer-assisted (exact arithmetic)`).
  2. Collapse of product distributions, $\{0,\pm 3\}^1$ (`Lemma X4`), and all autocorrelation Bochner LP bounds ($R = r_{\mathrm{Lov}}^{\otimes d}$) (`proved (written proof, independently reviewed)`), plus falsification of 1-step stationary Markov chains (`numerical`) and sparse single-layer keyed-flat (`proved (written proof, independently reviewed)` + `numerical`).
  3. Failure of $\delta_{\mathrm{face}}$-only coupling bounds on `C_5^4` KF and exponential looseness of raw $E_{\mathrm{add}}$-Cauchy–Schwarz (`proved (written proof, independently reviewed)`).
- **First Missing Implication for Track M (`open`):**  
  Derive a **primal pointwise-$p \ge 0$ inequality** (strictly beyond autocorrelation $R \ge 0, \widehat{R} \ge 0$, valid for multi-layer/arbitrarily correlated $p \in \Delta(\mathbb{Z}_7^d)$, and using $C_7$-specific arithmetic such as $1 - u_1 - 2u_1^2 + u_1^3 = 0$ / $u_1 + u_1^2 < 1$ so it fails on `C_5^4` KF) that bounds $-\mathcal{C}_{d,k}^{\mathrm{mix}}(p)$ strictly below $\delta_{\mathrm{face}}(p) + \Delta_{\mathrm{unc}}(p)$ uniformly as $d \to \infty$ for proportional $k/d \to \theta \in (0,1)$.
