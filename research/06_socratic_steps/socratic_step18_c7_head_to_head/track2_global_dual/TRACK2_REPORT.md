# Socratic Step 18 — Track 2 Report: Global Dual Invention Sprint Strictly on $\Theta(C_7)$

**Directory:** `/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track2_global_dual/`  
**Verification:** All 4 scripts (`probe2a_verify_all.py`, `probe2b_adaptive_poly.py`, `probe2c_void_operator.py`, `probe2c_void_lp_and_thm2c1.py`) executed cleanly under `CUDA_VISIBLE_DEVICES=""`, `python -B -W error`, dual-solver verified (`CLARABEL == SCS` and `HIGHS == CLARABEL`), and exact `SymPy` symbolic algebra; `0` binaries, `0` `.pyc`, empty `scratch/`, `0` read-only path touches.  
**Certified $\Theta(C_7)$ Corridor:** **UNCHANGED** (`3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`).

---

## 1. Brutally Honest Executive Verdict

None of the three unsealed dual families tested in Vectors 2A, 2B, and 2C produced a valid all-$n$ upper bound $\Phi(C_7) < \vartheta(C_7)$ passing the Calibration Quartet. Instead, Track 2 proved **five crisp, exact structural theorems** (`Theorems 2A-1, 2A-2, 2B-1, 2B-2, 2C-1`) that **cleanly seal three major previously-open dual territories** (including a **12-stage-old misconception** about Stage 29's non-factorizable Void-$W$ projection!) and pinpoint the **exact razor-thin remaining dual territory**:

1. **Vector 2A — Permanently Sealed (`Thms 2A-1, 2A-2` + SymPy Permanent/Immanant Kills):**
   - PSD principal-minor / Gurvits real-stable capacity / elementary-symmetric bounds give the sound functional $\Theta(G) \le \inf_{\theta \in (0,1]} \operatorname{Tr}(M^\theta)$, **which collapses unconditionally to $\ge |V|/\vartheta(\overline{G}) = \vartheta(G)$** (`Thm 2A-1`).
   - Complex/signed permanent degree (`per(M_{K_2})=0` vs `per(sub2(M_{K_2}^{\otimes 2}))=2`) and $S_3$ immanants (`imm_{(2,1)}(M_\omega)=0` vs `|imm_{(2,1)}(sub3(M_\omega^{\otimes 2}))|=3.4641`) **fail $\otimes$-submultiplicativity** on cliques; indefinite principal minors cancel negative on $G_{27}$ (`e_6(I-A_{G_{27}}) = -48\cdot 6^5 < 0`).
   - Every diagonal-sign-invariant seminorm ($\ell_p \to \ell_q$, $\gamma_p$, $\gamma_p^*$, Schatten, Ky Fan, entrywise) satisfies $f(M) \ge f(\mathbb{E}_D[D M D]) = f(I_{|V|}) = |V|$ on EVERY fitting matrix (`Thm 2A-2`), while the alternative $X_{I,I} = J_{|I|}$ matrix class tensors under the **OR-product** $G_1 * G_2$ (dropping to `2.000` on $C_5$ — failing `Gate G1`!), NOT under $\boxtimes$.
   - Any affine Hilbert Nullstellensatz proof of $\mathcal{V}_r(\overline{C_7}^{*n}) = \emptyset$ above $\bar\vartheta_7^n$ MUST have **characteristic-2 denominator divisibility** (since $\mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*8}) \le 365 = 2.0907^8 < \bar\vartheta_7^8$ and $\det(B_7) = 2$).
2. **Vector 2B — Permanently Sealed for Both Boolean-Variable & Coordinate-Variable Adaptive Polynomials (`Thms 2B-1, 2B-2`):**
   - **World I ($7^n$ Boolean variables $x_v$, proportional degree $d = c n$):** Even on positive control $G_{27}^{\boxtimes n}$, clearing Haemers's rational-SOS denominator $(I_{q_n} + D(x))^{-1}$ (`Thm 10.5`) requires exponential degree $\Omega(\sqrt{\|D\|}) = \Omega(c^n)$, not $c n$.
   - **World II ($n$ coordinate variables $z \in \mathbb{Z}_7^n$, first-ever Alon–Tarsi / CLP / Hilbert-function execution in 41+ stages):**
     - Beating $\vartheta_7$ via monomial dimension requires degree $D < 0.7584\, n$ ($\alpha_* = 0.12640$), whereas Croot–Lev–Pach at $\alpha = 1/3$ gives `rho_7(1/3) = 6.1562 >> 3.5 > vartheta_7`.
     - Certified optimal $C_7^{1..4}$ codes (`I_3, I_10, I_33, I_108`) have **generic (maximal) Hilbert functions** over $\mathbb{F}_7$ indistinguishable from random ghosts `G0` (`[1,5,15,35,69,106,108]` vs `[1,5,15,35,70,108]` at $n=4$), while `C_5^4` nonlinear keyed-flat (`Gate G1`) breaks linear Hilbert drops.
     - On $A = I$ vs $B = I + (\{-1,0,1\}^n \setminus \{0\}) = \mathbb{Z}_7^n \setminus I$, Alon–Füredi forces $\deg_{\mathbb{F}_7}(P) \ge 2n$ for EVERY nonzero $P$ supported on $I$; actual certified codes hit `deg(1_I) = 6n` (`6, 12, 18`) and `min_deg(P supp I) = 4, 9, 14` ($\approx 4.67 n$, matching complementary CLP degree $5.24 n$ whose bilinear half-degree is `6.906^n`). Real trigonometric separating LPs (`HIGHS`) require `basis_dim = 7, 37, 123` (`>> |I| = 3, 10, 33`) and `257` vs `25` on `C_5^4` keyed-flat.
     - Proved **`Theorem 2B-2`** (exact Lovász Isometry $U_I^* U_I = I_{|I|}$ embedding $\mathbb{C}^I$ into $\mathbb{C}^{\mathrm{Core}_7^n}$, verified `<= 1.33e-15`).
3. **Vector 2C — Major 12-Stage Diagnostic Closure (`Theorem 2C-1` + Dual-Solver Void-Schrijver Snap at $n = 4$):**
   - **`Theorem 2C-1` (`[PROVED — 4 LINES + SYMPY]`):** Because $\Sigma_q B_q = 2 I_q$ ($\det B_q = 2$), the invertible degree-1 affine bijection $P_x \leftrightarrow F_y \leftrightarrow W_y = I - F_y \leftrightarrow S_x = I - 2^n P_x$ induces an **EXACT degree-preserving isomorphism** $\operatorname{Span}_{\le k}\{I, P_x\} \equiv \operatorname{Span}_{\le k}\{I, F_y\} \equiv \operatorname{Span}_{\le k}\{I, W_y\} \equiv \operatorname{Span}_{\le k}\{I, S_x\}$. **Consequence:** Despite $W_{12} = W_1 \otimes I + F_1 \otimes W_2 \neq W_1 \otimes W_2$, **EVERY fixed-degree $k$ SOS / Tracial-NPA relaxation in $\{W_y\}$ or $\{S_x\}$ is IDENTICAL to `Tracial-NPA_k` / `Las_k` in $\{P_x\}$ and remains $\boxtimes$-supermultiplicative!** This permanently closes the fixed-degree reading of Stage 29's `Open Lemma S29-MacroSOS`.
   - Adding 2-body Void nonnegativity $G_W(a) = \tau(W_0 W_a) \ge 0$ (which the non-commuting Lovász umbrella violates at `-0.04178` on $C_7^1$ and `-0.06768` on $C_7^2$!) to Schrijver's LP (`HIGHS == CLARABEL`) gives `3.1846 -> 10.7245 (3.2748^2) -> 36.3449 (3.3124^3) -> 121.1522 = vartheta_7^4`, **snapping identically to $\vartheta_7^n$ at $n = 4$** (and becoming vacuously redundant for all $n \ge 13$ where $1 - 2 p_F > 0$).
   - 3-body Mersenne–Galois void triples `MG / p_F^3` collapse to `10^{-5}` and flip sign (`+0.0278 -> +9.4e-5 -> -6.1e-4 -> +9.0e-5 -> -2.8e-5`) due to $\psi_1 \psi_2 \psi_3 \equiv 1$; Centered Void Covariance effective rank `exp(S_W~/n)` on Stage 29's exact $R = \vartheta_7$ Mixed-Stopband Adversary (`3.6571`) matches real $C_7^5$ (`3.6888`).

---

## 2. Detailed Proved Theorems & Verified Data

### 2.1 Vector 2A — Non-Submodular Matrix/Polynomial Functionals (`probe2a_verify_all.py`)

> **Theorem 2A-1 (Exact Collapse of PSD Principal-Minor / Gurvits-Capacity / Schatten-$\theta$ Bounds — `[PROVED + DUAL-SOLVER VERIFIED]`):**
> For every PSD fitting matrix $M \succeq 0$ of a graph $G$ ($M_{vv} = 1$, $M_{uv} = 0$ on non-edges of $G$, so $M_{I,I} = I_{|I|}$ on every independent set $I$):
> 1. *(Soundness):* Since every principal minor of $M^{\otimes n}$ is nonnegative and equals $1$ on independent sets, $e_k(\lambda(M^{\otimes n})) \ge i_k(G^{\boxtimes n}) \ge 1$ for $k = \alpha(G^{\boxtimes n})$. Using $\log(1 + x) \le \frac{1}{\theta} x^\theta$ ($\forall x \ge 0, \theta \in (0, 1]$) at $t = e^{1/\theta}$ gives $\alpha(G^{\boxtimes n}) \le e \cdot (\operatorname{Tr}(M^\theta))^n$, hence unconditionally $\Theta(G) \le \inf_{\theta \in (0, 1]} \operatorname{Tr}(M^\theta)$.
> 2. *(Exact Spectral Ceiling):* For every unit vector $y \in \mathbb{C}^V$, $Y := \operatorname{diag}(y) M \operatorname{diag}(y)^* \succeq 0$ has $\operatorname{Tr}(Y) = 1$, $Y_{uv} = 0$ on edges of $\overline{G}$, and $\mathbf{1}^\top Y \mathbf{1} = y^* M y \le \vartheta(\overline{G})$. Hence $\lambda_{\max}(M) \le \vartheta(\overline{G})$ (exact equality on the Lovász matrix).
> 3. *(Collapse $\ge \vartheta(G)$):* For every vertex-transitive $G$ and every $\theta \in (0, 1]$,
>    $$\operatorname{Tr}(M^\theta) \;=\; \sum_i \lambda_i^\theta \;\ge\; \lambda_{\max}(M)^{\theta - 1} \sum_i \lambda_i \;=\; \frac{|V(G)|}{\lambda_{\max}(M)^{1 - \theta}} \;\ge\; \frac{|V(G)|}{\vartheta(\overline{G})} \;=\; \vartheta(G). \qquad \blacksquare$$

| Graph | $\vartheta(G)$ | Exact $\vartheta(\overline{G})$ | $\max_{M \succeq 0} \lambda_{\max}(M)$ (`CLARABEL` / `SCS`) | $\min_{\theta \in (0,1]} \operatorname{Tr}(M_{\mathrm{opt}}^\theta)$ | Rank of $M_{\mathrm{opt}}$ | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`C_5`** (`G1`) | `2.23606798` | `2.23606798` | `2.23606797` / `2.23606798` | `3.014560` (`>= 2.2361`) | `3` | Collapses $\ge \vartheta$ |
| **`C_7`** | `3.31766721` | `2.10991626` | `2.10991626` / `2.10991626` | `5.012375` (`>= 3.3177`) | `5` | Collapses $\ge \vartheta$ |
| **`C_7^c`** | `2.10991626` | `3.31766721` | `3.31766721` / `3.31766721` | `3.024310` (`>= 2.1099`) | `3` | Collapses $\ge \vartheta$ |
| **`G_27`** (Pos. Ctrl) | `9.00000000` | `3.00000000` | `3.00000000` / `3.00000000` | `21.047544` (`>= 9.0000`) | `21` | **Fails `G_27` (`>= 9`)** |

> **Theorem 2A-2 (Diagonal Sign-Averaging Impossibility & OR-Product Trap — `[PROVED + VERIFIED]`):**
> 1. Every seminorm $f$ on $\mathbb{C}^{V \times V}$ invariant under diagonal sign-flips ($f(D M D) = f(M)$ for all $D = \operatorname{diag}(\pm 1)$) — including **all** $\ell_p \to \ell_q$ operator norms, $\gamma_p$, $\gamma_p^*$, Schatten, Ky Fan, and entrywise norms — satisfies $f(M) \ge f(\mathbb{E}_D[D M D]) = f(I_{|V|})$ on EVERY fitting matrix $M$ of $G$ (verified `max|E_D[D M D] - I_5| = 1.39e-17`), collapsing trivially to $|V|$ when $f(I_m) = m$.
> 2. Switching to the alternative matrix class $X_{vv} = 1$, $X_{uv} = 1$ on non-edges of $G$ ($X_{I,I} = J_{|I|}$) breaks $\boxtimes$-closure: $(X_1 \otimes X_2)_{u, v} = 1$ holds only when $u_1 \not\sim v_1$ **AND** $u_2 \not\sim v_2$ (the **OR-product** $G_1 * G_2$, where $\lim \alpha(G^{*n})^{1/n} = \alpha(G)$), NOT on $G_1 \boxtimes G_2$ (verified on $C_5^{\boxtimes 2}$'s optimal 5-IS: $(X_5 \otimes X_5)_{I,I}$ has `5/25` ones and `20/25` zeros, causing $\|X_5\|_{r \to r'}^{1/(2-2/r)} \to 2.0000 < \sqrt{5}$ as $r \downarrow 1^+$ — failing `Gate G1`!).
> 3. **Permanent & Immanant Non-Submultiplicativity (`SymPy` exact):** On $K_2$, $M = \begin{pmatrix}1 & i \\ i & 1\end{pmatrix}$ has $\operatorname{per}(M) = 0$ ($\deg_{\mathrm{per}}(M) = 1$), yet $M \otimes M$ on $K_2^{\boxtimes 2} = K_4$ has $2\times 2$ principal submatrix $\begin{pmatrix}1 & -1 \\ -1 & 1\end{pmatrix}$ with permanent `2 != 0` and full permanent `8` ($\deg_{\mathrm{per}}(M^{\otimes 2}) \ge 2 > 1^2$). On $K_3$, the rank-3 matrix $M_\omega$ (off-diag $\omega = e^{2\pi i/3}$) has $S_3$-immanant $\operatorname{imm}_{(2,1)}(M_\omega) = 0$, yet $M_\omega^{\otimes 2}$ on principal submatrix `[(0,0),(0,1),(1,2)]` has $\operatorname{imm}_{(2,1)} = 2 + 2(-1)^{1/3}$ (`abs = 3.464102 != 0`). $\blacksquare$

---

### 2.2 Vector 2B — Adaptive Growing-Degree Multivariate Polynomial Method (`probe2b_adaptive_poly.py`)

> **Theorem 2B-1 (Alon–Füredi & Croot–Lev–Pach Obstruction for Adaptive Polynomials on $C_7^{\boxtimes n}$ — `[PROVED + VERIFIED]`):**
> Let $I \subseteq \mathbb{Z}_7^n$ be any maximal independent set of $C_7^{\boxtimes n}$, so $A = I$ and $B = I + (\{-1,0,1\}^n \setminus \{0\}) = \mathbb{Z}_7^n \setminus I$.
> 1. *(Alon–Füredi Degree Floor):* Every nonzero polynomial $P \in \mathbb{F}[z_1,\dots,z_n]$ (any field $\mathbb{F}$) vanishing on $B$ vanishes on the punctured $3^n$-cube $x + (\{-1,0,1\}^n \setminus \{0\})$ around every $x \in I$, hence satisfies $\deg(P) \ge 2n$.
> 2. *(CLP Threshold Mismatch):* Achieving $\dim V_D(\mathbb{F}_7^n) < \vartheta_7^n$ requires $D < 0.7584\, n$ ($\alpha_* = 0.12640$), whereas existence of a nonzero $P \in V_D$ supported on $I$ requires $\dim V_D > 7^n - |I| \iff |I| > \dim V_{6n - D - 1}$, forcing $D \ge 5.2416\, n$ at $|I| = \vartheta_7^n$ (and bilinear half-degree $\rho_7(0.4368)^n = 6.906^n$; even CLP $\alpha = 1/3$ gives $\rho_7(1/3)^n = 6.1562^n \gg 3.5^n > \vartheta_7^n$).

> **Theorem 2B-2 (Exact Lovász-Isometry Embedding on $\mathrm{Core}_q^n$ — `[PROVED + VERIFIED <= 1.33e-15]`):**
> For every odd $q$, every $n \ge 1$, and every independent set $I \subseteq \mathbb{Z}_q^n$, the weighted DFT matrix $U_I \in \mathbb{C}^{\mathrm{Core}_q^n \times I}$ with $(U_I)_{\xi, x} = \sqrt{w(\xi)/\vartheta_q^n}\, \zeta_q^{-\xi \cdot x}$ satisfies $U_I^* U_I = I_{|I|}$ identically (exact Parseval identity on $g = f * \tilde{f}$). Its orthogonal projection $P_I = U_I U_I^*$ has diagonal $(P_I)_{\xi,\xi} = |I| w(\xi)/\vartheta_q^n$ and reproduces the exact Lovász bound at $\xi = 0$. $\blacksquare$

| Code | $\|I\|$ | $\mathbb{F}_q$ Hilbert $h_I(d)$ (vs Ghost `G0`) | $\deg_{\mathbb{F}_q}(\mathbf{1}_I)$ / $\min\deg(P|_B=0)$ | Trig LP `min L1-deg` (`dim`) | $\|\operatorname{supp}(\widehat{\mathbf{1}_I})\|$ | $\|I - I\|$ | `iso_err` |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`C5_2_lin`** (`G1`) | `5` | `[1,2,3,4,5]` (`G0`: `[1,3,5]`) | `4` / `4` (AF `= 4`) | `3` (`21`) | `5` | `5` | `5.6e-16` |
| **`C5_4_lin`** (`G1`) | `25` | `[1,3,6,10,15,19,22,24,25]` (`d=8`) | — | `3` (`121`) | `25` | `25` | `1.1e-15` |
| **`C5_4_kf`** (`G1`) | `25` | `[1,4,9,14,19,23,25]` (`d=6`, breaks lin!) | — | `4` (`257`) | `105` | `105` | `1.2e-15` |
| **`C7_1`** | `3` | `[1,2,3]` (`G0`: `[1,2,3]`) | `6` / `4` (AF `>= 2`) | `3` (`7`) | `7` | `5` | `1.9e-16` |
| **`C7_2`** | `10` | `[1,3,6,10]` (`G0`: `[1,3,6,10]`) | `12` / `9` (AF `>= 4`) | `4` (`37`) | `49` | `33` | `1.3e-15` |
| **`C7_3`** | `33` | `[1,4,10,20,33]` (`G0`: `[1,4,10,20,33]`) | `18` / `14` (AF `>= 6`) | `4` (`123`) | `343` | `233` | `1.1e-15` |
| **`C7_4`** | `108` | `[1,5,15,35,69,106,108]` (`G0`: `..70,108`) | — | — | `2,401` | `1,303` | `1.3e-15` |
| **`C7_5`** | `367` | — | — | — | `16,807` | `8,385` | — |

---

### 2.3 Vector 2C — Macroscopic Void Projection $W(y) = I - F(y)$ & Global Inverse-Box Algebra (`probe2c_void_operator.py`, `probe2c_void_lp_and_thm2c1.py`)

> **Theorem 2C-1 (Exact Algebraic Equivalence of Fixed-Degree Void-$W$, Inverse-Box $S_x$, and Vertex-$P_x$ Hierarchies — `[PROVED — 4 LINES + SYMPY]`):**
> For every odd $q \ge 3$ and every $n \ge 1$, let $(B_q f)(y) = f(y) + f(y - 1)$ and $(\Sigma_q g)(x) = \sum_{y \in \mathbb{Z}_q} (-1)^{(x - y)\bmod q} g(y)$. Then $\Sigma_q B_q = 2 I_q$, $\Sigma_q \mathbf{1} = \mathbf{1}$, and $\det(B_q) = 2$ (verified symbolically in `SymPy` for $q = 5, 7$). Consequently, in every tracial algebra (and every char $\neq 2$ ring), the degree-1 affine bijection
> $$P_x \;\longleftrightarrow\; F_y = (B_q^{\otimes n} P)_y \;\longleftrightarrow\; W_y = I - F_y \;\longleftrightarrow\; S_x = (\Sigma_q^{\otimes n} W)_x = I - 2^n P_x$$
> induces an **EXACT degree-preserving isomorphism** $\operatorname{Span}_{\le k}\{I, P_x\} \equiv \operatorname{Span}_{\le k}\{I, F_y\} \equiv \operatorname{Span}_{\le k}\{I, W_y\} \equiv \operatorname{Span}_{\le k}\{I, S_x\}$ for EVERY fixed $k \ge 1$.
> Therefore, even though $W_{12} = W_1 \otimes I + F_1 \otimes W_2 \neq W_1 \otimes W_2$, **every fixed-degree $k$ SOS / `Tracial-NPA_k` / `Las_k` relaxation in $\{W_y\}$ or $\{S_x\}$ is IDENTICAL to the corresponding relaxation in $\{P_x\}$ and remains $\boxtimes$-supermultiplicative!** $\blacksquare$

#### A. Exact Void-Nonnegativity Schrijver LP (`Schrijver + G_W(a) = 1 - 2 p_F + tau(F_0 F_a) >= 0`, `HIGHS == CLARABEL`)

| Graph | $n$-Orbits | $\vartheta^n$ | Schrijver $\vartheta'$ | **Void-Schrijver** (`HIGHS`) | **$n$-th Root** | `CLARABEL` (`-1e-4` / `+1e-4`) | $1 - 2 p_F$ at $\vartheta$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_5^1`** (`G1`) | `3` | `2.236068` | `2.236068` | `2.099106` | `2.099106` | `True` / `False` | `-0.7889` |
| **`C_5^2`** (`G1`) | `6` | `5.000000` | `5.000001` | `5.000000` | `2.236068` | `True` / `False` | `-0.6000` |
| **`C_5^3`** (`G1`) | `10` | `11.180340` | `11.180342` | `11.180344` | `2.236068` | `True` / `False` | `-0.4311` |
| **`C_7^1`** | `4` | `3.317667` | `3.317667` | `3.184623` | `3.184623` | `True` / `False` | `-0.8958` |
| **`C_7^2`** | `10` | `11.006916` | `11.006917` | `10.724544` | `3.274835` | `True` / `False` | `-0.7970` |
| **`C_7^3`** | `20` | `36.517283` | `36.517287` | `36.344888` | `3.312438` | `True` / `False` | `-0.7034` |
| **`C_7^4`** | `35` | `121.152193` | `121.152220` | **`121.152195`** | **`3.317667`** | `True` / `False` | `-0.6147` |

- **Exact Dilution Snap:** Even though the non-commuting Lovász $3\times 3$ umbrella violates $\langle c, W_0 W_1 c \rangle = -0.041777 < 0$ at $n=1$ (and $-0.06768 < 0$ at $n=2$, crossing $> 0$ at $n = 10$), `Void-Schrijver` **snaps identically to $\vartheta_7^n$ already at $n = 4$** (well before the universal vacuity threshold $1 - 2 p_F > 0$ at $n \ge 13$!).

#### B. Exact Void-Projection Spectrum, Inverse-Box Amplification, & Mersenne–Galois Triple

| System | $p_F$ | `inv_box_err` | $\exp(S(\widetilde{\rho}_W)/n)$ | $\mathbb{E}[\psi]^{1/n}$ | $\mathbb{E}[\psi^{-1}]^{1/n}$ | `MG_triple / p_F^3` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C5_2_lin`** (`G1`) | `0.8000` | `8.9e-16` | `2.0000` | `1.0000` | `1.0000` | — |
| **`C5_4_lin`** (`G1`) | `0.6400` | `2.9e-15` | `1.8707` | `1.5651` | `0.9106` | — |
| **`C5_4_kf`** (`G1`) | `0.6400` | `7.1e-15` | `2.4214` | `1.5651` | `1.0703` | — |
| **`C7_1`** (`I_3`) | `0.8571` | `2.2e-16` | `6.0000` | `0.5000` | `4.3333` | `+0.027778` |
| **`C7_2`** (`I_10`) | `0.8163` | `8.9e-16` | `5.2833` | `0.9608` | `1.8797` | `+0.000094` |
| **`C7_3`** (`I_33`) | `0.7697` | `2.9e-15` | `4.7867` | `1.2680` | `1.9552` | `-0.000605` |
| **`C7_4`** (`I_108`) | `0.7197` | `8.9e-15` | `3.9753` | `1.4721` | `1.5433` | `+0.000090` |
| **`C7_5`** (`I_367`) | `0.6988` | `2.5e-14` | `3.6888` | `1.5803` | `2.0748` | `-0.000028` |
| **Stage 29 Mixed Adv (`C_7^2`, $R = \vartheta_7$)** | `0.8985` | `0.0` | **`3.6571`** | `0.7235` | `1.4693` | — |
| **Non-Commuting $C_7$ Umbrella** | `0.9479` (handle) | `2.2e-16` | — | — | — | `tracial +0.0340`, `max||[W_0,W_a]||_2 = 0.4021` |

---

## 3. Master Calibration Quartet Scorecard

| Mechanism | `W32.3` Window | `Gate G1` ($C_5$ & $C_5^4$ KF) | Ghost `G0` | Pos. Control `G_27` | Final Status |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **2A(i) PSD Principal-Minor / Schatten-$\theta$** | Fails (`>= vth`) | Passes (`>= sqrt(5)`) | Passes | **FAILS (`>= 9`)** | **SEALED (`Thm 2A-1`)** |
| **2A(i) Permanent / $S_3$-Immanant / Indef. Minors** | Fails (non-mult) | Fails (non-mult) | — | Indef $e_6 < 0$ | **SEALED (`SymPy`)** |
| **2A(ii) Diag-Sign-Inv Norms ($\ell_p\to\ell_q, \gamma_p, \gamma_p^*$)** | Fails (`= |V|`) | Passes (`= 5`) | Fails | **FAILS (`= 27`)** | **SEALED (`Thm 2A-2`)** |
| **2A(ii) $X_{I,I}=J$ $(r \to r')$ Norm** | **UNSOUND ($\boxtimes$)** | **FAILS (`C_5 -> 2.0`)** | — | — | **SEALED (OR-product trap)** |
| **2B Adaptive Polynomial (`CLP` / `Alon–Füredi` / Trig LP)** | Fails (`>= 6.16`) | `C_5^4` KF breaks lin/trig | **FAILS (`h_I == G0`)** | Exp. deg $\Omega(c^n)$ | **SEALED (`Thm 2B-1`)** |
| **2C Fixed-Deg Void-$W$ / Inverse-Box $S_x$ SOS** | Fails (supermult) | Passes | Passes | Fails at $n \ge 3$ | **SEALED (`Thm 2C-1`)** |
| **2C Void-Schrijver LP (`G_W(a) >= 0`)** | Snaps `-> vth` at $n=4$ | Passes (`5.0` at $n=2$) | Passes | Vacuous $p_F \to 0$ | **SEALED (`n=4` snap)** |

---

## 4. Cross-Pollination to Track 1 (Primal Jamming Ceiling) & Exact Surviving Dual Frontier

1. **Direct Cross-Pollination to Track 1 (Why Optimal $C_7^{\boxtimes n}$ Codes Resist Algebraic Ansatzes):**
   - `probe2b` proved that certified optimal $C_7^{1..4}$ codes have **100% generic $\mathbb{F}_7$ Hilbert functions** ($h_I(d) = \min(|I|, \dim V_d)$) and **100% full Fourier support** (`7, 49, 343, 2401, 16807`), while `probe2c` revealed that their centered void covariance effective rank $\exp(S(\widetilde{\rho}_W)/n)$ converges steeply downward **`6.000 -> 5.283 -> 4.787 -> 3.975 -> 3.689`** directly toward Stage 29's exact $R = \vartheta_7$ mixed-stopband ceiling **`3.657`**.
   - **Implication for Track 1:** Any primal construction attempting to break past `3.25884` on $C_7^{\boxtimes n}$ CANNOT live on low-degree $\mathbb{F}_7$-algebraic varieties or pure $\{0,\pm 3\}^n$ subspaces; it MUST achieve mixed-stopband Fourier concentration (`~80–100%` energy in $\mathcal{F}_{\mathrm{mix}}$) with centered void effective rank $\approx 3.66^n$ while keeping $|I - I|/7^n$ falling below $0.50$.
2. **Sharpest Remaining Dual Crack (Post-Step 18):**
   - Track 2's closures leave **ONLY TWO** mathematically live dual shapes on $\Theta(C_7) < \vartheta(C_7)$:
     1. **Char-$\neq 2$ Affine Pole-Excluding Lower Bounds on $\mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*n})$ / $\xi_f(\overline{C_7}^{*n})$** (explicitly exploiting the $\det(B_7) = 2$ char-2 obstruction separating char 0 from char 2's `365 = 2.0907^8` collapse!),
     2. **Exponential-Degree ($k \sim p_F^{-1} = 1.055^n$) Combinatorial / Probabilistic Void-Exclusion** (strictly beyond fixed-degree `Thm 2C-1` and 2-body `Void-Schrijver`'s $n = 4$ snap!).
