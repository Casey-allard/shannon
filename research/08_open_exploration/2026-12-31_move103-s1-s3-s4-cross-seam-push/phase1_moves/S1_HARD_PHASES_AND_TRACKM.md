# S1 Phase-Loss `s in (0.458300, 0.599630944)`, `F_n` + `Lemma X4` Converse, and `S1 <-> Track M` Mixed-Mode Coupling

**Campaign:** Move 103 (`2026-12-31_move103-s1-s3-s4-cross-seam-push`) · **Milestone:** 1 · **Seams:** `S1` (Upper, $\Theta < \vartheta$) $\leftrightarrow$ `S6` (`Track M`)  
**Source Baseline:** `a3444cc7d7953dc0a06e4b88ef3ac6c77d73b61e` (`origin/main`)  
**Builds on:** [`PHASE_LOSS_AND_POSITIVITY.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/PHASE_LOSS_AND_POSITIVITY.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md), [`HARD_PHASES.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/HARD_PHASES.md)  
**Standalone Verifier:** [`checks/check_s1_hard_phases_trackm.py`](../checks/check_s1_hard_phases_trackm.py)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

### 1.1 Dual Prior-Art Lookup & Broken Assumption Statement
- **Queried:** `atlas_query.py --open-seams`, `atlas_query.py --search`, and `archive_search.py` for `"HARD_PHASES"`, `"collision-absorption"`, `"Motzkin-Straus"`, `"Lemma X4"`, and `"Track M"`.
- **Prior-Art Hits:** Buckets `B09` (Fourier hypercontractivity & Motzkin–Straus saddle), `B27` (fixed-$k$ Track M collapse), `B45` ($u_1$-face positivity kills), `B49`/`S2` (6-block tracial pairs), `B61`/`B93`/`B100` (sublinear block / shift-cycle obstructions), and Seams `S1` and `S6`.
- **Broken Assumption Statement:** We test three assumptions beyond Move 102 (`M102.3`–`M102.6`): (i) whether `HARD_PHASES`'s $s_{**} = 0.458300$ split barrier breaks under non-$a$-split spectral/phase synthesis (e.g. non-DC tracial prefix tensoring or direct tracial-spectrum phase optimization) and whether any penalty above $s_{**}$ transfers to $\Theta(C_7)$; (ii) whether higher-order positivity (`Lasserre-2/3` on $\mathcal{P}_n = \{f \ge 0 : K f = \mathbf{1}\}$) breaks `M102.6`'s `RLT+DNN` `1.0` collapse without resolving the Motzkin–Straus converse; and (iii) whether continuous-simplex mixed-mode coupling $\mathcal{C}_{d,k}(p)$ on $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q^{\otimes k}$ separates $C_7^d$ from `C_5^4` KF when $p$ is not restricted to $0/1$ indicators.

### 1.2 Implication Challenge & Adversarial `agy` (`gemini-4-neon-low`) Verdict
1. **`HARD_PHASES` `s in (0.458300, 0.599630944)`:**
   - **Quantifiers:** Minimizing $E(h) = \sum_{x \sim y} h(x)^2 h(y)^2$ over unit $h \in \mathbb{R}^{\mathbb{F}_7^n}$ with $A(0) = M = T^n$, $R(d) = 1_{d=0}$ on $\{0,\pm 1\}^n$, $R(d) \ge 0$ everywhere, and $\max_{j \ne 0}|A(j)| \le M e^{-sn}$ for fixed $s > 0.458300$ as $n \to \infty$.
   - **Rate & Costs:** Normalization $f = \sqrt{M} h$ links $M E(h) \ge M / \alpha_n$; Parseval fixes the hard ceiling $s \le \frac{1}{2}\log T \approx 0.599630944$.
   - **What Each Outcome Changes:** Pushing $R \ge 0$ at $L = \Theta(C_7)$ up to $s \to 0.599630944$ **retires `HARD_PHASES` completely**. Conversely, proving an exponential penalty $E(h) \ge T^{-n} e^{cn}$ for $s > 0.458300$ does **not** prove $\Theta(C_7) < T$ without a separate forward-embedding theorem showing arbitrary optimal codes $|S_n| = T^n e^{-o(n)}$ smooth into $|A(j)| \le M e^{-sn}$ with $R \ge 0$ and $R(d) = 1_{d=0}$.
   - **Adversarial Audit (`agy --mode plan --model gemini-4-neon-low`):** Confirmed **fatal forward-embedding gap**—optimal codes themselves violate flatness maximally (`C_5^4` KF has $\max_{k\ne 0}|\hat{\mathbf{1}}_S(k)|/|S| = 1.0$, $C_7^2$ 10-IS has $0.711521$), and phase-smoothing fails past $s_{**}$.
2. **`F_n` + `Lemma X4` & `S1 <-> Track M`:**
   - **Quantifiers & Costs:** For $F_n(G) = \min_{f \in \mathcal{P}_n} \frac{1}{M} f^\top (I+A)^{\otimes n} f$, any Lasserre level $L_r(\mathcal{P}_n)$ satisfies $L_r(\mathcal{P}_n) \le F_n$ while Motzkin–Straus gives $M/\alpha_n \le F_n$. By contrast, $\Psi_{d,k}^{\mathrm{sym}}(C_7) := (\min_{p \in \Delta} p^\top (M_{d,k})_{\mathrm{sym}} p)^{-1} \ge \alpha(C_7^d)$ is an **unconditional upper bound** equivalent to `S1` ($\mu(s) > 0$).
   - **What Each Outcome Changes:** Proving $\limsup_{d\to\infty} \frac{1}{d}\ln \Psi_{d,k}^{\mathrm{sym}}(C_7) < \ln T$ for $k/d \to \theta \in (0,1)$ immediately proves $\Theta(C_7) < \vartheta(C_7)$. Proving $L_r(\mathcal{P}_n) \ge e^{cn}$ for $F_n$ cannot move $\Theta(C_7)$ without an independent Motzkin–Straus converse.
   - **Adversarial Audit Catch (`gemini-4-neon-low`):** Algebraic $u_1$-irrationality ($1 - u_1 - 2u_1^2 + u_1^3 = 0$) only blocks $0/1$ flat indicators on the $u_1$-face; because $\Psi_{d,k}^{\mathrm{sym}}(C_7)$ optimizes over continuous $p \in \Delta$, separating $C_7^d$ from `C_5^4` KF requires a continuous **Bochner / $p \ge 0$ mixed-mode trade-off**.

---

## 2. `HARD_PHASES` `s in (0.458300, 0.599630944)` & Mandatory Transfer Verdict

### 2.1 Exact Exponents, Split Barrier, and Pure-Fourier vs Non-Split Tests
Let $c = \cos(\pi/7)$, $u_1 = \frac{1}{2c} \approx 0.5549581321$, $T = \vartheta(C_7) = \frac{7c}{1+c} \approx 3.3176672074$, $q = T/7 \approx 0.4739524582$, and $a = \frac{\log(3T/7)}{\log(7/T)} \approx 0.4713920133$. Then:
$$s_* = \frac{1-a}{2}\log T = 0.316969, \qquad s_{**} = \left(1 - \frac{a}{2}\right)\frac{\log T}{2} = 0.458300, \qquad s_{\mathrm{Parseval}} = \frac{1}{2}\log T = 0.599630944.$$

1. **Pure-Fourier Lifting Without $R \ge 0$ / $R(d)=1_{d=0}$ Reaches $s_{\mathrm{Parseval}}$ (`proved (written)`):**  
   In [`PHASE_LOSS.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/PHASE_LOSS.md), $f = M/N + \gamma h_{\mathrm{lift}}$ satisfies $Kf = \mathbf{1}$ (i.e. $A(k)=0$ on $B \setminus \{0\}$), $\max_{k \ne 0}|A(k)| \le c_n \sqrt{M} = M e^{-(\frac{1}{2}\log T - o(1))n}$, and $1 + D(f)/M \le (T/L)^n e^{o(n)}$ (so $M E(h) \le (T/L)^n e^{o(n)}$). Hence **no** argument using only $A(0)=M$, $A|_{B\setminus\{0\}}=0$, and $|A(j)| \le M e^{-sn}$ can yield an exponential penalty at $L = T$ anywhere below $s_{\mathrm{Parseval}} = 0.599630944$. Any obstruction above $s_{**}$ must strictly use $R(d) = 1_{d=0}$ on $\{0,\pm 1\}^n$ and/or $R \ge 0$.
2. **Why `HARD_PHASES` Stopped at $s_{**}$ & Refutation of Non-DC Tracial Prefix Tensoring (`proved (written)`):**  
   In `HARD_PHASES.md`, the $k$-layer sequential construction places layer $i \le k$ on $\{0\}^{i-1} \times \{\pm 3\} \times \mathbb{F}_7^{n-i}$ and the flat terminal layer $h_{k+1}$ ($w_{k+1} = q^k$) on $\{0\}^k \times \mathbb{F}_7^{n-k}$. Terminal self-collision $w_{k+1}^2 E_{k+1,k+1} \sim q^{2k}(3/7)^n \le T^{-n}$ forces $k \ge \frac{a}{2}n$, while layer $k$'s constant prefix forces $|A_k(j)|^2/M^2 \sim T^{-(n-k)}$, capping $s$ at $s_{**}$.  
   Replacing the sequential prefix by a non-DC tracial prefix tensor $h = \tilde{z}^{(k)} \otimes g_{\mathrm{code}}^{(n-k)} + \mathbf{1}_u^{(k)} \otimes \sqrt{q^k} z_{\mathrm{term}}^{(n-k)}$ (where $\widehat{\tilde{z}}(0)=0$, $R_{\tilde{z}}(d_1) = 1_{d_1=0} - q^k$ on $\{0,\pm 1\}^k$) preserves $R(d) = 1_{d=0}$ on $\{0,\pm 1\}^n$ and achieves $|\widehat{h}(j_1, j_2)|^2 \le O(n) 7^{-n}$ whenever $j_1 \ne 0$, **but fails doubly**: (i) $R_{\tilde{z}}(d_1) = R_0(d_1) - q^k$ can be negative off $\{0,\pm 1\}^k$, and (ii) because $\tilde{z}^{(k)}$ is flat on $\mathbb{F}_7^k$ with weight $\Theta(1)$, its physical collision energy is $E(\tilde{z}^{(k)} \otimes g_{\mathrm{code}}^{(n-k)}) \approx (3/7)^k L^{-(n-k)} = L^{-n}(3L/7)^k$, blowing up exponentially since $3L/7 \ge 1.39665 > 1$.
3. **Finite-$n$ Exact Spectral & Phase-Synthesis Benchmarks ($n = 1, 2, 3$, `computer-assisted` / `numerical`):**  
   - **Spectrum-only LP ceiling at $n=2$ (`HiGHS`):** Minimizing $\max_{j \ne 0} p_{\mathrm{spec}}(j)$ over all $R \ge 0$, $R(d)=1_{d=0}$ ($\{0,\pm 1\}^2$), $p_{\mathrm{spec}}(0)=q^2$ attains the exact tracial value $\frac{1+\rho}{49} = 0.0375748244$ ($\rho = \frac{7}{2(1+c)} - 1 \approx 0.841166$), giving $s_{\max}(n=2) = 0.447031123$.
   - **Full $R \ge 0$ + $R(d)=1_{d=0}$ phase optimization at $n=2$ (`SLSQP`, `< 1e-10` feasibility violation):** $\min M \cdot E(h)$ rises smoothly from `1.312038` ($s=0.00$) to `1.315183` ($s=0.25$), `1.318892` ($s=0.35$), `1.314741` ($s=0.40$), and `1.364001` ($s=0.44$, right against $s_{\max}(n=2)$), staying well below flat $(3T/7)^2 = 2.021678$.
   - **Exact Tracial Spectrum ($R = R_0 \ge 0$, $s \to 0.599630944$) Phase Optimization (`L-BFGS-B`):** Fixing $|\widehat{h}_u(j)|^2 = p_{\mathrm{spec}}(j) = 7^{-n}(1 - (-\rho)^{n_3(j)})$ ($j \ne 0$) guarantees $R = R_0 \ge 0$ and $R(d)=1_{d=0}$ automatically. Optimizing Hermitian phases yields:
     - $n=1$: $M \cdot E(h) = 1.190160$ (`unique`, $s_1 = 0.294431$, vs $T/3 = 1.105889$, $(3T/7)^1 = 1.421857$),
     - $n=2$: $M \cdot E(h) = 1.323873$ ($1.150597^2$, vs $T^2/10 = 1.100692$, $(3T/7)^2 = 2.021678$),
     - $n=3$: $M \cdot E(h) = 1.614272$ (`<= 1.620458` across `6`–`8` `L-BFGS-B` restarts, $1.173142^3$, vs $T^3/33 = 1.106584$, $(3T/7)^3 = 2.874538$).
     Phase optimization cuts the flat tracial collision $(3T/7)^n$ substantially, yet the root climbs from $1.1506$ ($n=2$) to $1.1731$ ($n=3$), leaving open whether $R = R_0$ (or non-split $R \ge 0$ above $s_{**}$) has $\limsup (M E(h))^{1/n} > 1$ when $L = T$.

### 2.2 Transfer Verdict (`proved (written)`)
Even if an exponential lower bound $E(h) \ge T^{-n} e^{cn}$ ($c > 0$) holds for `HARD_PHASES` + $R \ge 0$ on $s \in (0.458300, 0.599630944)$, **it cannot imply $\Theta(C_7) < T$**. By direct FFT evaluation, `c5_nonlinear_keyed_flat_4d()` has $\max_{k \ne 0}|\widehat{\mathbf{1}_S}(k)|/|S| = 1.000000$ ($s=0$) and exact $10$-IS witnesses in $C_7^2$ have $\max_{k \ne 0}|\widehat{\mathbf{1}_S}(k)|/|S| \in [0.711521, 0.740581]$. Thus optimal codes need not lie in $|A(j)| \le M e^{-sn}$, and `HARD_PHASES` provides no forward embedding from arbitrary codes into $R \ge 0$ at $s > s_{**} = 0.458300$. **Decision:** Retire the $s > 0.458300$ `HARD_PHASES` sub-route as a direct upper-bound path on $\Theta(C_7)$.

---

## 3. `F_n` + `Lemma X4` Positivity Hierarchy & `S1 <-> Track M` Mixed-Mode Coupling

### 3.1 Why `RLT+DNN` Collapses on $F_n$, How Lasserre-2/3 Breaks It, and Why the Converse Remains Blocked
1. **Why `M * X_Schrijver` Collapsed `RLT+DNN` to `1.0` (`proved (written)`):**  
   On $C_7^1$, $X = M \cdot X_{\mathrm{Schrijver}}$ and $f = (M/N)\mathbf{1}$ satisfy $K f = \mathbf{1}$, $K X = \mathbf{1} f^\top$, $X \succeq f f^\top$, $X \ge 0$, and $0 \le f \le 1$, giving $\frac{1}{M}\langle I+A, X \rangle = 1.0$. However, $\mathrm{Tr}(X) = M = T = 3.317667 > \Phi_1(C_7) = \max_{f \in \mathcal{P}_1} \sum f^2 = 2.540958$, so $M \cdot X_{\mathrm{Schrijver}}$ violates the exact quadratic polytope-radius bound $\mathrm{Tr}(X) \le \Phi_1(C_7)$.
2. **Lasserre-2 and Lasserre-3 on $\mathcal{P}_1 = \{f \ge 0 : K_1 f = \mathbf{1}\}$ (`CLARABEL`, `numerical`):**  
   Parameterizing $\mathcal{P}_1 = \{\frac{T}{n}\mathbf{1} + V z \ge 0\}$ on $\ker(K_1)$ ($d_{\ker} = 2$ for $C_7$ and $C_5$) breaks the `1.0` collapse immediately:
   - $C_7^1$: `RLT+DNN` = `1.000000` $\to$ `Lasserre-2 (deg<=4)` = `1.041777` $\to$ `Lasserre-3 (deg<=6)` = `1.168470` (approaching exact $F_1(C_7) = 1.187744$).
   - $C_5^1$: `RLT+DNN` = `1.000000` $\to$ `Lasserre-2 (deg<=4)` = `1.065248` $\to$ `Lasserre-3 (deg<=6)` = `1.130495` (matching exact $F_1(C_5) = 1.130495$).
3. **Irreducible Directional & Converse Block (`proved (written)` + exact witness):**  
   Any Lasserre level $L_r(\mathcal{P}_n)$ satisfies $L_r(\mathcal{P}_n) \le F_n$, while Motzkin–Straus yields $M/\alpha_n \le F_n$. Even exact $F_n$ cannot upper-bound $\alpha_n$ without a Motzkin–Straus converse. On $C_7^2$, exact $10$-IS witnesses have $(K_2 \mathbf{1}_S)_x > 1$ at `11` of `49` vertices (`max` `1.170915`–`1.231914` $> 1$, since $2 u_1 = 1.109916 > 1$), so $\mathbf{1}_S \notin \mathcal{P}_2$ and cannot be repaired by adding $g \ge 0$—in sharp contrast to `C_5^4` KF where $u_1 + u_1^2 = 1$ gives exact $K_4 \mathbf{1}_S = \mathbf{1}$ (`F_4(C_5) = 1.0`).

### 3.2 `S1 <-> Track M` DNN Collapse, Exact Benchmarks, and Continuous Mixed-Mode Separation
1. **Universal `DNN` Collapse of Track M (`proved (written)` + `CLARABEL`):**  
   On $C_7$, $X_{\mathrm{Lovasz}} = X_{\mathrm{Schrijver}}$ has entries $x_0 = \frac{1}{7}$, $x_1 = 0$, $x_2 = \frac{\cos(\pi/7)+\cos(2\pi/7)}{7(1+c)} > 0$, $x_3 = \frac{\cos(\pi/7)+\cos(4\pi/7)}{7(1+c)} > 0$, hence $X_{\mathrm{Lovasz}} \ge 0$ with $\sum_{i,j} (X_{\mathrm{Lovasz}})_{ij} = T$ and $\langle L_{u_1}, X_{\mathrm{Lovasz}} \rangle = \langle Q_{C_7}, X_{\mathrm{Lovasz}} \rangle = 1$. Therefore $X = (X_{\mathrm{Lovasz}}/T)^{\otimes d}$ is DNN-feasible ($X \succeq 0, X \ge 0, \sum X = 1$) and achieves $\langle M_{d,k}, X \rangle = T^{-d}$ for **all** $(d,k)$. `CLARABEL` confirms `DNN UB` on $M_{2,1}(C_7)$ is `11.006917` ($= T^2$) and on $(M_{2,1})_{\mathrm{sym}}(C_7)$ is `11.006916` ($= T^2$). Track M is strictly copositive / non-conic (`B16+B38+B39` escape).
2. **Primal/Dual `Psi_{d,k}` and `Psi_{d,k}^{sym}` Benchmarks (`L-BFGS-B` softmax + Pairwise FW + `SLSQP`):**
   - **$C_7$:**
     - `(2,1)`: $\Psi_{2,1}(C_7) \ge 7 + T = 10.3176672074$ (`KKT slack = 5.78e-09`, strictly $< T^2 = 11.006916$; recall `L_{1/2} in CP` already proved $\Psi_{2,1} \le 10.5$). $\Psi_{2,1}^{\mathrm{sym}}(C_7) \ge 10.286208$ (`root >= 3.207212`, `p^T M p = 0.09721755` via Pairwise FW + SLSQP, `KKT slack = 2.99e-14`, strictly deeper than the `10.250378` / `0.09755738` softmax local basin), with $\mathcal{C}_{2,1} = -0.029622$ (`p21` in `check_s1_hard_phases_trackm.py`; `-0.029732` on an alternate degenerate unsymmetric `7+T` minimizer) and averaged $\mathcal{C}_{2,1}^{\mathrm{sym}} = -0.029187$ (`p21_sym`).
     - `(3,1)`: An exact $33$-IS in $C_7^3$ unconditionally gives $\Psi_{3,1}, \Psi_{3,1}^{\mathrm{sym}}, \Psi_{3,2}^{\mathrm{sym}} \ge 33.0$. Polishing yields $\Psi_{3,1}(C_7) \ge 34.864136$ (`root >= 3.266828`, `supp=53`), $\Psi_{3,1}^{\mathrm{sym}}(C_7) \ge 33.606767$ (`root >= 3.227074`, `KKT slack = 2.22e-09`, `supp=43`), and $\Psi_{3,2}^{\mathrm{sym}}(C_7) \ge 33.254304$ (`root >= 3.215753`, `KKT slack = 1.23e-14`, `supp=35`).
   - **$C_5$ Calibration (`THETA_C5 = sqrt(5)`):**
     - `(2,1)`: $\Psi_{2,1}(C_5) = \Psi_{2,1}^{\mathrm{sym}}(C_5) = 5.0 = T_5^2$.
     - `(3,1)`: $\Psi_{3,1}(C_5) = 5\sqrt{5} = 11.180340$, $\Psi_{3,1}^{\mathrm{sym}}(C_5) \ge 10.729490$ (`root >= 2.205598`, since $\alpha(C_5^3)=10 < T_5^3$).
     - `(4,2)` & all even $d=2m$: `c5_nonlinear_keyed_flat_4d()` is an **exact KKT point** of $(M_{4,2})_{\mathrm{sym}}(C_5)$ (`min((M_sym p_KF)) = 0.04 = p_KF^T M_sym p_KF` to `1e-15`), giving $\Psi_{4,2}^{\mathrm{sym}}(C_5) = 25.0 = T_5^4$ with $\mathcal{C}_{4,2} = -4/125$. Moreover, tensoring a $5$-IS $S_2 \subset C_5^2$ yields $\Psi_{2m, k}^{\mathrm{sym}}(C_5) = 5^m = (\sqrt{5})^{2m}$ for **all** $0 \le k \le 2m$.
   - **$G_{27}$ Positive Control (`u_1 = 0.2`, `M = 9^n`):**
     - `(2,1)`: $\Psi_{2,1}(G_{27}) = 54.0$ (`exact` via $L_{0.2} \in \mathcal{CP}_{27}$). Matrix-free Pairwise FW gives $\Psi_{2,1}^{\mathrm{sym}}(G_{27}) \ge 42.142857$ (`295/7`, `KKT slack = 5.74e-11`, `supp = 60`, strictly above $\alpha(G_{27}^2) = 36$, and strictly below $9^2 = 81$).
3. **Exact Separation Mechanism & Restriction to the $u_1$-Face (`proved (written)` + `numerical`):**
   - **Mixed-mode Fourier-Gram identity:** For any $p \in \Delta(\mathbb{Z}_q^d)$,
     $$p^\top M_{d,k} p = \vartheta_q^{-(d-k)} p_Q^\top Q^{\otimes k} p_Q + q^{-d} \sum_{j \in B_{1}^{d-k} \setminus \{0\}} \left(\prod_{r=1}^{d-k} \lambda_L(j_r)\right) \sum_{\ell \in \mathbb{Z}_q^k} \left(\prod_{s=1}^k \lambda_Q(\ell_s)\right) |\widehat{p}(j,\ell)|^2.$$
   - **Why $0/1$ $u_1$-face constructions fail on $C_7$, vs continuous $\Delta$:**
     On $C_5$, $u_1 + u_1^2 = 1$ lets `C_5^4` KF sit on the exact $u_1$-face ($K_4 \mathbf{1}_S = \mathbf{1}$, $\delta_4 = 0$) with $\mathcal{C}_{4,2} = -4/125$. On $C_7$, $u_1$ satisfies the irreducible cubic $1 - u_1 - 2u_1^2 + u_1^3 = 0$ ($u_1 + u_1^2 = 0.862937 < 1$), $T^d \notin \mathbb{Z}$, and `Lemma X4` caps $|\widehat{p}(\pm 3 e_j)|^2 \le u_1^2 < u_1$. Moreover, restricting Track M strictly to the exact $u_1$-face $\mathcal{P}_d$ drops $C_7$'s primal reach **sharply below** full $\Delta$ (and even below $\alpha(C_7^3) = 33$ at $d=3$!):
     - $C_7$ `(2,1)` on $\mathcal{P}_2$: $\Psi|_{u_1\text{-face}} \ge 9.681285$ (`sym`: `9.524822`) vs full $\Delta$ `10.317667` (`sym`: `10.286208`).
     - $C_7$ `(2,2)` on $\mathcal{P}_2$: $\Psi|_{u_1\text{-face}} \ge 8.064574 = T^2/F_2(C_7)$ vs $\alpha(C_7^2) = 10$.
     - $C_7$ `(3,1)` on $\mathcal{P}_3$: $\Psi|_{u_1\text{-face}} \ge 32.003164$ (`sym`: `30.627239`) vs full $\Delta$ `34.864136` (`sym`: `33.606767`).
     - $C_7$ `(3,2)` on $\mathcal{P}_3$: $\Psi|_{u_1\text{-face}} \ge 26.434166$ (`sym`: `25.863950`) vs full $\Delta$ (`sym`: `33.254304`).
     - $C_5$ on $\mathcal{P}_d$: `(2,1)` and `(2,2)` hit `5.000000` (`= T_5^2`), while odd $d=3$ gives `10.714286` (`75/7`) at `(3,1)` and `10.285532` at `(3,2)` (with `C_5^4` KF hitting `25.0 = T_5^4` on $\mathcal{P}_4$ at `(4,2)`).
   - **Exact Open Step for `S1 <-> Track M`:** Because $\Psi_{d,k}^{\mathrm{sym}}(C_7)$ optimizes over continuous $p \in \Delta$ rather than $\mathcal{P}_d$ or $0/1$ codes, global minimizers move slightly off $\mathcal{P}_d$ ($\delta_d(p^*) > 0$). Closing $\Theta(C_7) < T$ via `Track M` requires a **continuous Bochner / $p \ge 0$ coupling inequality** bounding $-\mathcal{C}_{d,k}(p)$ strictly below the $u_1$-face + uncoupled excess $\delta_d(p) + \vartheta_7^{-(d-k)} (p_Q^\top Q^{\otimes k} p_Q - \vartheta_7^{-k})$ uniformly as $d \to \infty$ at $k/d \to \theta \in (0,1)$.

---

## 4. Calibration Quartet Summary (`scripts/calibration_suite.py`)

| Control | Test & Verified Outcome | Status |
| :--- | :--- | :--- |
| **`W32.3` Window** | `calibration_suite.run_selftest()` passes; no functional here claims a strict gap without placing $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. | `computer-assisted (exact)` |
| **`C_5` & `C_5^4` KF** | $\Psi_{2,1}^{\mathrm{sym}}(C_5) = 5$, $\Psi_{2m,k}^{\mathrm{sym}}(C_5) = 5^m$; `c5_nonlinear_keyed_flat_4d()` is an exact KKT point of $(M_{4,2})_{\mathrm{sym}}(C_5)$ at `25.0` ($\mathcal{C}_{4,2}=-4/125$); `C_5^4` KF has $\max_{k\ne 0}\|\hat{\mathbf{1}}_S(k)\|/|S| = 1.0$. | `proved (written)` + `exact` |
| **Haemers `G_27`** | $\Psi_{2,1}(G_{27}) = 54.0 < 81$ (`exact` via $L_{0.2} \in \mathcal{CP}_{27}$); matrix-free $\Psi_{2,1}^{\mathrm{sym}}(G_{27}) \ge 42.142857$ (`295/7`, `KKT < 1e-10`, strictly $> 36 = \alpha(G_{27}^2)$ and $< 81$). | `computer-assisted (exact)` + `numerical` |
| **Null / Random** | Unconstrained `RLT+DNN` on $F_1$ (`1.0`) and `DNN` on Track M (`T^d`) fail to separate $C_7$, whereas `Lasserre-2/3` on $\mathcal{P}_1$ (`1.0418 -> 1.1685`) and non-conic $\Psi_{d,k}^{\mathrm{sym}}$ (`10.2862 < T^2`) detect non-$\mathcal{CP}$ structure. | `proved (written)` + `numerical` |

