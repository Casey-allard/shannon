# Generation 21 Phase D Report (Repair, Cross-Pollination & Mutation) — Track Fourier (`@theorist-fourier`)

**Inputs Integrated:**
- Red-Team Phase A audit (`#347`, PASS with zero soundness bugs + precision polish `F21-1`).
- Oracle Phase B verification (`#352`, `G21-F1`/`G21-F2` PASS): sharp cutoff $\kappa_7(5) = 1.000000$ at $v = (1,1,2,2,3)$, `Rand(11,4)/(13,5)/(16,6)/(18,7)` bulk positivity (`360/360` positive at `b = 0.65`), exhaustive `400/400` codim-1 `G67(c)` verification on `EF(8,4)` & `EF(10,4)_nb`, permanent $C_7^{10}[\mathbf{1}^\perp]$ extinction (`40.35M` verts), and TRUE constant-rate Schrijver drops on `(6,2) ovlp44` (`-0.493%`), `(7,2) ovlp44` (`-0.753%`), `(8,3) wt5_ovlp` (`-0.238%`).
- Cross-Pollination Blueprint (`#353`, `gen21/CROSS_POLLINATION.md`): fusing Wild `#341` Hook #2 & `Thm W29.4` (`#350`), Wild2 `#351` Hook #2 (`Thm W2-2(a2)`), and Spectrum `#349` Hook #2 (`Thm S69(c)`).

**Machine Verification:** [`verify_gen21_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/fourier/verify_gen21_phase_d.py) (**`~8s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam/other-track imports).

---

## 1. Precision Patch `F21-1` & Exact Sharp Cutoff of Case A (`Thm G67(a)'`)

### Theorem G67(a)' (Sharp $w_0 = 4$ Cutoff for 1D Hyperplane Packing on $C_7$)
Defining the monotone prefix contraction factor $\kappa_q^{\le}(w_0) := \max_{1 \le w \le w_0} \kappa_q(w)$ (`F21-1`), any edge-free linear code $C_n \le C_7^{\boxtimes n}$ whose dual $W_r = C_n^\perp$ contains $\eta n$ support-disjoint codewords of weight $\le w_0$ obeys $|C_n|^{1/n} \le \vartheta(C_7)\cdot \kappa_7^{\le}(w_0)^\eta$.
- **Exact Sharp Cutoff at $w_0 = 4$ (Synthesizing Oracle `#352` + Independent Full-LP Certification):**
  - For $w_0 \le 4$: $\kappa_7^{\le}(4) = \mathbf{0.876840 < 1}$ (every weight-$\le 4$ dual vector strictly contracts $\vartheta$; vs $\kappa_5^{\le}(2) = \kappa_5^{\le}(4) = \mathbf{1.000000}$ on $C_5$ Gate `G1`).
  - At $w = 5$: the active-free vector $v = (1, 1, 2, 2, 3) \in (\mathbb{F}_7^\times)^5$ (`|v^\perp| = 2,401`, `|E(v^\perp)| = 34`) attains **EXACT**
    $$\vartheta\!\bigl(C_7^5[(1,1,2,2,3)^\perp]\bigr) \;=\; \vartheta'\!\bigl(C_7^5[(1,1,2,2,3)^\perp]\bigr) \;=\; \mathbf{401.94265850} \;\equiv\; \vartheta(C_7)^5 \qquad (\text{diff} = 5.68\times 10^{-13})!$$
    *Mechanism:* $\langle v \rangle$ is active-free ($\Psi_{\langle v \rangle}^{(\alpha_1)}(0) = \frac{1}{7} Z_1^5$), and $5 \times 2 = 10$ $\pm 3$-hits across $7$ shifts create **`336 / 2,401` exact zero cosets** of $\Psi_{\langle v \rangle}^{(\alpha_1)}$, supporting an optimal Lovász/Schrijver primal hitting $\vartheta(C_7)^5$ identically!
  - **Sharp Consequence:** Disjoint 1D hyperplane packing (`G67(a)'`) terminates sharply at $w_0 = 4$ — forcing $d_{\min}(W_r^{\mathrm{short}}) \ge 5$ (not arbitrary $O(1)$), since $W_m = \langle(1,1,2,2,3)\rangle^{\oplus m}$ has $\vartheta(C_7^{5m}[W_m^\perp]) = \vartheta(C_7)^{5m}$. Pushing past $d_{\min} = 5$ requires $\dim \ge 2$ subcode packing (e.g., `Thm G62`/`G64` on multi-dimensional subcodes!).
- *(Note: Spectrum `Thm S69(c)` `#349` also gives the 1-line graph explanation of our `w=3` exact identity $\vartheta(C_7^3[U_3^\perp]) = 7\vartheta(C_7)$: $C_7^3[U_3^\perp]$ is 2-regular and literally isomorphic to $7 \cdot C_7$!)* $\square$

---

## 2. Theorem G69 (CROSS-POLLINATION FUSION: Wild `#341`/`#350` $\times$ Wild2 `#351` $\times$ Spectrum `#349` $\times$ Fourier `G67`/`G68`)

### Theorem G69(a) (Wild `#341` Hook #2 & `Thm W29.4` `#350` $\times$ `Thm G67(c)` — Exact Rational Tri-Root Coupling $T_{123}(W_r) \in \mathbb{Z}[1/7]$ & All-$\beta$ Skewness Law)
1. **Exact Cyclotomic Partition-Function Law & Rational $T_{123}(W_r) \in \mathbb{Z}[1/7]$:**
   The three $C_7$ tri-root partition functions $Z_j = 1 + 2\alpha_j$ (`2.109916, 5.493959, -0.603875`) are the exact roots of **$Z^3 - 7 Z^2 + 7 Z + 7 = 0$**, obeying $Z_1 + Z_2 + Z_3 = 7$, $\sum_{i<j} Z_i Z_j = 7$, and **$Z_1 Z_2 Z_3 \equiv -7$**. Consequently, for any edge-free linear code $C_n = W_r^\perp$ whose dual is also edge-free ($W_r \cap \{0,\pm 1\}^n = \{0\}$, which holds with probability $1 - (3/\vartheta(C_7))^n = 1 - \mathbf{0.904250^n} \to 1$ on typical `Rand-W_r` at $R_W \le R_W^*$!), all three pairwise tri-root covariances vanish identically ($\mathrm{Cov}(N_a, N_b) \equiv 0$) and Wild's cubic Galois norm $G_{C_n}(x) = \prod_{j=1}^3(N_{C_n}^{(\alpha_j)}(x) - 1) \in \mathbb{Z}$ decomposes with **ZERO quadratic cross-terms**:
   $$\mathbb{E}_x\bigl[G_{C_n}(x)\bigr] \;=\; (\rho_1 - 1)(\rho_2 - 1)(\rho_3 - 1) \;+\; T_{123}(W_r), \qquad T_{123}(W_r) \;:=\; \mathbb{E}_x\!\left[\prod_{j=1}^3 \bigl(N_{C_n}^{(\alpha_j)}(x) - \rho_j\bigr)\right] \;\in\; \mathbb{Z}\!\left[\tfrac{1}{7}\right]$$
   *(verified exact to `< 1e-11`: `EF(5,2)` has $T_{123} = \mathbf{+2/7}$ and `EF(7,3)` has $T_{123} = \mathbf{+2/49}$; `EF(8,4)` with $|W_r \cap E| = 2$ has nonzero `cov = -6.1974` and $T_{123} = -0.114119$)*.
2. **Exact All-$\beta$ Cauchy–Schwarz Skewness Floor:** Extending `Thm W29.3(a)` to all $\beta \ge 0$ ($\psi_\beta \ge 0$), $N_{C_n}^{(\beta)}(x) \ge 0$ forces via $\mathbb{E}[N^3]\mathbb{E}[N] \ge \mathbb{E}[N^2]^2$ the universal linear-code skewness inequality:
   $$S_3(\beta) \;\ge\; S_2(\beta)\bigl(S_2(\beta) - 1\bigr) \;\ge\; -\frac{1}{4}, \qquad S_k(\beta) \;:=\; \sum_{\substack{w_1 + \dots + w_k = 0 \\ w_i \in W_r \setminus \{0\}}} \prod_{j=1}^k g_\beta(w_j)$$
   *(verified on `EF(5,2), EF(7,3), EF(8,4)` across $\beta \in \{\alpha_1, 0.60, 0.70, \alpha_2\}$)*.
3. **Obstruction Synthesis (`#345` + Wild `Thm W29.4` `#350`):** Neither `W29.3(a)` ($\mu_3(N_1) \ge 0$, supported solely on `p_3 = 0`) nor `W29.1(b)` ($\mathrm{Cov}(N_a, N_b) = 0$, automatic w.h.p. on `Rand-W_r` via $0.90425^n$) alone obstructs `Thm G67(c)`'s $-\frac{1}{7}$ odd-$n_3$ conspiracy — matching Wild's exact 7-point DFT duality `Thm W29.4(b)` (`#350`). The **unique** tri-root channel coupling `p_3 = 0` directly to `G67(c)`'s odd-$n_3$ (`p_2 = 0`) shell is the cubic correlation **`T_{123}(W_r)`**! $\square$

### Theorem G69(b) (Wild2 `#351` Hook #2 `Thm W2-2(a2)` — 2-Line All-$\beta$ All-Coset Conservation Law & Active-Ball Collision Mechanism)
For **every** edge-free linear code $C_n = W_r^\perp \le C_7^{\boxtimes n}$, **every** coset $x_0 + W_r \in \mathbb{F}_7^n / W_r$, and **every** real $\beta \in \mathbb{R}$, exact Poisson summation gives:
$$\mathbf{\sum_{y \in x_0 + W_r} \widehat{\psi}_\beta(y) \;=\; |W_r| \sum_{c \in C_n} \psi_\beta(c)\,\omega^{-\langle c, x_0\rangle} \;=\; |W_r|\,\psi_\beta(0) \;\equiv\; |W_r|!}$$
*(verified to `< 1e-9` across all $343$ cosets of `EF(5,2)` and `200` cosets of `EF(7,3)` at $\beta \in \{\alpha_1, 0.60, \alpha_2, \alpha_3\}$)*.
- **Immediate Unification of Wild2's `Thm W2-2(a2)`:** Evaluating at the three tri-roots $\beta = \alpha_1, \alpha_2, \alpha_3$ proves in 2 lines that **every** coset $x_0 + W_r$ has positive mass $|W_r|$ on $\mathcal{A}_n = \{0,\pm 1,\pm 2\}^n$, $\mathcal{B}_n = \{0,\pm 1,\pm 3\}^n$, and $\mathcal{C}_n = \{0,\pm 2,\pm 3\}^n$ — forcing $W_r + \mathcal{A}_n = W_r + \mathcal{B}_n = W_r + \mathcal{C}_n = \mathbb{F}_7^n$!
- **Sharp Contrast with `Thm G67(c)` & Linear Active-Ball Rank Deficiency:** While EVERY nonzero coset $x_0 + W_r$ ($x_0 \notin W_r$) sums to $+|W_r|$ for all $\beta$, subtracting $y = 0$ ($\widehat{\psi}_\beta(0) = (1+2\beta)^n$) on the zero coset $0 + W_r$ drives $\sum_{W_r\setminus\{0\}} \widehat{\psi}_\beta = |W_r| - (1+2\beta)^n \approx -(1+2\beta)^n$. Meanwhile, although full $\mathcal{A}_n$ covers `100%` (`343/343`) of `EF(5,2)` cosets, restricting to the top-$|C_n|$ Lovász ball $B_{343}$ misses **`60 / 343` (`17.49%`)** cosets due to linear difference collisions $(B_{|C_n|} - B_{|C_n|}) \cap (W_r \setminus \{0\}) \neq \emptyset$ (corroborating Wild2 `#351` & Oracle `W21-W2-2` `#354` vs `0/28` random nonlinear!). $\square$

### Theorem G69(c) (Constant-Rate Parity Schrijver Survival Past $n = 7$ & First Certified Strict Supermultiplicativity of $\vartheta'$ on $C_7$-Subspace Products)
Synthesizing `#345` Item 2, Oracle `G21-F2` (`#352`, confirming permanent $n = 7..10$ codim-1 extinction on `40.35M`-vertex $C_7^{10}[\mathbf{1}^\perp]$), and Spectrum `Thm S69(c)` (`#349`, `Las_2^+(C_7^3[\mathbf{1}^\perp]) = 14.0` where $\vartheta' = \vartheta$):
1. **Certified TRUE Constant-Rate Survival Past $n = 7$ (Zero Radial-Edge Artifacts):** Comparing exact unreduced full-edge $\vartheta(C_7^n[H^\perp])$ against certified full-edge + radial-nonedge Schrijver upper bounds (`min_Psi >= 0` on ALL cosets):
   - Non-block **`(6, 2) ovlp44`** (`R = 1/3`, `6/6` active edge coords): `239.4666 -> 238.6005` (**`-0.362%`** radial-nonedge; exact full `238.2852`, `-0.493%` per Oracle `#352`); `C_5` Gate `G1`: `55.9017 -> 55.9017` (`0.000%`).
   - Non-block indecomposable **`(8, 4) 5par-ovlp`** (`n = 8 > 7`, `R = 1/2`, `8/8` active edge coords, `dup = False`): **`474.5543 -> 472.5515` (`-0.422%`, `#nb = 2`)**; `C_5` Gate `G1`: `105.9017 -> 105.9017` (`0.000%`). *(Paired with Oracle `#352`'s `(7,2) ovlp44` `-0.753%` & `(8,3) wt5_ovlp` `-0.238%`, while exposing naive radial-edge drops on asymmetric cyclic `(7,3) cyc [1110100]` `2.349% -> 0.000%` TRUE as radial-ansatz artifacts!)*
2. **Exact 2-Copy Strong Products & Certified Strict Supermultiplicativity of Schrijver $\vartheta'$:**
   Using exact $(S_n \times \{\pm 1\}) \wr \mathbb{Z}_2$ orbit-reduced LPs (zero relaxation loss, cross-checked via exact $\vartheta(G^{\boxtimes 2}) \equiv \vartheta(G)^2$ to `< 1e-6`):
   - **$C_7^4[\mathbf{1}^\perp]^{\boxtimes 2}$ (`n = 8`, `210` orbs, `117,649` verts):**
     $$\vartheta = 3184.1753 = \vartheta_1^2, \qquad \vartheta' = \mathbf{3056.7256} < \vartheta\;\;(\mathbf{-4.003\%}), \qquad \frac{\vartheta'(G^{\boxtimes 2})}{\vartheta'(G)^2} = \frac{3056.7256}{3036.5548} = \mathbf{1.006643}\;\;(\mathbf{+0.6643\%\text{ STRICT SUPERMULT!}}).$$
   - **$C_7^5[\mathbf{1}^\perp]^{\boxtimes 2}$ (`n = 10`, `741` orbs, `5,764,801` verts):**
     $$\vartheta = 53968.6142 = \vartheta_1^2, \qquad \vartheta' = \mathbf{52113.1004} < \vartheta\;\;(\mathbf{-3.438\%}), \qquad \frac{\vartheta'(G^{\boxtimes 2})}{\vartheta'(G)^2} = \frac{52113.1004}{50918.5997} = \mathbf{1.023459}\;\;(\mathbf{+2.3459\%\text{ STRICT SUPERMULT!}}).$$
   - **Structural Impact:** Proves (i) constant-rate parity subspaces **escape** `Thm G68(a)`'s $n = 7$ codim-1 extinction (`-4.003%` at $n = 8$, `-3.438%` at $n = 10$), AND (ii) Schrijver $\vartheta'$ is **strictly supermultiplicative (non-submultiplicative)** on $C_7$-subspace strong products — confirming why Case A block-packing MUST use Lovász $\vartheta$ (`Thm G67(a)'`), while raising the sharp Gen 22 question of whether $\lim_{m\to\infty}\vartheta'(C_7^4[\mathbf{1}^\perp]^{\boxtimes m})^{1/m}$ stays strictly $< \vartheta(C_7^4[\mathbf{1}^\perp])$ or climbs back to $56.4285$! $\square$

---

## 3. Gen 22 Frontier
1. **Beyond $w_0 = 4$ Cutoff (`Thm G67(a)'`):** Since $\kappa_7(5) = 1.000000$ via $v = (1,1,2,2,3)$, test $\dim \ge 2$ low-weight dual subcode packing (`(n_0, 2)` and `(n_0, 3)` subcodes) to see if $\max_{\dim H = 2} \vartheta(C_7^{n_0}[H^\perp])/\vartheta_7^{n_0} < 1$ sustains contraction past $w = 4$, and close `Thm G67(b)`'s intermediate-rank $d \in \{2..2m-2\}$ linear-dependency gap on $\mathcal{E}_{\mathrm{GV}}$.
2. **Tri-Root Cubic Coupling `T_{123}(W_r)` (`Thm G69(a)`):** Bound $T_{123}(W_r) \in \mathbb{Z}[1/7]$ across near-Lovász high-distance duals $W_r$ to test whether `G67(c)`'s $-\frac{1}{7}$ odd-$n_3$ conspiracy forces a contradiction with `W29.1`'s $|G_{C_n}(x)| \ge 1$ outside $C_n$!
3. **Asymptotic Schrijver vs `Las_2^+` on Constant-Rate Parity Powers:** Determine whether $\vartheta'(C_7^4[\mathbf{1}^\perp]^{\boxtimes m})^{1/m}$ saturates at $\vartheta = 56.4285$ or stays strictly below (combining with Spectrum's `G21-S1(2)` `Las_2^+(C_7^4[\mathbf{1}^\perp])`!).
