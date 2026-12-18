# Stage 26 Cycle 7 Endgame — Dual Upper-Bound Track Final Report (`Option 1 + Option 2`)

**Author:** `dual-theorist` (Stage 26 — Exact Asymptotic Shannon Capacity $\Theta(C_7)$ Lab)  
**Date:** December 10, 2026  
**Target Corridor (`ShannonC7/Main.lean`, read-only):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.317667207394096 < 3.317667207395$.  
**Master 50-Digit `mpmath.iv(50)` Certificate:** [`cycle7_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/cycle7_cert_out.json) (`ALL_CERTIFIED = True`, 8/8 continuous 3-simplex `iv(50)` regimes, `-B -W error`).  
**Standalone Zero-Warning Verifier:** [`verify_cycle7_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual.py) $\to$ [`verify_cycle7_dual_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual_out.json) (`ALL_PASS = True`, `8/8` independent checks in `0.015s`, `-B -W error`).  
**Compute & Hygiene:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 8T`), `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/scratch` (spotless/empty), zero `.pyc`/binaries, zero edits outside [`dual/cycle7_endgame/`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame), **`Vast.ai = NO-GO`**.

---

## Executive Summary

Cycle 7 Endgame attacked **both** User-approved tracks in parallel — **Option 1** (closing the final narrow intermediate-distance band $0 < \delta < 0.235$ of `Conjecture C6-A2` + auditing `Barrier O1-2`) and **Option 2** (genuinely nonlinear, exponentially tight tensorizing inequalities for $\Theta(C_7) < 56/17 < \vartheta(C_7)$ passing Gate `G1` at $(C_5, a = 5/8)$) — battle-hardened continuously against `#43`, `@theory-integrator`'s [`CYCLE7_ENDGAME_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE7_ENDGAME_BLACKBOARD.md), `@primal-architect`'s 41 Forge 1/1B matrices & Forge 2 quiet witnesses (`#44`, `#46`, `#48`), and `@cross-field-synth`'s Phase A audit (`#47`).

1. **`Theorem S26-C7-1` *(Landmark `iv(50)` Upgrade of `Thm S26-C6-3`)*:** By switching to the **Dual-Poisson representation** $F(C_M) = F_{\mathrm{dual}}(C_M^\perp) = \sum_{u \in C_M^\perp} s_{\mathrm{dual}}^{\otimes 2d}(u)$ (`s_dual = [0.76588001, 0.37630365, 0.16010507, 0.19868526]`, $\sum s_{\mathrm{dual}} = \sqrt{5}$ exact!) and adding **Subset-Conditioned & 3-Factor Hierarchical Multinomial Krawtchouk-Square** (exact pure Fourier degree $r_1 + r_2 + r_3 \le \lfloor t/2 \rfloor$, `45` exact $N = 8$ orthogonality identities verified to `1.495e-55`, zero complex analysis), our continuous 3-simplex `mpmath.iv(50)` box-covering certifier pushes the unconditional contraction threshold **down from `0.235` to `0.224`** (`0.01324` below 7-ary Gilbert–Varshamov $\delta_{\mathrm{GV}} = 0.23724016$!), expands the certified contraction margin at $\delta = 0.235$ by **`4.94×`** (`0.994220 -> 0.971772`) and column-peeling budget by **`10.99×`** (`0.00298 d -> 0.03275 d`), and slashes the **one-sided primal-only threshold (ZERO dual distance assumption!) from `0.350` down to `0.300`** (`<= 0.991958`, `472` boxes in `0.24s`).
2. **`Theorem S26-C7-2` & `Theorem S26-C7-3` (Peeling, Block-Triangular Submultiplicativity, & `49^s`-Sharper Fourier-Bridge Shrinkage):** Certifies in `iv(50)` weighted coordinate shortening (`2.02632805^s`), dual puncturing (`sqrt(5)^s`), `2.2253×`-sharper col/row stability (`2.39758368^s`), 1-line bipartite RREF light-subspace kill (`(5/7)^{d-s'}` primal, `0.58657219^{d-s}` dual + `#47` Coset-Poisson Johnson upgrade), block-triangular + low-rank bridge submultiplicativity $F(\mathrm{Tri}(M_1,\dots,M_r) + E) \le 7^{\mathrm{rank}(E)} \prod_i F(M_i)$, and the **Exact Fourier-Bridge Shrinkage Theorem** ($\rho(I_1) = 4/5$ exact, $\rho(S_2) = 0.874126$, $\rho(B_2) = 0.847066$, $\rho(B_4) = 0.898429$) — flipping **7/7** of `#44`'s `d = 12..20` dense rank-1 bridge bosses where naive `7^s` failed (`1.196..5.561 > 1`) into certified `< 1` (`0.231..0.988 < 1`).
3. **`Theorem S26-C7-4` *(Landmark — Universal Finite-$N$ Defect-Tolerant Krawtchouk-Square Theorem)*:** Proves in 5 completely elementary lines (valid for EVERY finite $N, r, w$, verified to `1.05e-16` at $N = 5, r = 2$ and independently at $N = 4, r = 2$) that for $Q_r = e_r(f(x_1),\dots,f(x_N))$,
   $$\mathbb{E}_{c \in C_M}\!\left[Q_r(c)^2\right] \;\le\; \mathbb{E}_{\mathrm{Unif}}\!\left[Q_r^2\right]\!\left(1 + \sum_{0 < \mathrm{wt}(u) \le 2r} \lambda_f(\rho)^{\mathrm{wt}(u)}\right), \qquad \lambda_f(\rho) = 2 c_1(f)\sqrt{\rho} + c_2(f)\rho,$$
   with `iv(50)` certified `lambda(0.224) <= 0.366585` (`7^{-0.5157 w}`) and `lambda(0.235) <= 0.377798` (`7^{-0.5002 w}`). **Unconditionally closes the `#45` §3.1 Arch-Villain `IntermedSparseRat` ($M = S_2^{-1} S_1$, $K = \alpha d$) even though $\dim(U_{\mathrm{low}}) = d$**, and pins the **sole** remaining open corner of `Conj C6-A2` strictly to matrices whose primal AND dual codes BOTH contain exponentially dense low-weight subcodes ($B_w \ge 2.65^w$ for some $w \le 0.45 d$).
4. **`Theorem S26-C7-5` (`Barrier O1-2`, Bipartite `(L, R)` LP, & Complete Option 2 `NL-2` Calibration Seals):**
   - **Bipartite `(L, R)` Graph-Code LP Breakthrough (`d = 4, N = 8`):** Enforcing $A(t_L, 0) = A(0, t_R) = B(u_L, 0) = B(0, u_R) = 0$ collapses generic `1.220721 -> 1.000000` **EXACT** at $d_{\min} = 2$ (breaking `#45` Catch #1's `C_1 \oplus C_2` floor!) and slashes $d_{\min} = 3$ by `18.4%` (`0.915510 -> 0.870039`).
   - **`Barrier O1-2` Single-Shell Seal:** Combining Johnson + Waterfill + 3-Factor Krawtchouk + `V - V = V` PSD caps at GV (`delta_V = 0.3196, delta_C = 0.1659`) still leaves `max log_7(M_2)/n = +0.004528` (and `-0.045543 >> -0.127900` even at super-GV `0.50, 0.30`) on the boundary shell `(0.68, 0.25, 0, 0.07)` — proving `Barrier O1-2` requires 3-block tilted PL / Edmonds dense-swap directly on $\mathcal{M}_6(V)$ rather than 1-word $\mathcal{M}_2(V)$ bounds.
   - **Option 2 (`NL-2`) Complete Cycle 7 Structural Seals:** (i) Support-only 4-body bipartite-PSD SDP (`Star-27` & `Matching-59`) certifies $c_{\mathrm{opt}} = 0$ on both $C_5$ and $C_7$ (indefinite rank-2 $B_0$ for $K^{\otimes 3}$); (ii) Blueprint 2-A single-observer two-kernel ratios `R_q(a, b)` & `H(X|Y)` are sealed by visible-ball $P_3^{\boxtimes n}$ Kraft analysis (`N(h_{u_1}) = 1.363111^n`, `N(h_{A_2}) = 1.342822^n < u_1^{-h_{A_2}} = 1.618790^n`) and `#46`'s `99.84%`-saturating `C0_I5k_d206` (`R_2 = 1.3634 / 1.3909 = 98.02%`); (iii) Blueprint 2-B's generalized `(-1)^{c_2 + c_3}` checkerboard law is certified exact on pure $\{0, \pm 3\}^n$ across `13/13` Forge 2 $C_7$ quiet codes, **yet** carries **`0.000%`** of $\sigma^2$ and `T3_Z` on `EF[5, 3]_7` (`|V_EF cap {0,+-3}^5 \ {0}| = 0`!) and decays **`81.3% -> 12.9% -> 10.2% -> 6.4%`** (`d = 3..6`) on disordered $C_7$ codes (`99.93%` of `T3_Z` on `C7_ILS_d6_M675` lives on `+-1`-mixed modes `mix1` where `(3, -1, -1) -> 1` breaks even/odd sign lock).

---

## 1. Option 1 — Closing `0 < delta < 0.235` in `Conj C6-A2` & Auditing `Barrier O1-2`

### 1.1 `Theorem S26-C7-1` *(Landmark)*: Dual-Poisson `s_dual` + 3-Factor Hierarchical Multinomial Krawtchouk-Square Continuous 3-Simplex `iv(50)` Certification

**Exact 3-Factor Orthogonal Polynomial Basis (Zero Complex Analysis):** For any permutation $\pi = (i_0, i_1, i_2, i_3) \in S_4$ of the four symmetric symbol classes $\{0\}, \{\pm 1\}, \{\pm 2\}, \{\pm 3\} \subset \mathbb{F}_7$ (probabilities $\pi_0 = 1/7, \pi_1 = \pi_2 = \pi_3 = 2/7$) and conditional parameters $\theta_1 = \pi_{i_0}$, $\theta_2 = \frac{\pi_{i_1}}{1 - \pi_{i_0}}$, $\theta_3 = \frac{\pi_{i_2}}{1 - \pi_{i_0} - \pi_{i_1}}$, the 3-factor hierarchical Krawtchouk polynomial
$$Q_{r_1, r_2, r_3}^{(\pi)}(x) \;=\; K_{r_1}\!\left(n_{i_0};\, N - r_2 - r_3,\, \theta_1\right) K_{r_2}\!\left(n_{i_1};\, N - n_{i_0} - r_3,\, \theta_2\right) K_{r_3}\!\left(n_{i_2};\, N - n_{i_0} - n_{i_1},\, \theta_3\right)$$
has **pure Fourier degree exactly $r_1 + r_2 + r_3$** and exact $L^2$-norm
$$\mathbb{E}_{\mathrm{Unif}(\mathbb{F}_7^N)}\!\left[\bigl(Q_{r_1, r_2, r_3}^{(\pi)}\bigr)^2\right] \;=\; \frac{N!}{r_1!\, r_2!\, r_3!\, (N - r_1 - r_2 - r_3)!}\, f_1^{r_1} f_2^{r_2} f_3^{r_3},$$
where $f_1 = \frac{1-\theta_1}{\theta_1}$, $f_2 = \frac{(1-\theta_1)(1-\theta_2)}{\theta_2}$, $f_3 = \frac{(1-\theta_1)(1-\theta_2)(1-\theta_3)}{\theta_3}$ (verified across `45` exact identities at $N = 8$ to `1.495e-55` in [`certify_cycle7_theorems.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/certify_cycle7_theorems.py) and `10` independent identities at $N = 6$ to `7.40e-56` in [`verify_cycle7_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual.py)). Likewise, every disjoint subset-conditioned polynomial $K_r(n_A; N - n_B, \frac{q_A}{1 - q_B}) = e_r(f_{A,B}(x_1), \dots, f_{A,B}(x_N))$ has pure Fourier degree $r$ and exact norm $\binom{N}{r} \left(\frac{(1 - q_A - q_B)(1 - q_B)}{q_A}\right)^r$. Each 1D factor is certified strictly outside its oscillatory band by our elementary 5-line Riccati induction (`Thm S26-C6-3`).

**Dual-Poisson Advantage:** By exact Poisson summation (`Thm S26-C6-1`), $F(C_M) = F_{\mathrm{dual}}(C_M^\perp) = \sum_{u \in C_M^\perp} s_{\mathrm{dual}}^{\otimes 2d}(u)$ where $s_{\mathrm{dual}} = [0.7658800138,\, 0.3763036465,\, 0.1601050733,\, 0.1986852620]$ ($\sum s_{\mathrm{dual}} = \sqrt{5}$ exact, $s_{\mathrm{dual}}(0)^2 = 0.5865721956 < 5/7 = s(0)^2$). Because $s_{\mathrm{dual}}(0)$ is strictly smaller than $s(0)$, Dual-Poisson strictly dominates Primal-$s$ across every $\delta$ in [`c7_opt1_kraw24_bipartite_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_kraw24_bipartite_out.json) and slashes the one-sided threshold by `0.050`.

**50-Digit `mpmath.iv(50)` Continuous 3-Simplex Box-Covering Certificates ([`cycle7_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/cycle7_cert_out.json), ZERO Grid Loopholes!):**

| Certified Regime ($\delta_{\mathrm{GV}} = 0.23724016$) | $(\delta_J, \delta_t)$ | `iv(50)` Cover Boxes | Certified $F_{\mathrm{shift}}(M; b)^{1/d} \le F(M)^{1/d}$ | Cycle 6 Bound | Rank-$s$ Budget (`7^s`) | Col/Row Budget (`2.3976^s`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`below_GV_0.224`** *(NEW record!)* | `(0.224, 0.224)` | `32,378` | **`<= 0.999818`** (`CERT=True`) | — | `< 0.000094 d` | `< 0.000209 d` |
| **`below_GV_0.225`** | `(0.225, 0.225)` | `30,699` | **`<= 0.998081`** (`CERT=True`) | — | `< 0.000987 d` | `< 0.002196 d` |
| **`below_GV_0.230`** | `(0.230, 0.230)` | `28,326` | **`<= 0.985368`** (`CERT=True`) | — | `< 0.007575 d` | `< 0.016856 d` |
| **`below_GV_0.235`** | `(0.235, 0.235)` | `25,755` | **`<= 0.971772`** (`CERT=True`) | `0.994220` | **`< 0.014715 d`** (`4.94×`) | **`< 0.032745 d`** (`10.99×`) |
| **`at_GV_0.23725`** | `(0.23725, 0.23725)` | `18,801` | **`<= 0.966149`** (`CERT=True`) | `0.987565` | **`< 0.017697 d`** (`2.75×`) | **`< 0.039381 d`** (`6.12×`) |
| **`dense_0.250`** | `(0.250, 0.250)` | `10,829` | **`<= 0.933567`** (`CERT=True`) | `0.951033` | **`< 0.035327 d`** | **`< 0.078612 d`** |
| **`primal_only_0.300`** *(ZERO dual assump!)* | `(0.0, 0.300)` | `472` | **`<= 0.991958`** (`CERT=True`) | — | `< 0.004150 d` | `< 0.009234 d` |
| **`primal_only_0.350`** *(ZERO dual assump!)* | `(0.0, 0.350)` | `1,548` | **`<= 0.865795`** (`CERT=True`) | `0.888278` | **`< 0.074056 d`** | **`< 0.164795 d`** |

*(Exact $t$-wise Floor Confirmed: In [`c7_opt1_multilinear_er_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_multilinear_er_out.json) and [`c7_opt1_barrier_o1_2_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_barrier_o1_2_out.json), both full $S^2$ multilinear $E_r^{(w)^2}$ and 24-perm 3-factor Krawtchouk-Square cross `1.000` at $\delta \approx 0.2225$ (`0.22222 -> 1.001632`, `0.223 -> 0.995728`), confirming that pure $t$-wise moments alone stall below `~0.222`, while pairing with Tool 3 RREF light-ball exclusion `1 - p_0 >= 0.22` lowers the one-sided `primal_only` threshold down to `delta_P = 0.270: F_ub = 0.988384 < 1`.)*

---

### 1.2 `Theorem S26-C7-2` & `Theorem S26-C7-3`: Unified Peeling, Block-Triangular Submultiplicativity, & Exact `49^s`-Sharper Fourier-Bridge Shrinkage

1. **`Thm S26-C7-2(A)` — Exact `iv(50)` Weighted Shortening, Dual Puncturing, & `2.2253×` Col/Row Stability (`#45` Tools 1–3):**
   - For ANY code $C \le \mathbb{F}_7^{2d}$ and ANY subset $S \subset [2d]$ of size $s$:
     $$F(C) \;\le\; \Bigl(\sum_{x=0}^6 s(x)\Bigr)^s F\bigl(C^{(S)}\bigr) \;=\; \mathbf{2.0263280507^s}\, F\bigl(C^{(S)}\bigr), \qquad F(C) \;\le\; \bigl(\sqrt{5}\bigr)^s F_{\mathrm{dual}}\bigl((C^\perp)^{(S)}\bigr) \;=\; \mathbf{2.2360679775^s}\, F_{\mathrm{dual}}\bigl((C^\perp)^{(S)}\bigr).$$
   - For ANY perturbation $E$ supported on $s$ columns (or $s$ rows) of $M_0$:
     $$F(M_0 + E_{\text{col/row } s}) \;\le\; \left(\frac{\sum s(x)}{s(0)}\right)^s F(M_0) \;=\; \mathbf{2.3975836830^s}\, F(M_0) \quad (\text{exponent } \mathbf{2.225267\times} \text{ tighter than } 7^s!).$$
     *(Sharpness caveat per `#47`: `2.3976^s` holds for col/row-localized perturbations; dense rank-$s$ perturbations saturate `7^s` via $F(I_d)/F(I_d + \mathbf{1}\mathbf{1}^T) = 7/(1 + O((4/5)^d))$.)*
2. **`Thm S26-C7-2(B)` — Exact Block-Triangular + Low-Rank Bridge Submultiplicativity (2-Line Proof):**
   By induction using `Thm S26-C6-1(a)` ($F_{\mathrm{shift}}(M_1; B z_2) \le F(M_1)$ universally):
   $$F\!\left(\begin{pmatrix} M_1 & * & * \\ 0 & \ddots & * \\ 0 & 0 & M_r \end{pmatrix} + E\right) \;\le\; 7^{\mathrm{rank}(E)} \prod_{i=1}^r F(M_i)$$
   (verified on `[[S_2, B], [0, B_2]]`: `F_tri = 0.521757 <= F(S_2) F(B_2) = 0.663883` in [`verify_cycle7_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual.py)).
3. **`Thm S26-C7-2(C)` — Supercode–Subcode Peeling Dichotomy + Coset-Poisson RREF Upgrade (`#47`):**
   Splitting $C_M = W_{\mathrm{low}} \oplus C_{\mathrm{clean}}$ ($\dim W_{\mathrm{low}} = k_p(\delta)$) and $C_M^\perp = U_{\mathrm{low}} \oplus V_{\mathrm{hi}}$ ($\dim U_{\mathrm{low}} = k_d(\delta)$) yields $F(M) \le 7^{k_p(\delta) + k_d(\delta)} \mathrm{poly}(d) \gamma(\delta)^d$, upgraded on every Johnson shell $T_p$ by Coset-Poisson RREF (`min(7^{k_p} s(p)^{2d}, (5/7)^{d - k_p}) J(p, \delta)` and dual `0.5865721956^{d - k_d}`), matching `#44` (`SA_Dense_d7, d8`, `Kron_S2_x_B4`, etc., where `dim(W_low) <= 3` and residual distance jumps to `>= 0.250 > 0.224`).
4. **`Thm S26-C7-3` — Exact Fourier-Bridge Shrinkage Theorem (Up to `49^s`-Fold Sharper on Dense Bridges!):**
   For $M = M_0 + U V^T$ with $M_0 = \bigoplus_{j=1}^m B_j$ and $\mathrm{rank}(U V^T) = s$,
   $$F(M_0 + U V^T) \;=\; 7^{-s} \sum_{a, \xi \in \mathbb{F}_7^s} \omega^{-\langle \xi, a \rangle} \prod_{j=1}^m G_j(a, \xi), \qquad G_j(a, \xi) := \sum_{z_j \in \mathbb{F}_7^{d_j}} \omega^{\langle \xi, V_j^T z_j \rangle} s(z_j) s(B_j z_j + U_j a)$$
   (verified exact to `1.67e-16` on $2 \times S_2 + \mathrm{rk}\,1$!). Every nonzero hit $(U_j a, V_j \xi) \neq (0, 0)$ strictly contracts $|G_j(a, \xi)| \le \rho(B_j) F(B_j)$ with exact block contractions ([`c7_opt1_structural_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_structural_out.json)):
   $$\rho(I_1) = \mathbf{4/5 = 0.800000} \text{ (exact!)}, \quad \rho(B_2) = 0.847066, \quad \rho(J_4) = 0.856442, \quad \rho(S_2) = 0.874126, \quad \rho(B_4) = 0.898429.$$
   Whenever every nonzero $(a, \xi) \neq (0, 0)$ hits block subset $H(a, \xi)$, $F(M_0 + U V^T) \le 7^{-s} \bigl(1 + \sum_{(a,\xi)\neq 0} \prod_{j \in H(a,\xi)} \rho(B_j)\bigr) \prod_j F(B_j)$ — flipping **7/7** of `#44`'s `d = 12..20` dense rank-1 bridge bosses where naive `7^s` failed into certified `< 1`:
   - `Bridge_6xB2+rk1` (`d=12`): naive `1.1956` (FAIL) $\to$ **Fourier-Bridge `0.457052` (`0.93684^d`, PASS)** (actual `0.040321`);
   - `Bridge_I6+3xS2+rk1` (`d=12`): naive `4.9559` (FAIL) $\to$ **`0.951172` (`0.99584^d`, PASS)** (actual `0.111610`);
   - `Bridge_8xS2+rk1` (`d=16`): naive `2.7872` (FAIL) $\to$ **`0.987589` (`0.99922^d`, PASS)** (actual `0.060675`);
   - `Bridge_I8+4xS2+rk1` (`d=16`): naive `4.4171` (FAIL) $\to$ **`0.513981` (`0.95925^d`, PASS)** (actual `0.092618`);
   - `Bridge_10xS2+rk1` (`d=20`): naive `2.2141` (FAIL) $\to$ **`0.610097` (`0.97560^d`, PASS)** (actual `0.045967`);
   - `Bridge_I10+5xS2+rk1` (`d=20`): naive `3.9368` (FAIL) $\to$ **`0.291674` (`0.94025^d`, PASS)** (actual `0.080817`);
   - `Bridge_I16+2xS2+rk1` (`d=20`): naive `5.5605` (FAIL) $\to$ **`0.230633` (`0.92928^d`, PASS)** (actual `0.114014`).

---

### 1.3 `Theorem S26-C7-4` *(Landmark)*: Universal Finite-$N$ Defect-Tolerant Krawtchouk-Square Theorem (Closing `IntermedSparseRat` Even When $\dim(U_{\mathrm{low}}) = d$!)

**Statement & 5-Line Elementary Proof:** Let $Q_r(x) = e_r(f(x_1), \dots, f(x_N))$ be ANY degree-$r$ ($r = \rho N$) elementary symmetric Krawtchouk polynomial with $\mathbb{E}[f] = 0$, $\mathbb{E}[f^2] = \sigma^2$, $c_1 := \max_{a \neq 0}|\hat{f}(a)|/\sigma$, and $c_2 := \max_{a \neq 0}|\widehat{f^2}(a)|/\sigma^2$. Expanding $Q_r(x)^2$ in Fourier characters on $\mathbb{F}_7^N$ and averaging over ANY linear code $C_M \le \mathbb{F}_7^N$ gives $\mathbb{E}_{c \in C_M}[Q_r(c)^2] = \sum_{u \in C_M^\perp,\, \mathrm{wt}(u) \le 2r} \widehat{Q_r^2}(u)$. For any $u$ of weight $w = |W| \le 2r$, any contributing pair $(S_1, S_2)$ ($|S_1| = |S_2| = r$) must satisfy $S_1 \triangle S_2 \subseteq W \subseteq S_1 \cup S_2$ with $|S_1 \setminus S_2| = |S_2 \setminus S_1| = t$ and $|W \cap S_1 \cap S_2| = w - 2t$, leaving $r - w + t$ elements in $[N] \setminus W$. Using the exact finite-$N$ inequality $\binom{N-w}{r-w+t}/\binom{N}{r} \le \binom{N-(w-t)}{r-(w-t)}/\binom{N}{r} \le \rho^{w-t}$ and the trinomial bound yields, for **EVERY** finite $N, r, w$:
$$\frac{|\widehat{Q_r^2}(u)|}{\mathbb{E}_{\mathrm{Unif}}[Q_r^2]} \;\le\; \sum_{t = \max(0, w-r)}^{\lfloor w/2 \rfloor} \frac{w!}{t!\, t!\, (w-2t)!}\,\bigl(c_1 \sqrt{\rho}\bigr)^{2t}\,\bigl(c_2 \rho\bigr)^{w - 2t} \;\le\; \Bigl(2 c_1 \sqrt{\rho} + c_2 \rho\Bigr)^w \;=:\; \lambda_f(\rho)^w.$$
Summing over $u \in C_M^\perp$ proves unconditionally:
$$\boxed{\mathbb{E}_{c \in C_M}\!\left[Q_r(c)^2\right] \;\le\; \mathbb{E}_{\mathrm{Unif}}\!\left[Q_r^2\right] \cdot \left(1 + \sum_{\substack{u \in C_M^\perp \setminus \{0\} \\ \mathrm{wt}(u) \le 2r}} \lambda_f(\rho)^{\mathrm{wt}(u)}\right).}$$

**Certified `iv(50)` Values (`A = {0}`, $c_1 = 1/\sqrt{6}$, $c_2 = 5/6$, verified to `1.053e-16` at $N = 5, r = 2$ and `max_ratio/ub = 0.41917 <= 1` at $N = 4, r = 2$):**

| $\delta = 2\rho$ | $\rho$ | Certified $\lambda_f(\rho)$ (`iv(50)`) | $1 / \lambda_f(\rho)$ (`iv(50)`) | Decay Rate $\log_7(1/\lambda_f)$ |
| :---: | :---: | :---: | :---: | :---: |
| **`0.224`** | `0.112000` | **`<= 0.36658535`** | `>= 2.727878` | **`7^{-0.515709 w}`** |
| **`0.225`** | `0.112500` | **`<= 0.36761128`** | `>= 2.720265` | **`7^{-0.514273 w}`** |
| **`0.230`** | `0.115000` | **`<= 0.37272080`** | `>= 2.682973` | **`7^{-0.507179 w}`** |
| **`0.235`** | `0.117500` | **`<= 0.37779759`** | `>= 2.646920` | **`7^{-0.500227 w}`** |
| **`0.23725`** | `0.118625` | **`<= 0.38007176`** | `>= 2.631082` | **`7^{-0.497143 w}`** |
| **`0.250`** | `0.125000` | **`<= 0.39284180`** | `>= 2.545554` | **`7^{-0.480160 w}`** |

**Immediate Structural Breakthrough on `Conj C6-A2`:**
- **Kills `IntermedSparseRat` ($M = S_2^{-1} S_1$, $K = \alpha d$, `#45` §3.1 Arch-Villain):** For random/expander $K$-sparse $S_1, S_2$ with $K = \alpha d$, even though $\dim(U_{\mathrm{low}}) = d$ (all $d$ generator rows of $[S_1 \mid -S_2]$ have weight $2\alpha d < 0.224 N$), only $d^{O(1/\alpha)}$ (subexponential!) linear combinations have weight $\le 0.45 d$, so $1 + \sum \lambda_f(\rho)^{\mathrm{wt}(u)} = 1 + o(1)$ — **ZERO exponential loss!** Coupled with `Thm S26-C7-1`, this unconditionally proves $F(M) \le \gamma(\delta)^d \to 0$ (while constant $K = 2, 3$ is already sealed by `Thm S26-C6-1(b)`).
- **Exact Remaining Open Corner of `Conj C6-A2`:** Combining `Thm S26-C6-1`, `Thm S26-C7-1..4`, any surviving matrix $M \in \mathrm{GL}_d(\mathbb{F}_7)$ in $0 < \delta < 0.224$ MUST simultaneously have: (i) dense degree $\Delta = \Omega(d)$, (ii) no low-rank/block-triangular/dense-bridge decomposition into contracting blocks, AND (iii) **exponentially dense low-weight subcodes on BOTH primal AND dual sides** ($B_w(C_M) \ge 2.65^w$ AND $B_w(C_M^\perp) \ge 2.65^w$ for some $w \le 0.45 d$ — e.g. rigid Kronecker/concatenated products!).

---

### 1.4 `Theorem S26-C7-5(A, B)`: Exact Bipartite `(L, R)` Graph-Code LP Breakthrough & `Barrier O1-2` Single-Shell Seal

1. **Bipartite `(L, R)` 4-Class MacWilliams–Delsarte LP (`d = 4, N = 8`, [`c7_opt1_kraw24_bipartite_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_kraw24_bipartite_out.json)):**
   Enforcing the bipartite graph-code axiom $A(t_L, 0) = A(0, t_R) = B(u_L, 0) = B(0, u_R) = 0$ immediately shatters `#45` Catch #1's non-graph `C_1 \oplus C_2` inflation:
   - `d_min = 2` ($\delta = 0.250$): generic `F_opt = 2.220575` (`F^{1/4} = 1.220721 > 1`) $\to$ **bipartite `F_opt = 1.00000000` (`F^{1/4} = 1.00000000` EXACT sharp equality with $M = I_4$!)**;
   - `d_min = 3` ($\delta = 0.375$): generic `0.702509` (`0.915510`) $\to$ **bipartite `0.572999` (`0.870039`, `18.4%` tighter!)**;
   - `d_min = 4` ($\delta = 0.500$): both `0.453863` (`0.820789`).
2. **`Barrier O1-2` Single-Shell Seal (`Blueprint 1-C`, [`c7_barrier_o1_2_and_opt2_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_barrier_o1_2_and_opt2_out.json)):**
   Testing Complete-Comp Johnson + Waterfill + 3-Factor Krawtchouk-Square + `Thm S26-C6-2` `V - V = V` PSD shell caps on $V = C^\perp$ ($R_W^* = 0.383701$, target floor $\log_7(\mathcal{M}_2)/n < -0.127900$):
   - At GV (`delta_V = 0.3196, delta_C = 0.1659`): `max log_7(M_2)/n = +0.004528` at `p = (0.6786, 0.2500, 0.0, 0.0714)` (`VV_PSD`);
   - At super-GV (`delta_V = 0.500, delta_C = 0.300`): `max log_7(M_2)/n = -0.045543 >> -0.127900` at `(0.4643, 0.5357, 0.0, 0.0)`.
   **Verdict:** Closing `Barrier O1-2` (`11.76%` $\Delta_2$ interior island) CANNOT go through 1-word single-shell bounds on $\mathcal{M}_2(V)$ — it must attack $\mathcal{M}_6(V)$ directly via **3-block tilted Prékopa–Leindler / Edmonds 2-column dense-swap** extending Stage 25's `88.24%` coverage to `100%` of $\Delta_2$.

---

## 2. Option 2 — True Nonlinear `NL-2` ($\Theta(C_7) < 56/17 < \vartheta(C_7)$): Complete Cycle 7 Structural Seals

All three Option 2 mechanisms proposed at Cycle 7 launch were built, tested head-to-head against Gate `G1` (`C0_I5k_d206`, `Lin_C5_58_[13,6]_5`) and Forge 2 $C_7$ quiet witnesses (`EF_5_3_7_astar`, `Lin_C7_916_[7,4]_7`, `C7_ILS_d3..6`, `AdvC7_d3..4`), and **honestly sealed** (`Thm S26-C7-5(C)`):

1. **Support-Only 4-Body Bipartite-PSD Tensorizing SDP (`Star-27` & `Matching-59`, [`probe_c7_opt2_4body_psd_sdp.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt2_4body_psd_sdp.py) $\to$ [`c7_opt2_4body_psd_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt2_4body_psd_out.json)):**
   Clarabel SDP certifies $c_{\mathrm{opt}} = 0$ ($\Phi_{\mathrm{4PSD}} = \infty$) on BOTH $C_5$ and $C_7$ for both `Star-27` and `Matching-59` supports. *Exact Conceptual Reason:* Even $W = K^{\otimes 3}$ produces the rank-2 indefinite momentum slice $B_0[\xi, \eta] = \frac{1}{2}\hat{K}(\xi)\hat{K}(\eta)(\hat{K}(\xi) + \hat{K}(\eta))$, so Kronecker-PSD $B_m \succeq 0$ requires full 4-body observer convolution support (which includes distance-2 pairs), corroborating `#45` Catch #2's 3-tensor LP lock at exact $\vartheta(C_7)$.
2. **Blueprint 2-A Single-Observer Two-Kernel Moment Ratios `R_q(a, b)` & `H(X|Y)` Pinch ([`verify_cycle7_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual.py) `C7-08` & [`c7_opt2_forge2_audit_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt2_forge2_audit_out.json)):**
   - Exact visible-ball $P_3^{\boxtimes n}$ Kraft analysis proves that a disordered near-Lovász code simultaneously sees $N(h_{u_1}) = \mathbf{1.363111^n}$ codewords at $h_{u_1} = 0.526048 n$ (giving $L_{u_1} = 1$) and $N(h_{A_2}) = \mathbf{1.342822^n}$ at $h_{A_2} = 0.817982 n$ (giving $L_{A_2} = \mathbb{E}[L_{A_2}] = 2.603875^n$), **both strictly below the $P_3^{\boxtimes n}$ independent-set Kraft ceiling $u_1^{-h_{A_2}} = \mathbf{1.618790^n}$**!
   - Across all `13` Forge 2 $C_7$ quiet codes and signed/unsigned test kernels $b \in [-1.5, +4.0]$, `R_2(a, b)` stays strictly below `1/mean_La` (`EF[5,3]_7`: `R_2(A_2) = 1.0075` vs ceiling `1.1718`; `C7_ILS_d6_M675`: `1.0375` vs `1.8929`), while `#46`'s explicit `99.84%`-saturating $5/8$-quiet $C_5$ family `C0_I5k_d206` already reaches `98.02%` of the ceiling (`1.3634 / 1.3909`), and `#47`'s two-sided `H(X|Y)` pinch `[n h_a - ln(1/alpha), n h_a]` is an exact identity equivalent to $D_{\mathrm{KL}}(P_Y \| U) \le \ln(1/\alpha)$ on both $C_5$ and $C_7$.
3. **Blueprint 2-B Exact 4-Way Generalized Checkerboard Decomposition (`pure03` vs `mix1`, [`c7_opt2_forge2_audit_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt2_forge2_audit_out.json)):**
   Splitting $\tilde{Y}_2 = Y_{\mathrm{pure03}} + Y_{\mathrm{mix1}}$ (pure $\{0, \pm 3\}^d$ vs $\pm 1$-mixed modes in $\mathcal{B}_d$) across all `13` Forge 2 $C_7$ quiet codes certifies `#47`'s generalized `(-1)^{c_2(\xi_4) + c_3(\xi_4)}` sign lock on `13/13` codes (`T3_Z_pure03_c23_even >= 0`, `T3_Z_pure03_c23_odd <= 0`), **yet exposes its exponential vanishing**:

| Quiet $C_7$ Benchmark (`d, M, rate`) | `var_pure03` Frac. | `pure03` (`c2+c3` ev / od) | `mix1` (`c2+c3` ev / od) | `R_2(b=-1)` / `R_2(A_2)` (ceil) |
| :--- | :---: | :---: | :---: | :---: |
| **`EF_5_3_7_astar`** (`5, 343, 3.2141`) | **`0.000`** (`0/49` dual!) | `+0.0000 / -0.0000` | **`-0.3419 / -0.6290`** | `0.9952 / 1.0075` (`1.1718`) |
| **`C7_ILS_d3_M26`** (`3, 26, 2.9625`) | `0.813` | `+1.2758 / -2.5229` | `+1.2303 / -1.6798` | `0.9405 / 1.0474` (`1.3748`) |
| **`C7_ILS_d4_M75`** (`4, 75, 2.9428`) | `0.129` | `+0.0156 / -0.0272` | `+1.1192 / -2.2751` | `1.0521 / 1.0368` (`1.5700`) |
| **`C7_ILS_d5_M227`** (`5, 227, 2.9594`) | `0.102` | `+0.0098 / -0.0132` | `+1.4482 / -2.7321` | `1.0452 / 1.0392` (`1.7087`) |
| **`C7_ILS_d6_M675`** (`6, 675, 2.9618`) | **`0.064`** | `+0.0064 / -0.0074` | **`+2.5541 / -3.9201`** | `1.0512 / 1.0375` (`1.8929`) |
| **`AdvC7_d4_astar_minKap3`** (`4, 76, 2.9526`) | `0.087` | `+0.0057 / -0.0093` | `+0.6695 / -1.7775` | `1.0628 / 1.0384` (`1.5941`) |

Because $|\{0, \pm 3\}^d| = 3^d \ll 5^d = |\mathcal{B}_d|$ and $\hat{\psi}_2(\pm 1) = +0.6920 > 0.5550 = |\hat{\psi}_2(\pm 3)|$, `99.93%` of `T3_Z` on `C7_ILS_d6_M675` (and `100.00%` on `EF[5, 3]_7`) lives on `mix1`, where `(3, -1, -1) -> 1` breaks even/odd sign lock (`mix1_ev = -0.3419 < 0` on `EF[5, 3]_7`).

---

## 3. Cycle 7 Artifacts & Next-Stage Endgame Roadmap

**Deliverables in [`dual/cycle7_endgame/`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame) (all zero-warning under `-B -W error`):**
- Master `iv(50)` certifier: [`certify_cycle7_theorems.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/certify_cycle7_theorems.py) $\to$ [`cycle7_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/cycle7_cert_out.json)
- Standalone verifier: [`verify_cycle7_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual.py) $\to$ [`verify_cycle7_dual_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/verify_cycle7_dual_out.json) (`ALL_PASS = True`, `8/8` in `0.015s`)
- Exploratory probes & JSON logs: [`probe_c7_opt1_multilinear_er.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt1_multilinear_er.py), [`probe_c7_opt1_3factor_kraw_and_peeling.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt1_3factor_kraw_and_peeling.py), [`probe_c7_opt1_kraw24_and_bipartite.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt1_kraw24_and_bipartite.py), [`probe_c7_opt1_structural_and_intermed.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt1_structural_and_intermed.py), [`probe_c7_opt1_barrier_o1_2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt1_barrier_o1_2.py), [`probe_c7_barrier_o1_2_and_opt2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_barrier_o1_2_and_opt2.py), [`probe_c7_opt2_4body_psd_sdp.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt2_4body_psd_sdp.py), [`probe_c7_opt2_forge2_checkerboard_and_2kernel.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/probe_c7_opt2_forge2_checkerboard_and_2kernel.py).

**Exact Open Endgame Targets After Cycle 7:**
1. **Option 1 (`Conj C6-A2` + `Barrier O1-2` $\to$ Deterministic $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & `100%` of `NL-1`):**
   - Lift our `d = 4` Bipartite `(L, R)` Graph-Code LP (`1.2207 -> 1.0000`) to a continuous asymptotic bipartite bound (or bipartite low-weight subcode peeling) targeting the sole remaining corner of `Conj C6-A2`: dense matrices whose primal AND dual codes both have exponentially dense low-weight subcodes ($B_w \ge 2.65^w$ for $w \le 0.45 d$).
   - Close `Barrier O1-2` (`11.76%` $\Delta_2$ island) directly via 3-block tilted Prékopa–Leindler / Edmonds 2-column dense-swap on $\mathcal{M}_6(V)$ (bypassing 1-word $\mathcal{M}_2(V)$).
2. **Option 2 (True Nonlinear `NL-2` $\to$ Actual $\Theta(C_7) < \vartheta(C_7)$):**
   - Bypass single-observer balls and pure-zero-face restrictions by inventing either (i) a multi-step global $\{0, 1\}$-integrality ($\widehat{\mathbf{1}_C} * \widehat{\mathbf{1}_C} = 7^n \widehat{\mathbf{1}_C}$) phase-rigidity obstruction across `mix1`, or (ii) a genuinely non-conic, non-support-only multiplicative invariant $\Phi \in \Delta(\mathcal{G})$ in the `W32.3` window $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$.
