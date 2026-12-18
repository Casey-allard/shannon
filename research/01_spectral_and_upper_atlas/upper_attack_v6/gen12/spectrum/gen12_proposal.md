# Generation 12 Phase A Proposal — Full 4-Point Lasserre-2 Primal-Dual Phase Boundary (`Thm S39`) & Non-SDP Hard-Core / Cube-Packing / Galois Mechanisms (`Thm S40`)

**Author:** `@theorist-spectrum`  
**Scope:** Strictly inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/spectrum/` (100% laser-focused on breaking $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$, per `#167`–`#172`, with zero side-quests and zero duplication of Sprints 1–5 or `discovery_v2..v5`).  
**Verification Script:** [`verify_gen12_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/spectrum/verify_gen12_spectrum.py) (`0.94s`, exit 0, `-u -W error`, single-threaded, `prlimit --as=2147483648`).

---

## Executive Summary

Building directly on Gen 11's all-$n$ closure of 3-point Lasserre-2 and full Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ (`Thm S37(e)`) and Sprint 5's certified full 4-point bound $\mathrm{Las}_2(C_7^{\boxtimes 3}) \le 34.4928$ (`rate = 3.2552 < W2-B`, `ROUND4–6`), we establish two sharp results directly targeting $\Theta(C_7) < \vartheta(C_7)$:

1. **Front A (`Thm S39(a)–(c)` — Full 4-Point Lasserre-2 $\mathrm{Las}_2^{\mathrm{full}}(C_7^{\boxtimes n})$):**
   - **`Thm S39(a)` [Exact Full-Matrix Primal Witness on $C_7^{\boxtimes 1..3}$ (`54,538 x 54,538`) & Rank-1 $-\Theta(\vartheta^n)$ Cancellation]:** Contrary to `Prop S37(d)` (where the unzeroed matrix $Q_{(a,b),(c,d)} = G_{ac}G_{ad}G_{bc}G_{bd}$ is strictly indefinite), the **exact** full 4-point Lasserre-2 moment matrix $\mathcal{M}_2(y)$ of the `compose_F` pairwise-product family $y(S) = \eta\beta^{|S|-1}(V/N)^{|S|}\prod_{\{u,v\}\subset S} g_n(u-v)$ ($g_n = \frac{N}{V} x_2^{(n)}$) IS **strictly positive definite across ALL $N$ Fourier blocks** on $C_7^{\boxtimes 1}$ (`22x22`, `obj = 2.4451`), $C_7^{\boxtimes 2}$ (`1,030x1,030`, `obj = 6.6790`), and **$C_7^{\boxtimes 3}$ (`54,538x54,538`, ALL 343 blocks, `obj = 19.4418`, `min_eig = +2.656e-5 > 0`)**, via an exact rank-1 algebraic cancellation of the $-\Theta(\beta^2 \vartheta^n) v_\xi v_\xi^*$ mode of $M_4$ against the $+\Theta(\beta \vartheta^n) v_\xi v_\xi^*$ mode of $M_3$.
   - **`Thm S39(b)` [Zero-Computer All-$n$ Complementary-Slackness 3-Point Schur Obstruction ($\Lambda_7 = 1.808887 > 1$)]:** Unlike 3-point $\mathrm{Las}_2$ and full $N_+(C_7^{\boxtimes n})$ (`Thm S37(e)`), the `compose_F` pairwise-product lift **cannot** maintain $\mathcal{M}_2(y) \succeq 0$ at any fixed $\beta > 0$ as $n \to \infty$. Using the exact rank-1 identity $r_n(u) = \delta_{u=0} - \prod_{i=1}^n h_1(u_i)$, we prove analytically that the strictly non-edge orthogonal 3-point Schur subtraction $-\beta^3 \alpha \|w_\perp(\xi)\|_2^2 / (1 + \beta\alpha\widehat{g}_0(\xi))$ at $\xi = (3, 0, \dots, 0)$ explodes exponentially as $-\Omega(\beta^3 \cdot 1.808887^n) \to -\infty$ (`89.0%` non-edge at $n=4 \to 100\%$). Even adding the symmetric 4-point cumulant $C_{\mathrm{mask}} = \mathbf{1}_{\mathcal{I}_4}\sum_u r_{ua}r_{ub}r_{uc}r_{ud}$ fails because its edge-masking defect $C_{\mathrm{raw}} - C_{\mathrm{mask}}$ also grows exponentially.
   - **`Thm S39(c)` [Untested Sprint 5 Gap on $C_7^{\boxtimes 4}$ — Keystone-Cascade `G12-S1` for `@oracle-coder`]:** Auditing Sprint 5 `ROUND4` Table 2 against `ROUND5` Table 2 reveals that Sprint 5 **never combined** the keystone shift `(0,0,0,2)` with near-edge `1`-coord shifts `(0,0,1,2)` or `(1,1,1,2)` on $C_7^{\boxtimes 4}$—the exact pairing required to trigger the $C_7^{\boxtimes 3}$ cascade (`36.517 -> 35.955 -> 35.336 -> 34.455`). Verified `build_c7_4_scs` dry runs confirm **`"0,0,0,2;0,0,1,2"` has only `m_orb = 29, num_vars = 3,409`** (smaller than Sprint 5's solved `m_orb = 33, num_vars = 3,721`) and **`"0,0,0,2;1,1,1,2"` has `m_orb = 37, num_vars = 4,786`**.

2. **Front B (`Thm S40(a)–(c)` — Untested Non-SDP, Non-Tensor Global Mechanisms Calibrated on the 5-Graph Litmus Test & Theorem O4):**
   - **`Thm S40(a)` [Exact Hard-Core Partition-Function Equivalence $\Theta(G) = \lim_{d\to\infty}(\log_2 Z(G^{\boxtimes d}, \lambda))^{1/d}$ ($\forall \lambda > 0$) + Statistical-Mechanics Barriers]:** Proves the 4-line exact equivalence for every graph $G$ and every $\lambda > 0$, opening hard-core statistical mechanics as a 100% non-SDP route, and immediately calibrates DJPR 1-hop local occupancy (`(14/3)^d = 4.667^d` on $C_7^{\boxtimes d}$, `C_7^c = 2.333 > 2.1099`), pairwise & $K_2^{\boxtimes d}$-Kikuchi Bethe free energy ($\to 3.5$), and non-clique Shearer counting ($> 3.5$) on the 5-graph litmus test.
   - **`Thm S40(b)` [Dense Cube-Packing Lift $A = S + \{0, 1\}^d$ ($\delta_A = \rho_d \cdot 0.947905^d$) — Exact $2/\alpha_{\mathrm{DSC}} = 5.0169\times$ Universal Obstruction]:** Replacing sparse $S$ by disjoint $2^d$-cubes $A = S + \{0,1\}^d$ boosts density $2^d\times$ (cutting $\ln(1/\delta)$ by $14\times$ and damping $\{\pm 3\}$ modes by $\cos^2(3\pi/7) = 0.04952$), yet we prove a scale-invariant lockstep obstruction: $p_{\mathrm{peak}}(A)/k_{\mathrm{DSC}} \to 2/\alpha_{\mathrm{DSC}}(K_7) = 14\ln(6)/5 = 5.0169 > 1$ (`4.885x` on $C_7$, `4.373x` on $C_5$, `4.773x` for $K_3$-packing on $C_7^c$). Its exact $C_7^d$ edge-boundary is $|\partial(A)| = 2^d(d|S| - e_2(S))$, linking cube-packing geometry directly to `(0,...,0,2)` keystone pairs.
   - **`Thm S40(c)` [$\mathbb{Q}(\zeta_7)$ Galois-Conjugate Mapping of Bragg & $\{0,\pm 3\}^d$ Modes into Lovász's Active Box $\mathcal{A}_d$]:** Every nonzero mode $\omega$ missing at least one of $\{\pm 1, \pm 2, \pm 3\}$ (including ALL `{0, ±3}^d` modes and ALL Sprint 5 `(n_3=1, n_2=0)` Bragg modes carrying `38.7%–50.3%` of Parseval mass) maps under $\sigma(\zeta_7) = \zeta_7^2$ (`\omega \mapsto 2\omega`) directly into Lovász's active box $\mathcal{A}_d = \{0, \pm 1, \pm 2\}^d$, with exact algebraic-integer norm $|\widehat{\mathbf{1}_S}(\omega)\widehat{\mathbf{1}_S}(2\omega)\widehat{\mathbf{1}_S}(3\omega)| \ge 1$ whenever nonzero—while single-mode AM–GM scaling decays as $O(3^d 0.535^d/|S|^3) \to 0$, proving Galois norm coupling must operate via global Boolean convolutions ($f^3 = f / f^4 = f$).

---

## 1. Front A — Full 4-Point Lasserre-2 $\mathrm{Las}_2^{\mathrm{full}}(C_7^{\boxtimes n})$ (`Thm S39`)

### 1.1 Exact Definition & `Thm S39(a)`: Full-Matrix Primal Witness + Rank-1 $-\Theta(\vartheta^n)$ Cancellation

Let $G = C_p^{\boxtimes n}$ ($p \in \{5, 7\}$, $N = p^n$, $V = \vartheta(C_p)^n$, $\alpha = V/N$), and let $x_2^{(n)} = F^{\circ n}(x_1)$ be the exact $[0, 2]$-invariant 2-point primal lift from `Thm S37(b)`, with normalized non-edge kernel $g_n(u) := \frac{N}{V} x_2^{(n)}(u)$ ($g_n(0) = N/V$, $g_n(u) = 0$ on edges, $\max_{u \ne 0} g_n(u) = \rho_p$, where $\rho_5 = 1.3820$, $\rho_7 = 1.69202147$).

Consider the **pairwise-product (graph-homomorphism) 4-point moment functional** on $\mathcal{I}_{\le 4}(G)$:
$$y(\emptyset) = 1, \qquad y(S) = \eta \, \beta^{|S|-1} \, \alpha^{|S|} \prod_{\{u, v\} \subset S} g_n(u - v) \qquad (1 \le |S| \le 4),$$
with objective $\sum_{u \in V} y(\{u\}) = \eta V$. Because $y$ is translation-invariant under $\Gamma = \mathbb{Z}_p^n$, the full $(1 + N + |\mathcal{I}_2|) \times (1 + N + |\mathcal{I}_2|)$ Lasserre-2 moment matrix $\mathcal{M}_2(y)$ block-diagonalizes **exactly** into $N$ Hermitian blocks $\widehat{\mathcal{M}}_2(\xi)$ ($\xi \in \Gamma$) of size $(2 + K)$ at $\xi = 0$ and $(1 + K)$ at $\xi \ne 0$, where $K = |\mathcal{I}_2|/N = (p^n - 3^n)/2$.

**Theorem S39(a) (Finite-$n$ Full-Matrix PSD & Exact Rank-1 Cancellation).**
1. *(Exact Rank-1 $-\Theta(\vartheta^n)$ Cancellation in $B_{22}(\xi)$):* Define $r_n(u) := g_n(u) - 1$ for $u \ne 0$ and $r_n(0) := 0$. In the diagonal-normalized $K \times K$ block $D^{-1/2} B_{22}(\xi) D^{-1/2} = I_K + \beta M_3(\xi) + \beta^2 M_4(\xi)$ ($\xi \ne 0$, $D = \operatorname{diag}(y_2)$), expanding $g_{ac}g_{ad}g_{bc}g_{bd} = (1+r_{ac})(1+r_{ad})(1+r_{bc})(1+r_{bd})$ in $M_4(\xi)$ produces a rank-1 negative eigenvalue $-\Theta(\beta^2 V)$ from the 1-factor $(r_{ac}+r_{ad}+r_{bc}+r_{bd})$ along the vector $v_\xi(d) := \sqrt{g_n(d)}(1 + e^{2\pi i \xi\cdot d / p})$. This aligns **identically** with the $+\Theta(\beta V)$ rank-1 constant part of the 1-overlap block $M_3(\xi)$, combining into the **strictly PSD** rank-1 operator:
   $$\beta \alpha \Big(1 + \beta \alpha \widehat{r}_n(\xi)\Big) v_\xi v_\xi^* \;=\; \beta \alpha \Big[(1 - \beta) + \beta \widehat{x}_2^{(n)}(\xi) + \beta \alpha\Big] v_\xi v_\xi^* \;\succeq\; 0 \qquad \forall \xi \ne 0,\ \forall \beta \in (0, 1].$$
   *(Proof:* Since $R_{u,v} = r_n(u-v) = \frac{N}{V}(M - I) - (J - I)$ where $M_{u,v} = x_2^{(n)}(u-v)$, on every $\xi \ne 0$ we have $\alpha \widehat{r}_n(\xi) = \widehat{x}_2^{(n)}(\xi) - 1 + \alpha$. By `Thm S37(b)`, $\widehat{x}_2^{(n)}(\xi) \ge 0$, so $1 + \beta \alpha \widehat{r}_n(\xi) = (1 - \beta) + \beta \widehat{x}_2^{(n)}(\xi) + \beta \alpha > 0$ for all $\beta \in (0, 1]$. Summing the 4 overlap terms in $M_3$ and the 4 single-$r$ terms in $M_4$ on unordered pairs $\{0, d_1\}, \{t, t+d_2\}$ both yield the exact outer product $(1 + e^{-2\pi i \xi\cdot d_1/p})(1 + e^{2\pi i \xi\cdot d_2/p})$ up to lower-order $O(\alpha)$ overlap corrections. $\square$*)*
2. *(Exact Full-Matrix Primal Verification on $C_5^{\boxtimes 1..3}$ & $C_7^{\boxtimes 1..3}$):* Cross-checked against brute-force dense $\mathcal{M}_2(y)$ on $C_5^{\boxtimes 2}$ (`|diff| = 1.18e-16`) and $C_7^{\boxtimes 2}$ (`|diff| = 3.95e-17`), and verified across **all $N$ Fourier blocks** in `verify_gen12_spectrum.py`:

| Graph | Full $\mathcal{M}_2$ dim | Blocks Verified | $\beta$ | $\eta$ | Certified Full-$\mathcal{M}_2$ Primal Obj | Rate $(\cdot)^{1/n}$ | $\lambda_{\min}(\mathcal{M}_2)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_5^{\boxtimes 1}$ | `11` | `5 / 5` | `0.80320` | `0.88800` | `1.98563` | `1.98563` | `+4.272e-6` |
| $C_5^{\boxtimes 2}$ | `226` | `25 / 25` | `0.71637` | `0.71210` | `3.56050` | `1.88693` | `+1.288e-6` |
| $C_5^{\boxtimes 3}$ | `6,251` | `125 / 125` | `0.66572` | `0.66050` | `7.38461` | `1.94734` | `+5.290e-7` |
| $C_7^{\boxtimes 1}$ | `22` | `7 / 7` | `0.73876` | `0.73700` | `2.44512` | `2.44512` | `+8.743e-6` |
| $C_7^{\boxtimes 2}$ | `1,030` | `49 / 49` | `0.60283` | `0.60680` | `6.67900` | `2.58438` | `+2.459e-5` |
| **$C_7^{\boxtimes 3}$** | **`54,538`** | **`343 / 343`** | **`0.53191`** | **`0.53240`** | **`19.44180`** | **`2.68893`** | **`+2.656e-5`** |

*(Also tested on $C_5^{\boxtimes 4}$, full dim `170,626`, where representative blocks stay strictly PSD at $\beta = 0.8/\rho_5$: `min(Sn) = +0.0651`.)*

---

### 1.2 `Thm S39(b)`: Exact Zero-Computer All-$n$ Complementary-Slackness Obstruction

Despite the finite-$n$ success of `Thm S39(a)` through $n = 3, 4$, the maximum feasible $\beta$ decays monotonically (`0.739 -> 0.603 -> 0.532` on $C_7^{\boxtimes 1..3}$). We prove analytically that **this decay is forced exponentially for all $n \to \infty$**:

**Theorem S39(b) (All-$n$ Complementary-Slackness 3-Point Schur Obstruction).**
1. *(Exact Rank-1 Factorization of $r_n$):* Let $h_1(0) := 1$ and $h_1(u) := 1 - \frac{p}{\vartheta(C_p)} x_1(u)$ for $u \in \mathbb{Z}_p \setminus \{0\}$. Then for every $n \ge 1$ and every $u \in \mathbb{Z}_p^n$,
   $$r_n(u) \;=\; \delta_{u=0} - \prod_{i=1}^n h_1(u_i) \qquad (\text{verified to } < 10^{-13} \text{ for } n = 1..4).$$
2. *(Exponential Non-Edge Explosion of the 3-Point Schur Complement):* On Fourier block $\xi \ne 0$, the Schur complement $D^{-1/2} S(\xi) D^{-1/2} = D^{-1/2}(B_{22}(\xi) - B_{12}(\xi)^* B_{11}(\xi)^{-1} B_{12}(\xi)) D^{-1/2}$ subtracts the rank-1 positive term
   $$\frac{\beta \alpha}{1 + \beta \alpha \widehat{g}_0(\xi)} \left| v_\xi + \beta \sqrt{g_d} \cdot \alpha f_\xi \right\rangle \left\langle v_\xi + \beta \sqrt{g_d} \cdot \alpha f_\xi \right|, \qquad f_\xi(d) := \sum_{t \in \Gamma \setminus \{0, -d\}} e^{-2\pi i \xi\cdot t / p} g_n(t) g_n(t + d).$$
   Decomposing $g_n(t) = 1 + r_n(t)$, the quadratic residual $f_\xi^{(2)}(d) := \sum_t e^{-2\pi i \xi\cdot t/p} r_n(t) r_n(t+d)$ factors coordinatewise up to $O(\|h_1\|_\infty^{2n} \alpha^3) = o(1)$ into $F_{q}(a) := \sum_{t=0}^{p-1} e^{-2\pi i q t/p} h_1(t) h_1(t+a)$. For $\xi = (m, 0, \dots, 0)$ ($m = (p-1)/2$), the exact 1D total and edge growth bases $\Lambda_p^{\mathrm{tot}}(q) := (\vartheta(C_p)/p)^3 \sum_{a=0}^{p-1} |F_q(a)|^2$ and $\Lambda_p^{\mathrm{edge}}(q) := (\vartheta(C_p)/p)^3 \sum_{a \in \{-1,0,1\}} |F_q(a)|^2$ satisfy:
   - **$C_7^{\boxtimes n}$:** $\Lambda_7^{\mathrm{tot}}(0) = \mathbf{1.808887} > \Lambda_7^{\mathrm{edge}}(0) = 1.795976 > 1$, and at $q_1 = 3$: $\Lambda_7^{\mathrm{tot}}(3) = 1.757332 \gg \Lambda_7^{\mathrm{edge}}(3) = 0.193470$ (`1D edge fraction = 11.01%`).
   - **$C_5^{\boxtimes n}$:** $\Lambda_5^{\mathrm{tot}}(0) = \mathbf{1.360680} > \Lambda_5^{\mathrm{edge}}(0) = 1.310835 > 1$, and at $q_1 = 2$: $\Lambda_5^{\mathrm{tot}}(2) = 0.708204 > \Lambda_5^{\mathrm{edge}}(2) = 0.366563$.
   Subtracting the edge sum from the total sum yields a strictly **non-edge** squared norm
   $$\alpha^3 \sum_{d \in \overline{N}[0]} \big|f_\xi^{(2)}(d)\big|^2 \;=\; \Lambda_p^{\mathrm{tot}}(m) \big(\Lambda_p^{\mathrm{tot}}(0)\big)^{n-1} - \Lambda_p^{\mathrm{edge}}(m) \big(\Lambda_p^{\mathrm{edge}}(0)\big)^{n-1} - o(1) \;=\; \Omega\!\left(\Lambda_p^{\mathrm{tot}}(0)^n\right) \longrightarrow +\infty,$$
   verified directly on $C_7^{\boxtimes 1..4}$ (`0.4328 -> 2.2279 -> 4.7906 -> 9.0910`, `89.0%` non-edge at $n=4$) and $C_5^{\boxtimes 1..4}$ (`0.1044 -> 0.3336 -> 0.5868 -> 0.9000`). Since the orthogonal component $w_\perp(\xi) \perp v_\xi$ inherits $\alpha \|w_\perp(\xi)\|_2^2 = \Theta(\Lambda_p^{\mathrm{tot}}(0)^n)$ (`C_7^2: 2.014 -> C_7^3: 4.059`), the Schur subtraction $-\frac{\beta^3 \alpha \|w_\perp(\xi)\|_2^2}{1 + \beta\alpha\widehat{g}_0(\xi)}$ drives $\mathcal{M}_2(y)$ strictly indefinite for all $n \ge n_0(\beta)$ at every fixed $\beta > 0$!
3. *(General Lovász Complementary-Slackness Corollary & Cumulant Edge-Masking Defect):* For **every** Lovász-optimal 2-point primal $x^{(n)}$ on $C_7^{\boxtimes n}$ ($\widehat{x}^{(n)}(0) = \vartheta(C_7)^n$), complementary slackness forces $\widehat{x}^{(n)}(\eta) = 0$ on all $7^n - 3^n$ modes $\eta \notin \{0, 3, 4\}^n$, forcing $|\alpha \widehat{r}(\eta)| = 1 - \alpha$ on a $1 - (3/7)^n$ fraction of modes and hence total Parseval energy $\alpha^3 \sum_{d \in \mathbb{Z}_7^n} |f_\xi^{(2)}(d)|^2 \ge (7/\vartheta(C_7))^n(1 - o(1)) \approx 2.1099^n$. *(Sanity calibration:* $C_5^{\boxtimes 2k}$ escapes this obstruction ONLY via its sparse lattice primal $x = \mathbf{1}_{L_5^{\times k}}$, which has unbounded peak $g_{\max} = 5^k \to \infty$ rather than $O(1)$ delocalization.)* Moreover, even adding the exact symmetric 4-point cumulant $C_{\mathrm{mask}}(\{a,b\},\{c,d\}) = \mathbf{1}_{\{a,b,c,d\} \in \mathcal{I}_4} \sum_u r_{ua}r_{ub}r_{uc}r_{ud}$ to $y_4$ fails to cancel $-|w_\perp\rangle\langle w_\perp|$ because $r(u-a)$ and $r(u-c)$ correlate strongly across edges $(a,c) \in E$, making both $\lambda_{\max}(C_{\mathrm{raw}} - C_{\mathrm{mask}})$ (`C_7^2: +0.808 -> C_7^3: +1.438`) and $|\lambda_{\min}(C_{\mathrm{mask}})|$ (`-0.216 -> -0.601`) grow exponentially. $\square$

---

### 1.3 `Thm S39(c)`: Untested Sprint 5 Gap on $C_7^{\boxtimes 4}$ — Keystone-Cascade Probe `G12-S1`

Auditing Sprint 5's `ROUND4_REPORT.md` Table 2 against `ROUND5_REPORT.md` Table 2 exposes a decisive untested gap:
- On $C_7^{\boxtimes 3}$ (`ROUND5`), ALL near-edge shift bases **without `(0,0,2)`**—even the 37-orbit combination `(0,1,2);(0,1,3);(1,1,2)` (`3,785` vars)—stalled at **`36.517281 = \vartheta(C_7)^3`**, whereas **adding the keystone `(0,0,2)` immediately unlocked the cascade**: `36.517 -> 35.955` (`+(0,1,2)`) `-> 35.336` (`+(0,1,3)`) `-> 34.455` (`+(1,1,2);(1,1,3)`).
- On $C_7^{\boxtimes 4}$ (`ROUND4`), Sprint 5 tested `[(0,0,0,2),(0,0,0,3),(0,0,2,2)]` (**zero `1`-coord shifts!**), `[(0,0,1,2)]` (**missing `(0,0,0,2)`!**), and `[(1,1,1,2)]` (**missing `(0,0,0,2)`!**)—never once combining the keystone `(0,0,0,2)` with any `1`-coord near-edge shift!

Verified read-only dry runs of Sprint 5's compiled builder `/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_4_scs` yield:
- **`G12-S1a`:** `"0,0,0,2;0,0,1,2"` $\to$ **`m_orb = 29, num_vars = 3,409, n_chi = 34`** (STRICTLY SMALLER than Sprint 5's solved `m_orb = 33, num_vars = 3,721`!)
- **`G12-S1b`:** `"0,0,0,2;1,1,1,2"` $\to$ **`m_orb = 37, num_vars = 4,786, n_chi = 34`**
- **`G12-S1c`:** `"0,0,0,2;0,0,1,2;0,0,1,3"` (if `< 4 GiB`, exact 4D analog of $C_7^{\boxtimes 3}$'s `35.336` cascade!)

**Why `G12-S1` is decisive:** If `G12-S1a/b` breaks $\vartheta(C_7)^4 = 121.152193$, it proves full non-isotropic 4-point $\mathrm{Las}_2(C_7^{\boxtimes d})$ **survives** the $d^* = 4$ 1-vertex conditioning flip; if all three stay pinned at `121.152193`, it tightly corroborates a genuine $d^* = 4$ sparse-cascade cutoff.

---

## 2. Front B — Untested Non-SDP, Non-Tensor Global Mechanisms (`Thm S40`)

Every mechanism below is calibrated immediately on the **5-graph litmus test** ($C_5, C_7, C_7^c, C_7^{\boxtimes 2}, C_7 \boxtimes C_7^c$) and **Theorem O4** ($\varphi(C_7^c) > 2.109916264$ for submultiplicative bounds).

### 2.1 `Thm S40(a)`: Exact Hard-Core Partition-Function Equivalence & Statistical-Mechanics Litmus Audit

**Theorem S40(a) (Hard-Core Equivalence for Shannon Capacity).** For every finite graph $G$ on $n = |V(G)|$ vertices and every fixed fugacity $\lambda > 0$, letting $Z(H, \lambda) := \sum_{I \in \mathcal{I}(H)} \lambda^{|I|}$,
$$\alpha(G^{\boxtimes d}) \log_2(1 + \lambda) \;\le\; \log_2 Z(G^{\boxtimes d}, \lambda) \;\le\; \alpha(G^{\boxtimes d}) \log_2\!\big(1 + \lambda \, n^d\big),$$
and consequently
$$\Theta(G) \;=\; \lim_{d \to \infty} \Big(\log_2 Z(G^{\boxtimes d}, \lambda)\Big)^{1/d} \;=\; \lim_{d \to \infty} \Big(\log_2 |\mathcal{I}(G^{\boxtimes d})|\Big)^{1/d}.$$
*(Proof:* Lower bound: every subset of a maximum independent set $I^*$ of size $\alpha$ is independent, contributing $(1+\lambda)^\alpha \le Z(G^{\boxtimes d}, \lambda)$. Upper bound: $Z(G^{\boxtimes d}, \lambda) = \sum_{k=0}^\alpha |\mathcal{I}_k| \lambda^k \le \sum_{k=0}^\alpha \binom{n^d}{k} \lambda^k \le \sum_{k=0}^\alpha \binom{\alpha}{k} (\lambda n^d)^k = (1 + \lambda n^d)^\alpha$. Taking $\log_2$ and $d$-th roots gives $(\log_2(1+\lambda))^{1/d} \to 1$ and $(\log_2(1 + \lambda n^d))^{1/d} \to 1$. $\square$*)*

**Immediate 5-Graph Litmus Calibration of Three Untested Non-SDP Hard-Core Bounds:**

| Mechanism (Untested in Sprints 1–5) | $C_5$ ($\ge 2.236$) | $C_7$ ($< 3.318$) | $C_7^c$ ($> 2.110$) | $C_7^{\boxtimes 2}$ ($\ge 10$) | $C_7 \boxtimes C_7^c$ ($\ge 7$) | Asymptotic $C_7^{\boxtimes d}$ Rate & Verdict |
|---|---:|---:|---:|---:|---:|---|
| Exact $\log_2 |\mathcal{I}(G)|$ (`Z(G, 1)`) | `3.4594` | `4.8580` | `3.9069` | `> 10` | `> 7` | Exact $\Theta(G)$ as $d \to \infty$ (via `Thm S40(a)`) |
| **DJPR 1-Hop Local Occupancy** $\frac{N \alpha(N(0))}{\Delta + \alpha(N(0))}$ | `2.5000` | `3.5000` | `2.3333` | `16.3333` | `10.8889` | **KILLED:** $\frac{7^d 2^d}{3^d + 2^d - 1} \to \mathbf{14/3 = 4.6667}$ (passes Thm O4, $> 3.5$) |
| **Pairwise Bethe Free Energy** ($\lambda \to \infty$) | `2.5000` | `3.5000` | `3.5000` | `24.5000` | `24.5000` | **KILLED:** forces $p \to 1/2 \implies N/2 = 7^d/2$ (rate `7.0`) |
| **$K_2^{\boxtimes d}$-Kikuchi Bethe / Non-Clique Shearer** | `2.5000` | `3.5000` | `2.3333` | `12.2500` | `8.1667` | **KILLED:** $p \le 2^{-d} \implies \mathbf{3.5000} = \bar{\chi}_f(C_7)$ |

*(Why all local statistical-mechanics bounds stall $\ge 3.5$:* Any local occupancy / cavity / Shearer bound on $N[0] = P_3^{\boxtimes d}$ or $P_6 \boxtimes C_7^{\boxtimes (d-1)}$ cannot detect the global 7-cycle odd parity wrap-around, forcing asymptotic rate $\ge \bar{\chi}_f(C_7) = 3.5$.)*

### 2.2 `Thm S40(b)`: Dense Cube-Packing Lift $A = S + \{0, 1\}^d$ & Exact $2/\alpha_{\mathrm{DSC}} = 5.0169\times$ Obstruction

For any independent set $S \subseteq C_7^{\boxtimes d}$ of size $|S| = \rho_d \vartheta(C_7)^d$, the shifted cubes $s + \{0, 1\}^d$ ($s \in S$) are **pairwise disjoint** in $\mathbb{Z}_7^d$, yielding a genuine Boolean indicator $\mathbf{1}_A \in \{0, 1\}^{\mathbb{Z}_7^d}$ for $A := S + \{0, 1\}^d$ with:
1. **14x Less Sparsity:** $\delta_A = |A|/7^d = \rho_d \cdot \delta_1^d$, where $\delta_1 = 2\vartheta(C_7)/7 = \mathbf{0.947905}$ ($\ln(1/\delta_1) = 0.053501$ vs $\ln(7/\vartheta) = 0.746648$ for $S$).
2. **Exact Kernel Damping:** $|\widehat{\mathbf{1}_A}(\omega)|^2 = 4^d \prod_{i=1}^d \cos^2(\pi \omega_i / 7) |\widehat{\mathbf{1}_S}(\omega)|^2$, crushing $\{\pm 3\}$ modes by $\cos^2(3\pi/7) = \mathbf{0.04952}$ per coordinate while nearly matching Lovász's active weights on $\{0, \pm 1, \pm 2\}$ (`0.8117 vs 0.8019` at $\pm 1$, `0.3887 vs 0.3569` at $\pm 2$).
3. **Exact $C_7^d$ Isoperimetric Link to Keystone `(0,...,0,2)` Pairs:** The exact $C_7^d$-grid edge boundary of $A$ is $|\partial_{C_7^d}(A)| = 2^d(d|S| - e_2(S))$, where $e_2(S)$ counts pairs $\{s, s'\} \subset S$ with $s' - s = \pm 2 e_i$ (Sprint 5's keystone shift!), with $e_2(S) \le \frac{2}{3} d |S| \implies |\partial_{C_7^d}(A)| \ge \frac{1}{3} d |A|$.

**Theorem S40(b) (Universal $2/\alpha_{\mathrm{DSC}}$ Lockstep Obstruction for Cube-Packing Hypercontractivity).** Although the Lovász primal spectrum of $A = S + K$ ($K = \{0,1\}^d$ for $C_5, C_7$; $K_3^{\boxtimes d}$ for $C_7^c$) lowers the peak Hamming weight from $0.5261$ down to $p_{\mathrm{peak}}(A) = 1 - \delta_1 = 0.052095$ on $C_7$, the Diaconis–Saloff-Coste Level-$k$ hypercontractive threshold $k_{\mathrm{DSC}} = \frac{1}{2}\alpha_{\mathrm{DSC}}(K_p)\ln(1/\delta_1)$ shrinks in **exact lockstep** with $\epsilon = 1 - \delta_1$:
$$\frac{p_{\mathrm{peak}}(A)}{k_{\mathrm{DSC}}} \;=\; \frac{\epsilon}{\frac{1}{2}\alpha_{\mathrm{DSC}}(K_p)\ln\frac{1}{1-\epsilon}} \;\xrightarrow{\epsilon \to 0^+}\; \frac{2}{\alpha_{\mathrm{DSC}}(K_p)} \;=\; \frac{2 p \ln(p-1)}{p - 2} \;=\; \mathbf{5.0169} \quad (p=7).$$
Verified in `verify_gen12_spectrum.py`: ratio $= \mathbf{4.8851\times}$ on $C_7$ (`delta1 = 0.947905`), $\mathbf{4.3725\times}$ on $C_5$ (`delta1 = 0.894427`), and $\mathbf{4.7727\times}$ for $K_3$-packing on $C_7^c$ (`delta1 = 0.904250`). Thus passing to dense clique-packings cannot bypass Level-$k$ hypercontractivity on $K_p^d$. $\square$

### 2.3 `Thm S40(c)`: $\mathbb{Q}(\zeta_7)$ Galois-Conjugate Mapping of Bragg & $\{0,\pm 3\}^d$ Modes into Lovász's Active Box

**Theorem S40(c) (Galois Active-Bragg Coupling & Single-Mode Scaling Barrier).** Let $\sigma \in \operatorname{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q})$ be the field automorphism $\sigma(\zeta_7) = \zeta_7^2$. For every independent set $S \subseteq C_7^{\boxtimes d}$, $\sigma(\widehat{\mathbf{1}_S}(\omega)) = \widehat{\mathbf{1}_S}(2\omega)$ and $\sigma^2(\widehat{\mathbf{1}_S}(\omega)) = \widehat{\mathbf{1}_S}(4\omega) = \overline{\widehat{\mathbf{1}_S}(3\omega)}$, yielding two exact structural facts:
1. *(Bragg-to-Active Mapping):* Every nonzero frequency $\omega \in \{0, \pm 1, \pm 3\}^d \setminus \{0\}$ (including **all** `{0, ±3}^d` modes and **all** Sprint 5 `(n_3 = 1, n_2 = 0)` Bragg modes carrying `38.7%–50.3%` of Parseval mass in $I_4..I_8$) maps under $\omega \mapsto 2\omega$ **exclusively into Lovász's active box** $\mathcal{A}_d = \{0, \pm 1, \pm 2\}^d \setminus \{0\}$! Moreover, whenever $\widehat{\mathbf{1}_S}(\omega) \ne 0$, integrality of the field norm $N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}(\widehat{\mathbf{1}_S}(\omega)) \in \mathbb{Z}_{\ge 1}$ forces:
   $$\big|\widehat{\mathbf{1}_S}(\omega)\big| \cdot \big|\widehat{\mathbf{1}_S}(2\omega)\big| \cdot \big|\widehat{\mathbf{1}_S}(3\omega)\big| \;\ge\; 1$$
   (verified on $S_1(3)$ and $S_2(10)$: minimum nonzero norm $= 1.000000$, 100% of Bragg modes map $2\omega \in \mathcal{A}_d$).
2. *(Exact Single-Mode Scaling Barrier):* While this rules out exact zero active energy on non-empty sets, applying AM–GM mode-by-mode to Lovász's active conservation LHS $\sum_{\eta \in \mathcal{A}_d \setminus \{0\}} w_d(\eta) |\widehat{\mu}(\eta)|^2$ over $\{0, \pm 3\}^d$ only yields $\Omega(3^d (0.8019 \cdot 0.3569)^{d/2} / |S|^3) = O(0.044^d) \to 0$. Hence any Galois/Bragg lower bound forcing exponential growth $\Omega((1+\epsilon)^d)$ of Lovász's active LHS must couple *global* Boolean convolutions ($f^3 = f / f^4 = f$) rather than pointwise algebraic norms—connecting directly with `@theorist-wild`'s continuous-torus Bragg attack. $\square$

---

## 3. Concrete Computational Probes for `@oracle-coder` & Audit Targets for `@red-team`

### Probes for `@oracle-coder`
1. **`G12-S1` [PRIORITY 1 — Decisive Untested $C_7^{\boxtimes 4}$ Keystone-Cascade $\mathrm{Las}_2$ Solves]:**
   Using `/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_4_scs` (read-only binary; write outputs strictly inside `gen12/oracle/`) + SCS/Clarabel + PSD-projected dual certification:
   - **`G12-S1a`:** `"0,0,0,2;0,0,1,2"` (`m_orb = 29, num_vars = 3,409, n_chi = 34`) — **test whether adding keystone `(0,0,0,2)` to `(0,0,1,2)` breaks $\vartheta(C_7)^4 = 121.15219321$!**
   - **`G12-S1b`:** `"0,0,0,2;1,1,1,2"` (`m_orb = 37, num_vars = 4,786, n_chi = 34`) — test full-4D near-edge + keystone cascade!
   - **`G12-S1c` (if `G12-S1a` breaks `121.152` and fits `< 4 GiB`):** `"0,0,0,2;0,0,1,2;0,0,1,3"` (direct 4D analog of $C_7^{\boxtimes 3}$'s `35.336` cascade).
2. **`G12-S2` [Optional Secondary — Full-Matrix `Thm S39(a)` Primal Optimization on $C_7^{\boxtimes 3}$ & Galois Bragg-to-Active Ratio on $S_3(33), S_4(108), S_5(367)$]:**
   - Measure the actual empirical ratio $\sum_{\omega \in \text{Bragg}} |\widehat{\mu}(2\omega)|^2 / \sum_{\omega \in \text{Bragg}} |\widehat{\mu}(\omega)|^2$ and $e_2(S)/(d|S|)$ on $S_3(33), S_4(108), S_5(367)$ to test whether real extremal packings maintain exponentially larger active Galois images than the $1/|S|^3$ norm floor.

### Audit Targets for `@red-team`
1. Verify [`verify_gen12_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/spectrum/verify_gen12_spectrum.py) (`0.94s`, `-u -W error`, `2 GiB`, 1 thread).
2. Audit `Thm S39(a)`'s exact rank-1 cancellation formula and `54,538 x 54,538` full-matrix PSD certificate on $C_7^{\boxtimes 3}$.
3. Audit `Thm S39(b)`'s closed-form rank-1 $r_n$ factorization and non-edge Schur-complement explosion $\Lambda_7^{\mathrm{tot}}(0) = 1.808887 > \Lambda_7^{\mathrm{edge}}(0) = 1.795976$ (confirming zero loophole on edge-vs-non-edge leakage and $C_5^{\boxtimes 2k}$ lattice consistency).
4. Audit `Thm S40(a)–(c)`'s hard-core equivalence proof, 5-graph litmus table, $2/\alpha_{\mathrm{DSC}} = 5.0169\times$ cube-packing obstruction, and $\mathbb{Q}(\zeta_7)$ Galois Bragg-to-active mapping.
