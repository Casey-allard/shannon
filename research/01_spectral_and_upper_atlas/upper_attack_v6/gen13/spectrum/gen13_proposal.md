# Generation 13 Phase A Proposal — All-$k$ Universal Hölder Barrier for Full 4-Point $\mathrm{Las}_2$ (`Thm S41`) & Exact $A_2$ Dirichlet Unit-Lattice Obstruction for $\mathbb{Q}(\zeta_7)$ Arithmetic Bounds (`Thm S42`)

**Author:** `@theorist-spectrum`  
**Scope:** Strictly inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/spectrum/` (100% laser-focused on $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$, per `#190`, with zero duplication of `PRIOR_BARRIERS_INDEX.md` §§1–17).  
**Verification Script:** [`verify_gen13_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/spectrum/verify_gen13_spectrum.py) (`0.28s`, exit 0, `-u -W error`, single-threaded, `prlimit --as=2147483648`).

---

## Executive Summary

Attacking both Gen 13 Spectrum fronts (`#190`), we establish two **zero-computer landmark Tier 2 barriers** plus a laser-targeted minimal weight-4 $C_7^{\boxtimes 4}$ SDP ladder (`G13-S1`) and diagonal-square convolution probe (`G13-S2`):

1. **Front A (`Thm S41(a)–(c)` — Full 4-Point $\mathrm{Las}_2(C_7^{\boxtimes n})$ Fate & Minimal Weight-4 Near-Edge $C_7^{\boxtimes 4}$):**
   - **`Thm S41(a)` [LANDMARK TIER 2 BARRIER — 4-Line Universal All-$k$ Hölder Impossibility Above $\tau_0(C_7) = 2.996420$]:** Generalizing `Thm S39(b)'` from $k = 1$ `compose_F` lifts to **ARBITRARY block size $k \ge 1$ and ARBITRARY feasible 2-point primals $x^{(k)}$** on $C_7^{\boxtimes k}$ at any rate $\tau = \widehat{x}^{(k)}(0)^{1/k}$ (even sub-optimal $\tau < \vartheta(C_7)$!), applying $L^4$–$L^{4/3}$ Hölder to Lovász's dual identity proves with zero computer assistance:
     $$\Lambda^{\mathrm{tot}}\!\big(x^{(k)}\big) \;=\; \frac{1}{\tau^k}\left[1 + \sum_{\eta \ne 0} \big(1 - \widehat{x}^{(k)}(\eta)\big)^4\right] \;\ge\; \left(\frac{7 \tau^3}{\vartheta(C_7)^4 \, C_{4/3}(C_7)}\right)^k \big(1 - \tau^{-k}\big)^4,$$
     where $C_{4/3}(C_7) := \left(\frac{1}{7}\sum_{j=0}^6 \widehat{Q}_1(j)^{4/3}\right)^3 = \mathbf{1.55444276}$. This yields the exact critical threshold $\tau_0(C_7) = \mathbf{2.996420} < \mathrm{W2\text{-}B} = 3.258838 < \vartheta(C_7)$ (base $\mathbf{1.357346^k} \to +\infty$ at $\tau = \vartheta(C_7)$; on $C_5$: $\tau_0(C_5) = \mathbf{2.052882} < \sqrt{5}$, base $\mathbf{1.292299^k}$), whereas $L^2$ Cauchy–Schwarz fails (`0.8080 < 1`). Exact SLSQP minimization over all $B_k$-invariant `[0, 2]`-bounded 2-point primals for $k = 1..4$ confirms the sharp phase transition near $\tau \approx 2.91$.
   - **`Thm S41(b)` [4-Line No-Additive-3-Point & Zero-Leakage Degree-4 Obstruction]:** Proves (i) no symmetric edge-vanishing 3-point moment $y_3$ on $C_7^{\boxtimes n}$ can eliminate $w_\perp(\xi)$ without forcing flat $g_n$ (impossible since $g_1(2) = 1.6920 \ne 0.7530 = g_1(3)$ and flat $y_3 = c\,\mathbf{1}_{\mathcal{I}_3}$ fails $M_1^{(0)} \succeq 0$ via $\lambda_{\min} = -1.6180$ on $C_7$, $-6.6546$ on $C_7^{\boxtimes 2}$); and (ii) prohibiting negative edge multipliers (`c_U >= 0` for $|U| \in \{2,3,4\}$) collapses identically to standard $\mathrm{Las}_2(G)$ (`C_5 = 2.0 < sqrt(5)`, `C_7 = 3.0`, `C_7^c = 2.0`), while forbidding $G \boxtimes H$ cross-term leakage reduces to homogeneous 4-tensor support rules already closed at $\ge 3.5$ by `Thm S38(c)`.
   - **`Thm S41(c)` [Minimal Weight-4 Near-Edge $C_7^{\boxtimes 4}$ Ladder — Priority Probe `G13-S1`]:** Verified `build_c7_4_scs DRY` dimensions targeting the exact weight-3/4 frequencies where `G12-S1a`'s top dual blocks live (`(0,1,1,2): 317.1`, `(1,1,1,2): 168.9`): **`G13-S1a` `"0,0,0,2;1,1,1,2"` (`m_orb=37, num_vars=4,786`)**, **`G13-S1b` `"0,0,0,2;1,1,1,3"` (`m_orb=37, num_vars=4,721`)**, and **`G13-S1c` `"0,0,0,2;0,0,0,3;1,1,1,2"` (`m_orb=41, num_vars=6,018`)** (vs `"0,1,1,2"` at `m_orb=49, num_vars=7,562` and `"0,0,0,2;0,1,1,2"` at `m_orb=53, num_vars=9,066`).

2. **Front B (`Thm S42(a)–(b)` — Exact $A_2$ Dirichlet Unit-Lattice Geometry & Arithmetic Unit-Obstruction Theorem):**
   - **`Thm S42(a)` [Exact $A_2$ Hexagonal Unit Lattice of $\mathbb{Z}[\zeta_7]^\times$ & $S_1 = \{0,2,4\}$ Realization]:** The 1D optimal independent set $S_1 = \{0,2,4\} \subset C_7$ realizes the fundamental cyclotomic unit $u_1 = 1 + 2\cos(2\pi/7) \in \mathbb{Z}[\zeta_7]^\times$ (`|\widehat{\mathbf{1}_{S_1}}(3)| = 2.2470`, `|(1)| = 0.5550`, `|(2)| = 0.8019`, exact norm `-1`). Under the logarithmic embedding into $H = \{x_1+x_2+x_3=0\}$, $\sigma(\zeta_7) = \zeta_7^2$ acts as an exact $120^\circ$ rotation, making $\Lambda(\mathbb{Z}[\zeta_7]^\times)$ a **perfect $60^\circ$ $A_2$ equilateral triangular lattice** with side length $L_7 = \mathbf{1.02513870}$, regulator $R_7 = L_7^2/2 = \mathbf{0.52545468}$, exact Euclidean covering radius $r_2 = L_7/\sqrt{3} = \mathbf{0.59186411}$, and exact analytical Voronoi $L_\infty$ covering bound $r_\infty \le \mathbf{0.46614984}$ ($e^{r_\infty} = \mathbf{1.593846}$)!
   - **`Thm S42(b)` [LANDMARK TIER 2 BARRIER — Exact Arithmetic Unit-Obstruction Theorem]:** Proves constructively that **no** upper bound relying only on (i) algebraic integrality $z_\omega \in \mathbb{Z}[\zeta_7]$ (including arbitrary Galois norm inequalities $|z_\omega z_{2\omega} z_{3\omega}| \ge 1$, Mahler measures, and orbit symmetric polynomials), (ii) Lovász active conservation, and (iii) Parseval can ever beat $\vartheta(C_7)$: explicit cyclotomic units $\eta_1^a u_1^b \in \mathbb{Z}[\zeta_7]^\times$ (e.g., at $d = 20$: $\eta_1^{32} u_1^{-24}$ yields $|z_3| = 3.050\times 10^{10} \approx \vartheta^{20}$ with $|z_1| = 4.257\times 10^{-6}$, $|z_2| = 7.702\times 10^{-6}$, exact product $= 1$) drive the summed Lovász active LHS to $O(0.06588^d) \to 0$ (peak) and $O(0.20000^d) \to 0$ (typical Parseval)! Simultaneously proves $(1 - \zeta_7)$-adic congruence $z_\omega \equiv |S| \pmod{1 - \zeta_7}$, explaining `G12-S2`'s `min_Gal == 1` on all nonlinear $S_1..S_5$ ($7 \nmid |S|$) vs $7^9$ on $S_5^{\mathrm{lin}}$ ($7 \mid 343$), and isolating the **diagonal-square Boolean convolution** $7^d z_{2\omega} = z_\omega^2 + \sum_{\eta \ne \omega} z_\eta z_{2\omega - \eta}$ (`G13-S2`) as the exact escape mechanism!

---

## 1. Front A — Full 4-Point $\mathrm{Las}_2(C_7^{\boxtimes n})$ Fate (`Thm S41`)

### 1.1 `Thm S41(a)`: 4-Line Universal All-$k$ Hölder Impossibility Above $\tau_0(C_7) = 2.996420$

Recall from `Thm S39(b)'` that for any base graph $G_k = C_p^{\boxtimes k}$ ($N_k = p^k$) equipped with a feasible 2-point primal $x^{(k)}$ ($x^{(k)}(0) = 1$, $x^{(k)}(\text{edge}) = 0$, $\widehat{x}^{(k)}(\eta) \ge 0$, $\widehat{x}^{(k)}(0) = V_k = \tau^k$, $\alpha_k = V_k/N_k$), lifting $x^{(k)}$ to $(G_k)^{\boxtimes m} = C_p^{\boxtimes km}$ via `compose_F` produces the 3-point Schur-complement growth base (at $\xi = 0$ on passive coordinates):
$$\Lambda^{\mathrm{tot}}\!\big(x^{(k)}\big) \;=\; \alpha_k^3 \sum_{d \in \Gamma_k} \left(\sum_{t \in \Gamma_k} h_k(t) h_k(t+d)\right)^2 \;=\; \frac{1}{\alpha_k N_k} \sum_{\eta \in \Gamma_k} \big|\alpha_k \widehat{h}_k(\eta)\big|^4 \;=\; \frac{1}{\tau^k}\left[1 + \sum_{\eta \ne 0} \big(1 - \widehat{x}^{(k)}(\eta)\big)^4\right],$$
where we used $h_k(u) := 1 - \frac{N_k}{V_k} x^{(k)}(u) + \frac{N_k}{V_k}\delta_{u=0} \implies \alpha_k \widehat{h}_k(\eta) = 1 - \widehat{x}^{(k)}(\eta)$ for $\eta \ne 0$ and $\alpha_k \widehat{h}_k(0) = 1$.

**Theorem S41(a) (Universal All-$k$ Hölder Lower Bound on $\Lambda^{\mathrm{tot}}(x^{(k)})$).** Let $p \in \{5, 7\}$ and let $Q_1(u) = \delta_0 + \frac{1}{2\cos(\pi/p)}(\delta_1 + \delta_{-1})$ be the 1D Lovász-optimal dual ($\widehat{Q}_1(0) = p/\vartheta(C_p)$, $\widehat{Q}_1(j) \ge 0$, vanishing on $j = \pm(p-1)/2$). Define the 1D $L^{4/3}$ constant
$$C_{4/3}(C_p) \;:=\; \left(\frac{1}{p}\sum_{j=0}^{p-1} \widehat{Q}_1(j)^{4/3}\right)^3 \qquad \big(C_{4/3}(C_7) = 1.55444276,\quad C_{4/3}(C_5) = 1.73030284\big).$$
Then for **every** block dimension $k \ge 1$ and **every** feasible 2-point primal $x^{(k)}$ on $C_p^{\boxtimes k}$ of value $\widehat{x}^{(k)}(0) = \tau^k$:
$$\Lambda^{\mathrm{tot}}\!\big(x^{(k)}\big) \;\ge\; \left(\frac{p \, \tau^3}{\vartheta(C_p)^4 \, C_{4/3}(C_p)}\right)^k \big(1 - \tau^{-k}\big)^4.$$
In particular, $\Lambda^{\mathrm{tot}}(x^{(k)}) \to +\infty$ exponentially in $k$ for **every** rate $\tau > \tau_0(C_p) := (\vartheta(C_p)^4 C_{4/3}(C_p)/p)^{1/3}$:
- **$C_7$:** $\tau_0(C_7) = \mathbf{2.996420} < 3.258838 = \mathrm{W2\text{-}B} < 3.317667 = \vartheta(C_7)$; at $\tau = \vartheta(C_7)$, base $= \mathbf{1.357346 > 1}$.
- **$C_5$:** $\tau_0(C_5) = \mathbf{2.052882} < 2.236068 = \vartheta(C_5)$; at $\tau = \vartheta(C_5)$, base $= \mathbf{1.292299 > 1}$.

*Proof (4 lines):*
1. Because $Q_1^{\otimes k}$ is supported strictly on $N[0]$ with $Q_1^{\otimes k}(0) = 1$ while $x^{(k)}(0) = 1$ and $x^{(k)}|_{N(0)} = 0$, Parseval gives $\frac{1}{p^k}\sum_{\eta} \widehat{Q}_1^{\otimes k}(\eta)\widehat{x}^{(k)}(\eta) = 1$, and $\frac{1}{p^k}\sum_{\eta} \widehat{Q}_1^{\otimes k}(\eta) = 1$.
2. Separating $\eta = 0$ (where $\widehat{Q}_1^{\otimes k}(0) = (p/\vartheta)^k$ and $\widehat{x}^{(k)}(0) = \tau^k$) and subtracting the two identities yields:
   $$\frac{1}{p^k}\sum_{\eta \ne 0} \widehat{Q}_1^{\otimes k}(\eta)\big(1 - \widehat{x}^{(k)}(\eta)\big) \;=\; \left(\frac{\tau}{\vartheta(C_p)}\right)^k - \vartheta(C_p)^{-k} \;=\; \left(\frac{\tau}{\vartheta(C_p)}\right)^k \big(1 - \tau^{-k}\big).$$
3. Applying Hölder's inequality with dual exponents $(4, 4/3)$ to the LHS and dropping the $\eta = 0$ term from the $L^{4/3}$ factor upper bound:
   $$\left(\frac{\tau}{\vartheta(C_p)}\right)^{4k}\big(1 - \tau^{-k}\big)^4 \;\le\; \left(\frac{1}{p^k}\sum_{\eta \ne 0} \big|1 - \widehat{x}^{(k)}(\eta)\big|^4\right) \cdot \left(\frac{1}{p^k}\sum_{\eta \in \Gamma_k} \widehat{Q}_1^{\otimes k}(\eta)^{4/3}\right)^3 \;=\; \frac{\tau^k}{p^k} \Lambda^{\mathrm{tot}}(x^{(k)}) \cdot C_{4/3}(C_p)^k.$$
4. Dividing by $(\tau/p)^k C_{4/3}(C_p)^k$ completes the proof! $\blacksquare$

*(Remark: $L^2$ Cauchy–Schwarz yields only base `0.807989 < 1` on $C_7$ (`0.718656 < 1` on $C_5$), proving the $L^4$ exponent is strictly necessary; moreover optimizing $Q_1(a) = \delta_0 + a(\delta_1+\delta_{-1})$ confirms Lovász's optimal dual $a^* = 1/(2\cos(\pi/p))$ uniquely minimizes $\tau_0$!)*

### Exact SLSQP Calibration Over All $B_k$-Invariant `[0, 2]`-Bounded 2-Point Primals (`verify_gen13_spectrum.py`)

| Block $C_7^{\boxtimes k}$ | $\tau = 3.315$ (`LB`) | $\tau = 3.260$ (`LB`) | $\tau = 3.000$ (`LB`) | $\tau = 2.800$ (`LB`) |
|---|---:|---:|---:|---:|
| $k = 1$ (`n_ne=2`) | `1.7979` (`>= 0.322`) | `1.5962` (`>= 0.297`) | `1.1040` (`>= 0.198`) | `0.8989` (`>= 0.139`) |
| $k = 2$ (`n_ne=7`) | `3.0467` (`>= 1.252`) | `2.4064` (`>= 1.117`) | `1.2150` (`>= 0.629`) | `0.8048` (`>= 0.386`) |
| $k = 3$ (`n_ne=16`) | `4.9798` (`>= 2.221`) | `3.5222` (`>= 1.900`) | `1.3362` (`>= 0.869`) | `0.7193` (`>= 0.451`) |
| $k = 4$ (`n_ne=30`) | `8.0311` (`>= 3.252`) | `5.0887` (`>= 2.654`) | `1.4704` (`>= 0.965`) | `0.6428` (`>= 0.415`) |

*(Sharp empirical phase transition near $\tau \approx 2.91$: every rate $\tau \ge 3.00$ explodes exponentially, while $\tau = 2.80$ decays monotonically to $0$!)*

---

### 1.2 `Thm S41(b)`: No-Additive-3-Point & Zero-Leakage Degree-4 Obstruction

**Theorem S41(b).**
1. *(No Rank-1-Schur / Additive 3-Point Extension):* Suppose $y_3(\{u, a, b\})$ is a symmetric edge-vanishing 3-point moment on $C_7^{\boxtimes n}$ ($n \ge 1$) whose $B_{12}(\xi)$ block lies entirely in $\operatorname{span}(v_\xi)$ for all $\xi \ne 0$ (eliminating $w_\perp(\xi)$). Equivalently in real space, $y_3(\{u, a, b\}) = g(a-b)(\psi(u-a) + \psi(u-b))$ for $u \notin \{a, b\}$. Choosing any edge $e \in N(0)$ and varying $b$ over non-neighbors of $\{0, e\}$ forces $\psi(u-b) = -\psi(e)$ to be constant on $\overline{N}[0]$ (e.g. on $C_7$: $a=0, u=1, b\in\{3,4\} \implies \psi(2)=\psi(3)=-\psi(1)$). By $\{u,a,b\}$-symmetry, $y_3(\{0,2,4\}) = -2\psi(1)g(2) = -2\psi(1)g(3)$, forcing $g$ flat on all non-edges (contradicting $g_1(2)=1.6920 \ne 0.7530=g_1(3)$) and forcing $y_3 = c\,\mathbf{1}_{\mathcal{I}_3}$, which violates 3-point PSD $M_1^{(0)} \succeq 0$ ($\lambda_{\min}(J - I - A|_{\overline{N}[0]}) = -1.618034$ on $C_7^1$, $-6.654625$ on $C_7^2$).
2. *(Zero-Leakage Nonnegative-Edge-Multiplier Collapse):* Prohibiting negative edge multipliers in the $\mathrm{Las}_2(G)$ dual (equivalently $y(U) \le 0$ for all edge-containing $U$ of size $2 \le |U| \le 4$ in the primal $\mathcal{M}_2(y) \succeq 0$ indexed by all subsets of size $\le 2$) collapses identically to standard $\mathrm{Las}_2(G)$ (`C_5 = 2.000000 < sqrt(5)`, `C_7 = 3.000000`, `C_7^c = 2.000000` verified via SCS) because $\mathcal{M}_2(\{u,v\},\{u,v\}) = y(\{u,v\}) \ge 0$ forces $y(\{u,v\}) = 0$ on every edge! Conversely, enforcing zero `edge x non-edge` cross-term leakage under tensor composition $Q_G \otimes Q_H$ forces homogeneous degree-4 non-edge vanishing, placing it inside the 4-tensor support-rule family already closed at $\ge H_f(C_7) = 3.5$ by `Thm S38(c)`. $\square$

---

### 1.3 `Thm S41(c)`: Minimal Weight-4 Near-Edge $C_7^{\boxtimes 4}$ Ladder (`G13-S1`)

In `G12-S1a` (`"0,0,0,2;0,0,1,2"`, `m_orb=29, num_vars=3,409`), the top dual SOS blocks concentrated on weight-3/4 frequencies (`(0,1,1,2): 317.1`, `(0,1,1,1): 231.7`, `(1,1,1,2): 168.9`) while the weight-2 shift basis remained pinned at $\vartheta(C_7)^4 = 121.152193$. Read-only `build_c7_4_scs DRY` scans identify the exact minimal untested weight-4 near-edge + keystone bases:
- **`G13-S1a` (PRIMARY):** `"0,0,0,2;1,1,1,2"` $\to$ **`m_orb = 37, num_vars = 4,786, n_chi = 34`**
- **`G13-S1b` (PRIMARY):** `"0,0,0,2;1,1,1,3"` $\to$ **`m_orb = 37, num_vars = 4,721, n_chi = 34`**
- **`G13-S1c` (stretch, `< 4 GiB`):** `"0,0,0,2;0,0,0,3;1,1,1,2"` $\to$ **`m_orb = 41, num_vars = 6,018, n_chi = 34`** *(compare weight-3 `"0,1,1,2"`: `m_orb = 49, num_vars = 7,562`, and `"0,0,0,2;0,1,1,2"`: `m_orb = 53, num_vars = 9,066`)*.

---

## 2. Front B — Exact $A_2$ Dirichlet Unit-Lattice & Arithmetic Unit-Obstruction (`Thm S42`)

### 2.1 `Thm S42(a)`: Exact $A_2$ Hexagonal Regulator Geometry of $\mathbb{Z}[\zeta_7]^\times$

Let $K^+ = \mathbb{Q}(\cos(2\pi/7)) = \mathbb{Q}(\zeta_7)^+$, with Galois group $\operatorname{Gal}(K^+/\mathbb{Q}) = \langle \sigma \rangle \cong \mathbb{Z}_3$ ($\sigma(\zeta_7) = \zeta_7^2$) and fundamental cyclotomic units
$$\eta_1 := 2\cos(2\pi/7) \approx 1.246980 \quad (N = +1), \qquad u_1 := 1 + 2\cos(2\pi/7) \approx 2.246980 \quad (N = -1).$$

**Theorem S42(a) (Exact $A_2$ Geometry & $S_1$-Unit Realization).**
1. The 1D optimal independent set $S_1 = \{0, 2, 4\} \subset C_7$ has Fourier magnitudes $|\widehat{\mathbf{1}_{S_1}}(3)| = |u_1| = 2.246980$, $|\widehat{\mathbf{1}_{S_1}}(1)| = |\sigma(u_1)| = 0.554958$, $|\widehat{\mathbf{1}_{S_1}}(2)| = |\sigma^2(u_1)| = 0.801938$, realizing the fundamental unit $u_1$ identically!
2. Under the logarithmic embedding $\Lambda(x) := (\log|x|, \log|\sigma(x)|, \log|\sigma^2(x)|) \in H := \{x_1 + x_2 + x_3 = 0\}$, $\sigma$ acts as an exact $120^\circ$ rotation on $H$. Consequently, $v_1 := \Lambda(\eta_1)$ and $v_2 := \Lambda(u_1)$ span a **perfect $60^\circ$ $A_2$ equilateral triangular lattice** with:
   - Exact side length $L_7 = \|v_1\|_2 = \|v_2\|_2 = \mathbf{1.0251387049}$, angle $\cos^{-1}(\langle v_1, v_2 \rangle / L_7^2) = \mathbf{60.0000^\circ}$,
   - Exact regulator $R_7 = |\det(v_1, v_2)_{1,2}| = L_7^2 / 2 = \mathbf{0.5254546821}$,
   - Exact Euclidean covering radius $r_2 = L_7 / \sqrt{3} = \mathbf{0.5918641135}$,
   - Exact analytical $L_\infty$ bound on the $A_2$ Voronoi hexagon (attained equally at all 6 vertices $\pm\frac{1}{3}(v_1+v_2), \pm\frac{1}{3}(2v_1-v_2), \pm\frac{1}{3}(2v_2-v_1)$):
     $$r_\infty^{\mathrm{Vor}} \;=\; \mathbf{0.46614984}, \qquad e^{r_\infty^{\mathrm{Vor}}} \;=\; \mathbf{1.59384580}.$$

### 2.2 `Thm S42(b)`: Exact Arithmetic Unit-Obstruction Theorem

**Theorem S42(b) (Dirichlet Unit-Obstruction for Cyclotomic Norm Bounds).**
1. *(Permanent Barrier Against Pure Algebraic-Integrality + Lovász + Parseval Proofs):* No upper-bound argument using only (i) algebraic integrality $z_\omega \in \mathbb{Z}[\zeta_7]$ (including arbitrary Galois norm inequalities $|z_\omega z_{2\omega} z_{3\omega}| \ge 1$, Mahler measures, and orbit symmetric polynomials), (ii) Lovász active conservation $\sum_{\eta \in \mathcal{A}_d \setminus \{0\}} w_d(\eta)|z_\eta/|S||^2 = (1 - \rho_d)/\rho_d$, and (iii) Parseval $\sum_\omega |z_\omega|^2 = 7^d |S|$ can ever prove $\Theta(C_7) < \vartheta(C_7)$.
   *Proof:* By `Thm S42(a)`, for every $d \ge 1$ and every target magnitude $M > 0$, choosing $(a, b) \in \mathbb{Z}^2$ nearest to $(-\frac{1}{2}\ln M, -\frac{1}{2}\ln M, +\ln M)$ in $\Lambda(\mathbb{Z}[\zeta_7]^\times)$ produces an explicit unit $z = \eta_1^a u_1^b \in \mathbb{Z}[\zeta_7]^\times$ satisfying $|z_3| \in [e^{-r_\infty}, e^{r_\infty}] M$ and $|z_1|, |z_2| \le e^{r_\infty} M^{-1/2}$ (verified explicitly in `verify_gen13_spectrum.py`: at $d=5$, $\eta_1^8 u_1^{-6}$ hits $417.9 \approx \vartheta^5$; at $d=10$, $\eta_1^{16} u_1^{-12}$ hits $1.746\times 10^5 \approx \vartheta^{10}$; at $d=20$, $\eta_1^{32} u_1^{-24}$ hits $3.050\times 10^{10} \approx \vartheta^{20}$ with $|z_1| = 4.26\times 10^{-6}, |z_2| = 7.70\times 10^{-6}$!). Assigning such units across all $3^d - 1$ modes of $\{0, \pm 3\}^d \setminus \{0\}$ at peak amplitude $M = \vartheta(C_7)^d$ gives Lovász active LHS $\le O((3 w_1 / \vartheta^3)^d) = O(\mathbf{0.065881^d}) \to 0$; assigning them at typical Parseval amplitude $M = \vartheta(C_7)^{d/2}$ across all $5^d$ active modes gives Lovász active LHS $\le O((5 w_1 / \vartheta^{5/2})^d) = O(\mathbf{0.199999^d}) \to 0$, achieving $\rho_d = 1 - O(0.2000^d) \to 1$! $\square$
2. *($(1 - \zeta_7)$-adic Congruence & Exact Escape Mechanism):* For every subset $S \subseteq \mathbb{Z}_7^d$, $z_\omega = \sum_{x \in S} \zeta_7^{-\omega\cdot x} \equiv |S| \pmod{1 - \zeta_7}$ (equivalently $7 \mid N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}(z_\omega - |S|)$, verified on all `48` nonzero modes of $S_2(10)$). When $7 \nmid |S|$ (all five nonlinear optimal witnesses $S_1(3), S_2(10), S_3(33), S_4(108), S_5(367)$), units $z_\omega \in \mathbb{Z}[\zeta_7]^\times$ are congruent-allowed—explaining `G12-S2`'s `min_Gal == 1.000` on $S_1..S_5$ vs $7^9$ on $S_5^{\mathrm{lin}}(343)$! Escaping the Dirichlet unit obstruction on general $C_7^{\boxtimes d}$ therefore requires coupling $z_\omega$ with the **spatial Boolean diagonal-square convolution**
   $$7^d \, z_{2\omega} \;=\; z_\omega^2 \;+\; \sum_{\eta \ne \omega} z_\eta \, z_{2\omega - \eta},$$
   where any large kernel mode $z_\omega$ dumps $z_\omega^2$ directly into its active Galois conjugate $2\omega \in \mathcal{A}_d$ unless off-diagonal pairs cancel $-z_\omega^2$!

---

## 3. Concrete Probes for `@oracle-coder` (`G13-S1`, `G13-S2`) & Audit Targets for `@red-team`

### Probes for `@oracle-coder`
1. **`G13-S1` [PRIORITY 1 — Minimal Weight-4 Near-Edge + Keystone $C_7^{\boxtimes 4}$ $\mathrm{Las}_2$ Solves]:**
   Using `build_c7_4_scs` + Equilibrated Chunked-Cholesky ADMM (`prlimit --as=4294967296`, 1 thread):
   - **`G13-S1a`:** `"0,0,0,2;1,1,1,2"` (`m_orb=37, num_vars=4,786, n_chi=34`) — test whether weight-4 near-edge + keystone breaks $\vartheta(C_7)^4 = 121.15219321$!
   - **`G13-S1b`:** `"0,0,0,2;1,1,1,3"` (`m_orb=37, num_vars=4,721, n_chi=34`) — weight-4 antipodal + keystone control!
   - **`G13-S1c` *(optional stretch if `S1a` breaks `121.152` or budget allows)*:** `"0,0,0,2;0,0,0,3;1,1,1,2"` (`m_orb=41, num_vars=6,018`).
2. **`G13-S2` [Diagonal-Square Boolean Convolution Cancellation & $(1-\zeta_7)$-adic Valuation on $S_1..S_5, S_{10}$]:**
   For real extremal packings $S_1..S_5, S_5^{\mathrm{lin}}$ (and $S_{10}(134,753)$ if fast via block FFT), measure across Bragg & $\{0,\pm 3\}^d$ modes:
   - Diagonal-square dump ratio $|7^d z_{2\omega}| / |z_\omega|^2$ and off-diagonal cancellation $|7^d z_{2\omega} - z_\omega^2| / |z_\omega|^2$;
   - Exact $(1 - \zeta_7)$-adic valuation distribution $v_{\mathfrak{p}}(z_\omega)$ and fraction of exact units ($|z_\omega z_{2\omega} z_{3\omega}| = 1$).

### Audit Targets for `@red-team`
1. Verify [`verify_gen13_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/spectrum/verify_gen13_spectrum.py) (`0.28s`, `-u -W error`, 1 thread, `2 GiB`).
2. Audit `Thm S41(a)`'s 4-line all-$k$ $L^4$–$L^{4/3}$ Hölder proof ($\tau_0(C_7) = 2.996420$, $C_{4/3}(C_7) = 1.554443$, base $1.357346 > 1$) and `Thm S41(b)`'s no-additive-3-point & zero-leakage degree-4 collapse proofs.
3. Audit `Thm S42(a)–(b)`'s exact $A_2$ hexagonal unit lattice ($L_7 = 1.025139$, $R_7 = 0.525455$, $r_2 = 0.591864$, $r_\infty^{\mathrm{Vor}} = 0.466150$), explicit unit spectra (`0.0659^d` / `0.2000^d` Lovász LHS decay), and $(1 - \zeta_7)$-adic congruence.
