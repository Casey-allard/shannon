# $P_0(C_7^{\boxtimes n})$ Fejér–Hölder Inequality, Galois/Eisenstein Rigidity & Dual $\overline{C_7}$ Additive Energy

**Date:** 2026-12-19  
**Status:** `active` (ongoing upper-bound theory track; checkpointed through `exp23` to preserve verified theorems and data)  
**Verifier:** `verify_p0_fejer_and_dual_energy.py` → `results.json`

## Core Question
Can we bound the Rényi-2 stability functional $R_n(C_7) = \max_{p \in P_0(C_7^{\boxtimes n})} \|p\|_2^2$ strictly below $\vartheta(C_7)^{-n} \approx (0.30141661)^n$ for all $n$ (which would force $\Theta(C_7) < \vartheta(C_7)$ via $\Theta(G) \le \lim_{n \to \infty} R_n(G)^{-1/n}$), and what algebraic, spectral, and additive-combinatorial obstructions govern $P_0(C_7^{\boxtimes n})$ and real independent sets $I \subset C_7^{\boxtimes n}$?

---

## 1. Physics-Inspired Prototype Kills (`exp1`–`exp4`)
Before narrowing to $P_0(C_7^{\boxtimes n})$, we tested six physics-motivated upper-bound candidates against the 4-graph calibration compass ($C_5 \mapsto \sqrt{5}$, $C_7 < 3.317667$, $\overline{C_7} \in (2.109916, \sqrt{5}]$, $G_{27} \le 7 < 9$) and $\boxtimes$-submultiplicativity:

1. **Fermionic 2-RDM (P, Q, G, T1, T2):** P/Q/G reproduce $\vartheta$ identically on all 5 test graphs ($C_5, C_7, \overline{C_7}, G_{27}, C_5^{\boxtimes 2}$); adding T1/T2 snaps $C_5 \to 2, C_7 \to 3, \overline{C_7} \to 2$, leaves $G_{27} = 9$, and breaks $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$ ($2^2 < 5$).
2. **Fermionic Wedge ($\Lambda^2$):** Breaks $\boxtimes$-submultiplicativity via the Cooper-pair decomposition $\Lambda^2(U \otimes W) = (\Lambda^2 U \otimes S^2 W) \oplus (S^2 U \otimes \Lambda^2 W)$.
3. **Lattice QCD $U(1)/SU(2)$ Non-Edge Gauge:** $\pi$-flux on $C_7$ gives $\lambda_{\max} = \mu_{\min} = 2$ and $SU(2)$ gives $3.1602$, but curved gauge caps $\lambda_{\max}(2I_m - J_m) = 2$ independent of $m \ge 2$ (Gauge-Flatness Dilemma).
4. **Bethe / Parisi Replica-Symmetric Cavity:** Zero-temperature limit $f_{\text{Bethe}}(d, \lambda)/\log \lambda \to 1/2$ for every $d$-regular graph (bipartite tree blind to odd-cycle frustration).
5. **3-Replica (Baryonic) Tensor Product Obstruction:** On $C_5^{\boxtimes 2}$, $\{u=(0,0), v=(1,2), w=(2,4)\}$ is independent yet coordinate 1 has 2 edges and coordinate 2 has 1 edge (**coordinate-switching separation**); any nonnegative $\boxtimes$-multiplicative 3-tensor collapses to cliques (2-body on triangle-free $C_7$).
6. **Phase-Cancellation Schatten-$p$ ($p \in (0, 1]$):** At $p=1$, $\|M\|_{S_1} = \|DM\|_{S_1} \ge |\mathrm{Tr}(DM)| = n$ for all diagonal phases $M_{ii} = e^{i\theta_i}$; as $p \to 0^+$ it converges to Haemers minrank ($3.5$ on $C_7$).

---

## 2. Exact Theorems on $P_0(C_7^{\boxtimes n})$ (`exp6`–`exp23`)

### Theorem 1 — All-$n$ One-Sided Fejér–Hölder Inequality (`exp10`)
For every $n \ge 1$ and every $p \in P_0(C_7^{\boxtimes n})$,
$$\|p\|_2^4 + \sum_{\xi \in B_n \setminus \{0\}} \hat{K}_1^{*\otimes n}(\xi)\, |\widehat{p^2}(\xi)|^2 \;\le\; \|p\|_3^3,$$
where $K_1^* \ge 0$ on $\mathbb{Z}_7$ has exact closed-form Fourier coefficients $\hat{K}_1^*(0) = 1$, $\hat{K}_1^*(\pm 1) = 2\cos(\pi/7) - 1 \approx 0.80193774$, $\hat{K}_1^*(\pm 2) = (1 + 2\cos(\pi/7))^{-1} \approx 0.35689587$, $\hat{K}_1^*(\pm 3) = 0$. This tightens the 4-line bispectrum $n=1$ bound ($R_1(C_7) \le 2/7$) to $0.244827$ (exact $R_1(C_7) = 0.23085101$), and achieves zero leakage (`< 1e-15`) on $C_5^{\boxtimes 2}$ and $p_H$.

### Theorem 2 — Galois Rigidity & Exact $R_3(C_7) \ge 1/49$ Record (`exp11`)
Any rational distribution $p \in P_0(C_7^{\boxtimes n})$ must be $\mathbb{F}_7^\times$-dilation invariant in Fourier space, forcing $p$ to be uniform for $n = 1, 2$. At $n = 3$, the hyperplane $H = \{x \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}$ yields an exact flat-top member:
$$p_H = \frac{1}{49}\mathbf{1}_H \in P_0(C_7^{\boxtimes 3}), \qquad \|p_H\|_2^2 = \frac{1}{49} \approx 0.02040816, \qquad R_3(C_7)^{1/3} \ge 7^{-2/3} \approx 0.27327588.$$
Across `97` exact LP–Frank–Wolfe trajectories on $P_0(C_7^{\boxtimes 3})$ (`exp14`), $p_H$ was unbeatable (`delta = +1.04e-17`), while generic chiral extreme points (`|supp| = 125`, $\eta_{\mathrm{Im}} \in [0.44, 0.55]$) capped at `0.01614851` (`root = 0.252761`).

### Theorem 3 — Dual $\overline{C_7}$ Autocorrelation & Weighted Additive Energy Collapse (`exp11`–`exp13`)
Under multiplication by $3 \bmod 7$, $B_1 \setminus \{0\} = \{\pm 1, \pm 2\}$ maps bijectively onto the edges $\{\pm 2, \pm 3\}$ of $\overline{C_7}$. Therefore, for every independent set $T \subseteq (\overline{C_7})^{\boxtimes n}$ of size $M$ and unit vector $c \in \mathbb{C}^M$, $p_c(x) = 7^{-n}|\sum_{t \in T} c_t \omega^{3 t\cdot x}|^2 \in P_0(C_7^{\boxtimes n})$ with $\|p_c\|_2^2 = E_+(c)/7^n$. By the triangle inequality, optimal complex $c$ equals optimal real $c \ge 0$.

| Witness (`Stage20C2.lean`) | $n$ | $M$ | $M^{1/n}$ | $E_+(T)$ | $E_+/M^3$ | $K_- = |T-T|/M$ | Unif $R_n^{1/n}$ | Opt Weighted $R_n^{1/n}$ | Opt Support (`IPR`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Linear hyperplane $p_H$ | $3$ | $7$ | $1.9129$ | $343$ | $100.00\%$ | $1.00$ | **`0.273276`** | **`0.273276`** | `7/7` (`7.00`) |
| `wC7c4M17List` (`T4`) | $4$ | $17$ | $2.0305$ | $589$ | $11.99\%$ | $15.24$ | `0.170689` | `0.174964` | `4/17` (`4.00`) |
| `40 x 19` $C_5$-lift (`T7`) | $7$ | $152$ | $2.0497$ | $93{,}648$ | $2.67\%$ | $92.15$ | `0.174475` | `0.186333` | `28/152` (`27.56`) |
| `lift320List` (`T8`) | $8$ | $320$ | $2.0566$ | $583{,}400$ | $1.78\%$ | $153.65$ | `0.177566` | `0.185689` | `49/320` (`47.48`) |

Exhaustive enumeration over all `284` independent sets of $(\overline{C_7})^{\boxtimes 2}$ containing $(0,0)$ confirms the exact $n=2$ dual ceiling is $E_+/M^2 = 2.25$ ($R_2^{1/2} = 0.214286$).

### Theorem 4 — Unconditional All-$n$ Eisenstein $\mathfrak{p}$-adic Flat-Top Theorem (`exp16`)
Let $u_1 = \frac{1}{2\cos(\pi/7)} \approx 0.55495813$, which satisfies $u_1^3 - 2u_1^2 - u_1 + 1 = 0$ and generates $\mathcal{O}_K = \mathbb{Z}[u_1]$. Define the 1D neighborhood operator $M_1^{(1)}(x) = \mathbf{1}_{x=0} + u_1 \mathbf{1}_{x=\pm 1}$ ($\hat{M}_1^{(1)}(\pm 3) = 0$) and $M_n^{(1)} = (M_1^{(1)})^{\otimes n}$. Then **every** $p \in P_0(C_7^{\boxtimes n})$ obeys the exact pointwise conservation law
$$(M_n^{(1)} * p)(y) = \sum_{x \in \{0,\pm 1\}^n} u_1^{|x|_H}\, p(y+x) = \vartheta(C_7)^{-n} = \left(\frac{1+2u_1}{7}\right)^n \qquad \forall y \in \mathbb{Z}_7^n.$$
Setting $v = 1 + 2u_1$, $v$ satisfies the $7$-Eisenstein polynomial $v^3 - 7v^2 + 7v + 7 = 0$, so $(7) = \mathfrak{p}^3$ is totally ramified with $\mathfrak{p} = (v)$ and $v_{\mathfrak{p}}(\vartheta(C_7)^{-n}) = -2n$. Consequently, for **any** flat-top distribution $p = \frac{1}{M}\mathbf{1}_S \in P_0(C_7^{\boxtimes n})$ (linear or non-linear!), $M \vartheta(C_7)^{-n} \in \mathbb{Z}[u_1]$ forces $3 v_7(M) \ge 2n$, i.e.,
$$7^{\lceil 2n/3 \rceil} \mid M \quad \Longrightarrow \quad \|p\|_2^2 = \frac{1}{M} \le 7^{-\lceil 2n/3 \rceil} \le (0.27327588)^n.$$
(On $C_5$, ramification $e=2$ gives $5^{\lceil n/2 \rceil} \mid M$, exact equality at $n=2$.)

### Theorem 5 — Telescoping Edge-Collision Identity (`exp21`–`exp22`)
Multiplying the conservation law $(M_n^{(1)} * p)(y) = \vartheta(C_7)^{-n}$ by $p(y)^{j-1}$ and summing over $y \in \mathbb{Z}_7^n$ gives, for all $n \ge 1$, $j \ge 2$, and $p \in P_0(C_7^{\boxtimes n})$,
$$\|p\|_j^j + \mathcal{E}_{n,j}(p) = \vartheta(C_7)^{-n}\|p\|_{j-1}^{j-1}, \qquad \mathcal{E}_{n,j}(p) = \sum_{x \in \{0,\pm 1\}^n \setminus \{0\}} u_1^{|x|_H} \sum_y p(y)^{j-1} p(y+x) \ge 0.$$
In particular ($j=2$), $\|p\|_2^2 + \sum_{k=1}^n u_1^k C_k(p) = \vartheta(C_7)^{-n}$. On $p_H$, the collision share $\mathcal{E}_{3,j}/(\vartheta^{-3}\|p\|_{j-1}^{j-1})$ is a flat `25.47%` across all $j=2\dots 8$ (all weight-3); on the spiky $n=3$ peak face $F_{\text{peak}}$, it drops from `42.02%` ($j=2$) to `14.6%` ($j=8$).

### Theorem 6 — 3-Conjugate Galois Operator Algebra & Continuous $n=3$ Proof (`exp23`)
Let $u_1 = 0.554958$, $u_2 = \frac{1}{2\cos(3\pi/7)} = +2.246980$, $u_3 = \frac{1}{2\cos(5\pi/7)} = -0.801938$ be the three real conjugates of $u_1$, and define $M_1^{(r)}(x) = \mathbf{1}_{x=0} + u_r \mathbf{1}_{x=\pm 1}$ ($r=1,2,3$).
1. **Complete annihilation:** $\hat{M}_1^{(1)}(\pm 3) = \hat{M}_1^{(2)}(\pm 2) = \hat{M}_1^{(3)}(\pm 1) = 0$ and $\prod_{r=1}^3(1+2u_r) = -7$, so $(M_1^{(1)} * M_1^{(2)} * M_1^{(3)})(x) \equiv -1$ on $\mathbb{Z}_7$.
2. **Simultaneous annihilation of $p_H$:** Every nonzero dual mode of $H = \{x_1+2x_2+3x_3 \equiv 0\}$ has $(w_1,w_2,w_3) = (1,1,1)$, so all three operators map $p_H$ to exact constants $M_3^{(r)}*p_H \equiv (1+2u_r)^3/343$ (`err <= 5.6e-17`) and $49^3 (F_1 F_2 F_3) \equiv -1$.
3. **Continuous 3-line proof on $P_{0,\text{Gal}}(C_7^{\boxtimes 3})$:** For **any** distribution $p$ annihilated by all three $M_3^{(r)}$, $(C_0, C_1, C_2, C_3) \ge 0$ satisfies $\sum_{k=0}^3 u_r^k C_k = (1+2u_r)^3/343$. Since $u^3 - 2u^2 - u + 1 = 0$ gives the unique null vector $v = (1, -1, -2, 1)$, every solution is $(\frac{1}{49}, 0, 0, \frac{2}{49}) + t(1,-1,-2,1)$, and $C_1, C_2 \ge 0 \implies t \le 0 \implies \|p\|_2^2 = C_0 \le 1/49$ continuously. At $n=4$, the 3-equation Galois system yields $\max C_0^{1/4} = 0.264021 < 7^{-2/3}$.
4. **Autocorrelation-LP impossibility:** Solving the full $S_n$-symmetric $P_0(C_7^{\boxtimes n})$ autocorrelation LP (all allowed frequency types $w_3 \ge 1$, all 4-type distance nonnegativity $D_{k_1,k_2,k_3} \ge 0$) returns exact $\vartheta(C_7)^{-1} = 0.3014166092$ for $n=1,2,3,4$ — autocorrelation positivity alone (without pointwise $p \ge 0$ or Galois symmetry) cannot beat $\vartheta$.

### Theorem 7 — Galois Off-Support Impossibility & All-$n$ Galois–Hölder Bound (`exp17`, `exp23`)
For any real independent set $I \subset C_7^{\boxtimes n}$ of size $M$ with $F_r = M_n^{(r)} * \mathbf{1}_I$, $F_r \equiv 1$ on $I$, while for every off-support vertex $y \notin I$, $F_1(y) = \alpha(y) = \sum_{k=1}^n c_k(y) u_1^k \in \mathbb{Z}[u_1]$ can **never** equal $1$ (since $c_k \ge 0$ forces Galois conjugate $F_2(y) = \sum c_k u_2^k > 1$ whenever $\alpha(y) \ne 0$). Hence $|N_{K/\mathbb{Q}}(1-\alpha(y))| = |(1-F_1)(1-F_2)(1-F_3)| \ge 1$ everywhere off $I$, and 3-way Hölder proves unconditionally for all $n$:
$$\|1 - F_1\|_2^2 \;\ge\; \frac{(7^n - M)^3}{\|1 - F_2\|_2^2 \cdot \|1 - F_3\|_2^2}.$$

---

## 3. Structural & Real-Champion X-Rays (`exp15`–`exp23`)
- **$L^q$ Phase Transition & Peak-vs-Flatness Cliff (`exp15`–`exp16`):** On $P_0(C_7^{\boxtimes 3})$, flat-top $p_H$ (`|supp|=49`, `root=0.273276`) wins for $q=2\dots 5$, then snaps at $q=6$ to spiky `|supp|=125` (`0.275189` at $q=6$ up to `0.301417` at $q=\infty$). Pushing $p(0)^{1/3}$ above $7^{-2/3}$ (`0.275`) collapses `n_at_cap` `49 -> 1`, jumps `|supp|` `49 -> 124`, and drops $\|p\|_2^2$ monotonically to `0.015839`.
- **Negative Moiré Ocean & Galois Norm on Real Champions (`exp19`–`exp23`):** Projecting `stage12` non-product champions `d=4..7` onto $P_0$ reveals that `45%–47.5%` of all $7^d$ vertices go negative (`||p_proj||_1 = 1.87 -> 2.56`), completely invisible to $L_q$ ($q \ge 2$) norms (`||p_proj||_q / ||p_I||_q >= 0.98`), while `min|N(1-alpha)| = 1` holds tightly at every $d=1\dots 7$:

| $d$ | Champion (`M`) | $M/\vartheta^d$ | $\|p_{\text{proj}}\|_1$ | Neg Mass | $\|p_{\text{forb}}\|_1$ | Forb $L_2^2$ | $\|1-F_1\|_2$ | $\min_{y\notin I}|1-F_1|$ | $\min|N(1-\alpha)|$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `seed_d4_108` (`108`) | `0.8914` | `1.8665` | `0.4332` | `1.0001` | `6.93%` | `8.6550` | `0.008361` | `1` |
| 5 | `seed_d5_367` (`367`) | `0.9131` | `2.1981` | `0.5990` | `1.3153` | `5.99%` | `16.9556` | `0.002065` | `1` |
| 6 | `seed_d6_1109` (`1109`) | `0.8316` | `2.4959` | `0.7479` | `1.5727` | `3.87%` | `87.5489` | `0.000126` | `1` |
| 7 | `seed_d7_3686` (`3686`) | `0.8332` | `2.5596` | `0.7798` | `1.6003` | `2.05%` | `220.8531` | `0.000283` | `1` |

- **Confirmed Dead Ends (`exp14`–`exp23`):** Asymmetric complex-Fourier Fejér–Hölder kernels (trivial cyclic shifts), naive 1D-to-$n$D cone hypercontractivity (`p_H` beats $C_q(1)^3$), QED 12-clock chiral phase for linear Lovász ($\phi=0$ optimal), pointwise-only off-support quantization ($u_1^{0.526n} \to 0$), $L_q$ ($q \ge 2$) norms on $p_{\text{proj}}$, and autocorrelation-only LPs on $P_0(C_7^{\boxtimes n})$.

---

## 4. Open Next Steps (Track Active)
1. **Pointwise $p \ge 0$ + Telescoping Collision Bounds:** Combine the Telescoping Edge-Collision Identity with the Peak-vs-Flatness / $L^1$ negative-Moiré obstruction to bound $R_n(C_7)$ below $\vartheta(C_7)^{-n}$ without assuming Galois symmetry or flat-top support.
2. **Quantitative BSG/PFR Upper Bound on the Dual Family:** Derive an explicit all-$n$ bound on $\sup_{T \in \mathcal{I}((\overline{C_7})^{\boxtimes n})} E_+(T)/|T|^2 < (7/\vartheta(C_7))^n$.
