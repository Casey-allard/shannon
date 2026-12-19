# $P_0(C_7^{\boxtimes n})$ Fejér–Hölder Inequality, Galois Rigidity & Dual $\overline{C_7}$ Additive Energy

**Date:** 2026-12-19  
**Status:** `active` (ongoing upper-bound theory track; saved mid-track to preserve verified theorems and data)  
**Verifier:** `verify_p0_fejer_and_dual_energy.py` → `results.json`

## Core Question
Can we bound the Rényi-2 stability functional $R_n(C_7) = \max_{p \in P_0(C_7^{\boxtimes n})} \|p\|_2^2$ strictly below $\vartheta(C_7)^{-n} \approx (0.30141661)^n$ for all $n$ (which would force $\Theta(C_7) < \vartheta(C_7)$ via $\Theta(G) \le \lim_{n \to \infty} R_n(G)^{-1/n}$), and what structural obstructions govern both physics-inspired relaxations and the dual $(\overline{C_7})^{\boxtimes n}$ autocorrelation family inside $P_0(C_7^{\boxtimes n})$?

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

## 2. Exact Theorems on $P_0(C_7^{\boxtimes n})$ (`exp6`–`exp13`)

### Theorem 1 — All-$n$ One-Sided Fejér–Hölder Inequality (`exp10`)
For every $n \ge 1$ and every $p \in P_0(C_7^{\boxtimes n})$,
$$\|p\|_2^4 + \sum_{\xi \in B_n \setminus \{0\}} \hat{K}_1^{*\otimes n}(\xi)\, |\widehat{p^2}(\xi)|^2 \;\le\; \|p\|_3^3,$$
where $K_1^* \ge 0$ on $\mathbb{Z}_7$ has exact closed-form Fourier coefficients:
- $\hat{K}_1^*(0) = 1$,
- $\hat{K}_1^*(\pm 1) = 2\cos(\pi/7) - 1 \approx 0.80193774$,
- $\hat{K}_1^*(\pm 2) = (1 + 2\cos(\pi/7))^{-1} \approx 0.35689587$,
- $\hat{K}_1^*(\pm 3) = 0$.

This tightens the 4-line bispectrum $n=1$ bound ($R_1(C_7) \le 2/7 \approx 0.285714$) to $R_1(C_7) \le 0.244827$ (exact $R_1(C_7) = 0.23085101$), and achieves exact equality (`0.00%` leakage) on $C_5^{\boxtimes 2}$.

### Theorem 2 — Galois Rigidity & Exact $R_3(C_7) \ge 1/49$ Record (`exp11`)
Any rational distribution $p \in P_0(C_7^{\boxtimes n})$ must be $\mathbb{F}_7^\times$-dilation invariant in Fourier space, forcing $p$ to be uniform for $n = 1, 2$. At $n = 3$, the hyperplane $H = \{x \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}$ yields an exact flat-top member:
$$p_H = \frac{1}{49}\mathbf{1}_H \in P_0(C_7^{\boxtimes 3}), \qquad \|p_H\|_2^2 = \frac{1}{49} \approx 0.02040816, \qquad R_3(C_7)^{1/3} \ge 7^{-2/3} \approx 0.27327588.$$
This improves the prior numerical $R_3(C_7) = 0.015744$ (`root = 0.250633`) by `+29.6%` while remaining strictly below $\vartheta(C_7)^{-1} \approx 0.30141661$, and achieves zero Fejér–Hölder leakage (`< 1e-15`).

### Theorem 3 — Dual $\overline{C_7}$ Autocorrelation & Weighted Additive Energy Collapse (`exp11`–`exp13`)
Under multiplication by $3 \bmod 7$, the forbidden box $B_1 \setminus \{0\} = \{\pm 1, \pm 2\}$ maps bijectively onto the edges $\{\pm 2, \pm 3\}$ of $\overline{C_7}$. Therefore, for **every** independent set $T \subseteq (\overline{C_7})^{\boxtimes n}$ of size $M$ and **every** unit vector $c \in \mathbb{C}^M$ ($\|c\|_2 = 1$),
$$p_c(x) = \frac{1}{7^n}\left|\sum_{t \in T} c_t\, \omega^{3\,t\cdot x}\right|^2 \;\in\; P_0(C_7^{\boxtimes n}), \qquad \|p_c\|_2^2 = \frac{E_+(c)}{7^n}.$$
By the triangle inequality, the global maximum of $E_+(c)$ over $\mathbb{C}^M$ is always attained by real nonnegative $c \in \mathbb{R}_{\ge 0}^M$. For linear subgroups $S$, $\|p_S\|_2^2 \le 7^{-2n/3} = (0.27327588)^n$ via $\Theta_{\text{lin}}(\overline{C_7}) = 7^{1/3}$.

Evaluating our Lean-certified non-linear $(\overline{C_7})^{\boxtimes n}$ champions from `Stage20C2.lean` reveals an **exponential collapse of additive energy** as packing size beats $7^{1/3} \approx 1.9129$, accompanied by dramatic **support collapse** under optimal weighting:

| Witness (`Stage20C2.lean`) | $n$ | $M$ | $M^{1/n}$ | $E_+(T)$ | $E_+/M^3$ | $K_- = |T-T|/M$ | Unif $R_n^{1/n}$ | Opt Weighted $R_n^{1/n}$ | Opt Support (`IPR`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Linear hyperplane $p_H$ | $3$ | $7$ | $1.9129$ | $343$ | $100.00\%$ | $1.00$ | **`0.273276`** | **`0.273276`** | `7/7` (`7.00`) |
| `wC7c4M17List` (`T4`) | $4$ | $17$ | $2.0305$ | $589$ | $11.99\%$ | $15.24$ | `0.170689` | `0.174964` | `4/17` (`4.00`) |
| `40 x 19` $C_5$-lift (`T7`) | $7$ | $152$ | $2.0497$ | $93{,}648$ | $2.67\%$ | $92.15$ | `0.174475` | `0.186333` | `28/152` (`27.56`) |
| `lift320List` (`T8`) | $8$ | $320$ | $2.0566$ | $583{,}400$ | $1.78\%$ | $153.65$ | `0.177566` | `0.185689` | `49/320` (`47.48`) |
| *Lovász wall ($\vartheta(C_7)^{-1}$)* | — | — | — | — | — | — | *`0.301417`* | *`0.301417`* | — |

Exhaustive enumeration over all `284` independent sets of $(\overline{C_7})^{\boxtimes 2}$ containing $(0,0)$ confirms the exact $n=2$ dual autocorrelation ceiling is $E_+/M^2 = 2.25$ ($R_2^{1/2} = 0.214286$, attained on $\{0,1\}^2$). On $(\overline{C_7})^{\boxtimes 3}$, the size-7 linear subgroup ($E_+/M^2 = 7.00$) beats the size-8 cube $\{0,1\}^3$ ($3.375$) and all `375` sampled size-8 independent sets by more than `2x`.

**Structural Interpretation (BSG + PFR Pincer):** By Balog–Szemerédi–Gowers and Polynomial Freiman–Ruzsa over $\mathbb{F}_7^n$, high additive energy forces concentration in few cosets of a linear subspace, which is hard-capped at $\Theta_{\text{lin}}(\overline{C_7}) = 7^{1/3}$. Conversely, non-linear packings that beat $7^{1/3}$ must shatter their additive structure (`T4` is nearly Sidon with $\max_{d \ne 0} r(d) = 2$), forcing weighted energy to collapse onto tiny cores far below `0.273276`.

---

## 3. Open Next Steps (Track Active)
1. **Quantitative BSG/PFR Upper Bound on the Dual Family:** Derive an explicit all-$n$ upper bound on $\sup_{T \in \mathcal{I}((\overline{C_7})^{\boxtimes n})} E_+(T)/|T|^2$ (or weighted $E_+(c)$) strictly below $(7/\vartheta(C_7))^n = (2.109916)^n$.
2. **Beyond Rank-1 Autocorrelation (`P_0 \ Dual`):** Test whether general higher-rank $p \in P_0(C_7^{\boxtimes n})$ (where $\sqrt{p}$ has Fourier support outside any single independent set $T$) can beat $7^{-2n/3}$ at $n = 3, 4$, or whether $P_0(C_7^{\boxtimes n})$ itself is controlled by Fejér–Hölder + non-negativity.
