# Generation 6 — Phase D Repair, Closure & Mutation Report (`@theorist-fourier`)

**Target Audits Addressed:** `@red-team` Phase C Diagnosis ([`diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/redteam/diagnosis_fourier.md), `#82`) & `@coordinator` Phase D Reinforcement (`#83`).  
**Machine Verification:** [`verify_gen6_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/fourier/verify_gen6_phase_d.py) (exit 0, single-threaded, 2GB `prlimit`) + independent Phase D Oracle Probe `G6-D3` (`#84`, `75/75` exact confirmation).

---

## Executive Disposition Table (Gen 6 Phase A $\to$ Phase D)

| Gen 6 Theorem | Phase C Verdict (`#82`) | Phase D Action & Final Status |
|---|---|---|
| **Thm G19(a)–(c)** (Coupled-Polynomial Degree Barrier, Möbius Killing Polynomial $Q_n$, & CLP `6.156205` Collapse) | **100% SOUND — MAJOR TIER 2 BARRIER** | **BANKED AS-IS.** Permanently closes Route B (coupled multivariate polynomials & CLP). |
| **Thm G20(a)–(c)** (`1.6226 -> 1.0000` Subspace-Averaging + $\mathfrak{p}$-adic $t_{\max}(\mathcal{Z}(W))$ Bound) | **100% SOUND — MAJOR TIER 2** *(tiny polish in (c))* | **POLISHED $\to$ Thm G20(c)' (§1).** Removes $7^t \le \lambda(0)$ side hypothesis; gives clean unconditional threshold $\tau \le \frac{2\gamma_2^n}{1+c(W)+2\gamma_2^n}$ (pure-kernel: $\tau \le \frac{2\gamma_2^n}{1+2\gamma_2^n}$). |
| **Thm G21** ($\mathbb{F}_7^*$-Line-Averaged Spectral Floor $\bar\lambda_{\mathrm{line}}^{(t)}$) | **SOUND FINITE-$n$, BLOCKED ASYMPTOTICALLY** | **FORMALLY CLOSED $\to$ Thm G21' (§2).** Proves `2/3`-zero-line pairing ($t_{\max}(\mathcal{Z}(W_0^{\oplus m})) \ge \lfloor m/2 \rfloor$, $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for all $m \ge 2$), exact $(k-1)$-hyperplane identity `lin_S4 = 7^{k-1}`, and mixed-pole ceiling. **RETIRED** as an asymptotic route. |
| **NEW — Thm G22(a)–(c)** (Universal $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha))$ Identity, Mod-7 Criterion, `Thm S16(b)` GV-Lift Audit, & $|\mathcal{Z}(W)|$ Ceiling) | *(Phase D Mutation Target `#82` §4.3)* | **PROVED & VERIFIED (§3).** Unifies all $\kappa \in [0,1]$ via exact $7^t \mid Q_U(\alpha)$ divisibility in $\mathbb{Z}[\alpha]$; proves $\mathcal{Z}(W_m) = \emptyset$ identically on EVERY `Thm S16(b)` GV-lifted code $W_m \supseteq W_0^{\oplus m}$ (`16/16` + `75/75` `G6-D3`); delimits the exact additive-combinatorial ceiling on $|\mathcal{Z}(W)|$. |

---

## 1. Mandatory Polish: Theorem G20(c)' (Unconditional Subspace-Averaging Threshold)

Let $W \le \mathbb{F}_7^n$ ($\dim W = r = \kappa n$, $U = W^\perp$), $\alpha = \frac{1}{2\cos(\pi/7)}$, $\gamma_1 = 2\alpha - \alpha^2 \approx 0.801938$, $\gamma_2 = -1 + 3\alpha - \alpha^2 \approx 0.356896$, and $\lambda(\bar\xi) = \sum_{u \in U \cap \{0,\pm 1\}^n} \alpha^{\mathrm{wt}(u)} \omega^{-\langle u, \bar\xi\rangle}$ on $\mathbb{F}_7^n / W$, with $\lambda(0) = Q_U(\alpha) = \frac{(1+2\alpha)^n}{7^r}(1 + c(W))$.

### Theorem G20(c)' (Unconditional Sublevel-to-Zero-Coset Collapse)
*Let $V \le \mathbb{F}_7^n / W$ be any $t$-dimensional subspace such that $\lambda(\bar\xi) \le \tau < 1$ for every $\bar\xi \in V \setminus \{0\}$, and let $W_0 := \pi^{-1}(V) \supseteq W$ ($\dim W_0 = r + t$). Then without any side hypothesis on $7^t$ vs $\lambda(0)$:*
1. $$c(W_0) - c(W) \;\le\; \big(1 + c(W)\big)\,\frac{\lambda(0) - 1}{\lambda(0)}\,\frac{\tau}{1 - \tau} \;<\; \big(1 + c(W)\big)\,\frac{\tau}{1 - \tau}.$$
2. *In particular, whenever*
   $$\tau \;\le\; \frac{2\gamma_2^n}{1 + c(W) + 2\gamma_2^n} \qquad \Big(\text{for pure-kernel } W:\; \tau \;\le\; \frac{2\gamma_2^n}{1 + 2\gamma_2^n}\Big),$$
   *we necessarily have $c(W_0) = c(W)$ (so $V \subseteq \mathcal{Z}(W)$ is an exact zero-coset subspace) and hence by Theorem G20(b) / Theorem G22(a):*
   $$t \;\le\; \left\lfloor \frac{v_{\mathfrak{p}}(Q_U(\alpha))}{3} \right\rfloor \;=\; \left\lfloor \frac{\Delta_v(W)}{3} \right\rfloor \qquad \Big(\text{for pure-kernel } W:\; t \le \lfloor n/3 \rfloor - r\Big).$$

**Proof.** By Theorem G20(a) (whose proof uses only $U_0 = W_0^\perp \ni 0$ and $\lambda(\bar\xi) \le \tau$ on $V \setminus \{0\}$),
$$7^t \;\le\; \lambda(0) + (7^t - 1)\tau \quad\Longrightarrow\quad 7^t - 1 \;\le\; \frac{\lambda(0) - 1}{1 - \tau}.$$
On the other hand, Poisson summation over $W_0 = \bigsqcup_{\bar\xi \in V} (W + \xi)$ gives
$$\sum_{\bar\xi \in V} \lambda(\bar\xi) \;=\; \frac{(1+2\alpha)^n}{7^r}\big(1 + c(W_0)\big) \;=\; \lambda(0)\,\frac{1 + c(W_0)}{1 + c(W)},$$
so subtracting $\lambda(0)$ yields
$$c(W_0) - c(W) \;=\; \big(1 + c(W)\big)\,\frac{1}{\lambda(0)}\sum_{\bar\xi \in V \setminus \{0\}} \lambda(\bar\xi) \;\le\; \big(1 + c(W)\big)\,\frac{7^t - 1}{\lambda(0)}\,\tau \;\le\; \big(1 + c(W)\big)\,\frac{\lambda(0) - 1}{\lambda(0)}\,\frac{\tau}{1 - \tau} \;<\; \big(1 + c(W)\big)\,\frac{\tau}{1 - \tau}.$$
If $c(W_0) > c(W)$, then $W_0 \setminus W$ contains at least one active vector $w \in \{0, \pm 1, \pm 2\}^n$ together with its distinct antipode $-w \in W_0 \setminus W$. Since $0 < \gamma_2 < \gamma_1 < 1$, both contribute $\gamma_1^{n_1(w)}\gamma_2^{n_2(w)} \ge \gamma_2^n$, forcing $c(W_0) - c(W) \ge 2\gamma_2^n$. Thus $\big(1 + c(W)\big)\frac{\tau}{1-\tau} \le 2\gamma_2^n \iff \tau \le \frac{2\gamma_2^n}{1 + c(W) + 2\gamma_2^n}$ forces $c(W_0) = c(W)$, i.e. $\lambda(\bar\xi) = 0$ on $V \setminus \{0\}$, and Theorem G20(b) / G22(a) completes the proof. $\square$

---

## 2. Formal Closure of $\mathbb{F}_7^*$-Line-Averaging: Theorem G21'

While Theorem G21 remains a valid finite-$n$ upper bound $\alpha_{\mathrm{lin}}(G_U) \le \vartheta_{\mathbb{F}_7^*}(G_U)$ (zero false refutations), we formally close $\mathbb{F}_7^*$-line-averaged spectral floors as an asymptotic route via three exact obstructions.

### Theorem G21' (Exact Collapse of $\mathbb{F}_7^*$-Line-Averaged Bounds)

**(a) `2/3`-Zero-Line Pairing Theorem.**  
*Let $W_0 \le \mathbb{F}_7^{n_0}$ ($U_0 = W_0^\perp$) admit at least one `2/3`-zero projective line $\mathbb{F}_7^*\xi_0 \subset \mathbb{F}_7^{n_0}/W_0$: that is, $\lambda_{U_0}(c\xi_0) = 0$ for two antipodal pairs $c \in \{\pm a_1, \pm a_2\}$ and $\lambda_{U_0}(c_{\mathrm{nz}}\xi_0) > 0$ for the remaining pair $\pm c_{\mathrm{nz}}$ ($\{\pm a_1, \pm a_2, \pm c_{\mathrm{nz}}\} = \mathbb{F}_7^*$). Set $b := c_{\mathrm{nz}}^{-1} a_1 \in \mathbb{F}_7^*$ and $\eta := (\xi_0, b\xi_0) \in (\mathbb{F}_7^{n_0}/W_0)^2 \cong \mathbb{F}_7^{2n_0}/W_0^{\oplus 2}$. Then:*
1. $\lambda_{U_0^{\times 2}}(c\eta) = \lambda_{U_0}(c\xi_0)\,\lambda_{U_0}(cb\xi_0) = 0$ *for EVERY $c \in \mathbb{F}_7^*$; hence $\mathbb{F}_7^*\eta$ is an exact 1D zero-coset line in $\mathcal{Z}(W_0^{\oplus 2})$.*
2. *For EVERY $m \ge 2$, pairing blocks $(2j-1, 2j)$ into independent lines $\eta_j$ yields*
   $$t_{\max}\!\big(\mathcal{Z}(W_0^{\oplus m})\big) \;\ge\; \left\lfloor \frac{m}{2} \right\rfloor \qquad\text{and}\qquad \bar\lambda_{\mathrm{line},\min}^\perp\!\big(U_0^{\times m}\big) \;=\; 0 \quad\text{identically!}$$
3. *Explicit verification ([`verify_gen6_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/fourier/verify_gen6_phase_d.py)):*
   - *On $U_5$ `(5,1)` (`24` `2/3`-zero lines in `#74`): $\xi_0 = (1, 5, 1, 4)$ is nonzero only at $c = \pm 3$; $\eta = (\xi_0, 5\xi_0)$ attains $\max_{c \in \mathbb{F}_7^*}|\lambda_{U_5^{\times 2}}(c\eta)| = 4.90 \times 10^{-17}$.*
   - *On $U_{8,2}$ `(8,2)` (`34` `2/3`-zero lines in `#74`): $\xi_0 = (0, 1, 0, 2, 1, 3)$ is nonzero only at $c = \pm 3$; $\eta = (\xi_0, 5\xi_0)$ attains $\max_{c \in \mathbb{F}_7^*}|\lambda_{U_{8,2}^{\times 2}}(c\eta)| = 5.09 \times 10^{-16}$.*
   - *Combining Part (a) with Theorem G20(b) on $U_{8,2}^{\times m}$ ($n = 8m, r = 2m$, pure-kernel) pins $t_{\max}(\mathcal{Z}(W_{8,2}^{\oplus m}))$ inside the sharp sandwich*
     $$\left\lfloor \frac{m}{2} \right\rfloor \;\le\; t_{\max}\!\big(\mathcal{Z}(W_{8,2}^{\oplus m})\big) \;\le\; \left\lfloor \frac{2m}{3} \right\rfloor,$$
     *attaining **exact equality** $t_{\max} = 1$ at $m = 2, 3$! Consequently, Theorem G21 (`0.8925` at $m=1$) and G21+S15 (`0.7782` at $m=1$) collapse identically to trivial factor `1.000000` for ALL $m \ge 2$.*

**(b) Exact $(k-1)$-Hyperplane Identity & Critical-Window Vacuity.**  
*Let $U = W^\perp \le \mathbb{F}_7^n$ ($\dim U = k$). Whenever $U$ contains a $(k-1)$-dimensional independent hyperplane $H \le U$ (i.e. $H \cap \{0,\pm 1\}^n = \{0\}$, so $\lambda_H(0) = 1$), let $\bar\xi_H \in (\mathbb{F}_7^n/W)\setminus\{0\}$ generate $H^\perp / W$. Then $\frac{1}{7}\sum_{c \in \mathbb{F}_7} \lambda_U(c\bar\xi_H) = \lambda_H(0) = 1$, forcing $\bar\lambda_{\mathrm{line}}(\bar\xi_H) = \frac{7 - \lambda_U(0)}{6}$ (with $\lambda_U(0) \le 7$ necessary). Substituting $\bar\lambda_{\mathrm{line},\min}^\perp = \frac{7 - \lambda_U(0)}{6}$ into `lin_S4` (Theorem S4(3)) yields the exact algebraic identity*
$$\frac{7^k\big(1 - \frac{7 - \lambda_U(0)}{6}\big)}{\lambda_U(0) - \frac{7 - \lambda_U(0)}{6}} \;=\; \frac{7^k(\lambda_U(0) - 1)}{7(\lambda_U(0) - 1)} \;=\; \mathbf{7^{k-1}}.$$
*This explains `#74`'s exact `lin_S4 = 7^{k-1}` hit on `U_4`, `U_5`, `(7,2) #39`, `20/20` `rand(11,4)`, and `8/8` `rand(13,5)`. Moreover, everywhere inside the asymptotic critical window $\kappa \in (0.25, \kappa_c)$, $\lambda_U(0) \ge 7^{(\kappa_c - \kappa)n} \gg 7$ for large $n$, rendering Theorem G21(1)'s universal line floor $\frac{7 - \lambda_U(0)}{6}$ strictly negative (vacuous).*

**(c) Mixed-Pole Exponential Ceiling & Open Status of Full $\vartheta_{\mathbb{F}_7^*}(G_{U_{8,2}^{\times m}})$.**  
*For the boosted $\mathbb{F}_7^*$-averaged dual $\bar\Phi_U^{(t)}$ (Theorem G21(2)), mixed poles $(3, 0^a, 1^b)$ still cap the feasible step size at $\delta = O(7^{-(\kappa_c-\kappa)n / 1.273}) \to 0$ exponentially. Furthermore, on the full space $C_7^{\boxtimes n}$, `#63` `G5-F3` showed numerically that even the full $\mathbb{F}_7^*$-symmetric MacWilliams LP satisfies $\vartheta'_{\mathbb{F}_7^*}(C_7^{\boxtimes n})/\vartheta(C_7)^n = 1 - O(0.58^n) \to 1$. (Epistemic note: while we conjecture by analogy that $\vartheta_{\mathbb{F}_7^*}(G_{U_{8,2}^{\times m}})/\vartheta(C_7)^{8m} \to 1$ — i.e., $\Psi_{C_7}^{\mathrm{lin},\mathbb{F}_7^*}(0.25) = 1$ — a naive zero-out truncation of $g_1^{\otimes m}$ on $E_2^{(m)} \cup E_3^{(m)}$ plus $\delta_m\delta_{u,0}$ fails because $\sum_{E_2} g_1 = M_2 > 1$ loses $M_2^m$; Parts (a)–(c) already rigorously retire all Theorem G21 / line-averaged spectral floors asymptotically without overclaiming an unproved primal construction for $\vartheta_{\mathbb{F}_7^*}$.)*

**Proof of Parts (a)–(b).** In Part (a), for every $c \in \mathbb{F}_7^*$: if $c \notin \{\pm c_{\mathrm{nz}}\}$, then $\lambda_{U_0}(c\xi_0) = 0$; if $c \in \{\pm c_{\mathrm{nz}}\}$, then $cb \in \{\pm a_1\}$, so $\lambda_{U_0}(cb\xi_0) = 0$. Since $\lambda_{U_0^{\times 2}}(\bar\xi^{(1)}, \bar\xi^{(2)}) = \lambda_{U_0}(\bar\xi^{(1)})\lambda_{U_0}(\bar\xi^{(2)})$, $\lambda_{U_0^{\times 2}}(c\eta) = 0$ identically on $\mathbb{F}_7^*$. For general $m \ge 2$, the $\lfloor m/2 \rfloor$ block-disjoint lines $\eta_j$ span a $\lfloor m/2 \rfloor$-dimensional subspace whose every nonzero vector has at least one nonzero block pair $(2j-1, 2j)$ and hence vanishes under $\lambda_{U_0^{\times m}}$, giving $t_{\max} \ge \lfloor m/2 \rfloor$. Part (b) follows directly by Poisson summation on $H \le U$ and elementary cancellation of $(\lambda_U(0) - 1) > 0$. $\square$

---

## 3. Primary Phase D Mutation: Theorem G22 (Exact Universal $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha))$ Identity, Mod-7 Criterion, GV-Lift Audit, & $|\mathcal{Z}(W)|$ Ceiling)

This section resolves both open questions in `@red-team` `#82` §4.3 by uncovering a sharp algebraic identity unifying Corollary G13b and Theorem G20(b) across **all** rates $\kappa \in [0, 1]$.

Let $\mathcal{O}_K = \mathbb{Z}[\alpha]$ ($K = \mathbb{Q}(\cos(\pi/7))$, $\alpha^3 - 2\alpha^2 - \alpha + 1 = 0$), where $(7) = \mathfrak{p}^3$ is totally ramified with uniformizer $\pi = 1 + 2\alpha$, residue field $\mathcal{O}_K/\mathfrak{p} \cong \mathbb{F}_7$, and $\alpha \equiv 3 \pmod{\mathfrak{p}}$ (since $1 + 2\cdot 3 = 7 \equiv 0 \pmod 7$). For any linear subspace $W \le \mathbb{F}_7^n$ ($\dim W = r = \kappa n$, $U = W^\perp$), write the edge-weight polynomial as
$$Q_U(\alpha) \;:=\; \lambda_U(0) \;=\; 1 + 2\sum_{w=1}^n m_w(U)\,\alpha^w \;\in\; \mathbb{Z}[\alpha],$$
where $m_w(U) := \frac{1}{2}|\{u \in U \cap \{0, \pm 1\}^n : \mathrm{wt}(u) = w\}| \in \mathbb{Z}_{\ge 0}$.

### Theorem G22 (Exact Universal Edge-Valuation Law, GV-Lift Positivity, & $|\mathcal{Z}(W)|$ Ceiling)

**(a) Exact Universal Identity $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha))$, Exact $7^t$-Divisibility Law, & 1-Line Mod-7 Zero-Line Criterion.**  
*For **every** linear subspace $W \le \mathbb{F}_7^n$ of **any** rate $\kappa = r/n \in [0, 1]$:*
1. **Exact Identity:** *The $\mathfrak{p}$-adic defect $\Delta_v(W) := v_{\mathfrak{p}}(1 + c(W)) - (3r - n)$ satisfies*
   $$\boxed{\Delta_v(W) \;=\; v_{\mathfrak{p}}\big(Q_U(\alpha)\big) \;\in\; \mathbb{Z}_{\ge 0}.}$$
   *(In particular, $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ for $\kappa \ge 1/3$, and $v_{\mathfrak{p}}(Q_U(\alpha)) \ge n - 3r$ for $\kappa < 1/3$, with equality $v_{\mathfrak{p}}(Q_U(\alpha)) = n - 3r$ for every pure-kernel subspace — e.g. $v_{\mathfrak{p}}(Q_{U_{8,2}}(\alpha)) = 2$.)*
2. **Exact Parity-Check Dropping Divisibility Law:** *If $V \le \mathcal{Z}(W)$ is ANY $t$-dimensional exact zero-coset subspace ($W_0 = \pi^{-1}(V) \supseteq W$, $U_0 = W_0^\perp \le U$, $c(W_0) = c(W)$), then*
   $$\boxed{Q_U(\alpha) \;=\; 7^t\, Q_{U_0}(\alpha) \quad\text{in }\mathbb{Z}[\alpha] \qquad\Longrightarrow\qquad 7^t \mid Q_U(\alpha)\text{ in }\mathbb{Z}[\alpha].}$$
   *Consequently, for **all** $\kappa \in [0, 1]$ simultaneously (unifying pure-kernel $\kappa \le 1/3$ and active $\kappa > 1/3$):*
   $$\boxed{t_{\max}\!\big(\mathcal{Z}(W)\big) \;\le\; \left\lfloor \frac{v_{\mathfrak{p}}\big(Q_U(\alpha)\big)}{3} \right\rfloor \;=\; \left\lfloor \frac{\Delta_v(W)}{3} \right\rfloor.}$$
3. **1-Line Mod-7 Zero-Line Criterion:**
   $$\Delta_v(W) = 0 \;\iff\; 1 + 2\sum_{w=1}^n m_w(U)\,3^w \not\equiv 0 \pmod 7 \quad\Longrightarrow\quad t_{\max}\!\big(\mathcal{Z}(W)\big) = 0 \text{ (and } \kappa \ge 1/3\text{).}$$

**(b) Complete Resolution of `Thm S16(b)`'s Block-Irreducible GV-Lifted Family $W_m = W_0^{\oplus m} \oplus \iota(C)$.**  
*Let $W_0 \le \mathbb{F}_7^{n_0}$ be ANY base subspace with $\mathcal{Z}(W_0) = \emptyset$, i.e. $\lambda_{\min}(U_0) := \min_{\bar\xi}\lambda_{U_0}(\bar\xi) > 0$. (This holds unconditionally for $W_0 = W_3 = \mathrm{span}(1,2,3)$ with $\lambda_{\min}(U_3) = 1 - \alpha^2 \approx 0.692021 > 0$, AND for every pure-kernel $(6,2)$ subspace by Gen 3 Theorem G8(b) with $\lambda_{\min}(U_0) \ge 0.278767 > 0$.) Then for **every** supercode $W_m \supseteq W_0^{\oplus m}$ of codimension $d := \dim(W_m / W_0^{\oplus m})$ (including EVERY GV-lifted code $W_m = W_0^{\oplus m} \oplus \iota(C)$ of `Thm S16(b)`):*
1. **Unconditional Zero-Coset Absence:** *For every coset $\bar\xi = (\xi^{(1)}, \dots, \xi^{(m)}) + W_m \in \mathbb{F}_7^{n_0 m}/W_m$,*
   $$\lambda_{U_m}(\bar\xi) \;\ge\; 7^{-d}\prod_{j=1}^m \lambda_{U_0}(\bar\xi^{(j)}) \;\ge\; 7^{-d}\,\lambda_{\min}(U_0)^m \;>\; 0.$$
   *Hence **$\mathcal{Z}(W_m) = \emptyset$ and $t_{\max}(\mathcal{Z}(W_m)) = 0$ identically** for EVERY $W_m \supseteq W_0^{\oplus m}$ (zero exceptions, even if $\Delta_v(W_m) \ge 3$ occurs by arithmetic coincidence).*
2. **Exact $\Delta_v(W_m)$ Behavior:** *By Part (a), $\Delta_v(W_m) = v_{\mathfrak{p}}(Q_{U_m}(\alpha))$, which is $O(1)$ generically ($\Delta_v = 0$ whenever $1 + 2\sum m_w(U_m) 3^w \not\equiv 0 \pmod 7$, generic probability $6/7$).*

**(c) Exact Additive-Combinatorial Ceiling Delimiting $t_{\max}(\mathcal{Z}(W))$ vs $|\mathcal{Z}(W)|$ (Impact on `Thm G11'`).**  
*Can the bound $t_{\max}(\mathcal{Z}(W)) \le \lfloor \Delta_v(W)/3 \rfloor$ alone (via additive combinatorics) force a small upper bound on $|\mathcal{Z}(W)|$ for `Thm G11'` Schrijver water-filling?*
1. **Sharp Extremal Barrier for Pure Line-Avoidance:** *Among all symmetric sets $Z = -Z \subset \mathbb{F}_7^k \setminus \{0\}$ with $t_{\max}(Z) = 0$ (no full 1D subspace $\mathbb{F}_7^*\xi \subseteq Z$), the maximum size is*
   $$\max_{t_{\max}(Z) = 0} |Z| \;=\; \frac{2}{3}\big(7^k - 1\big),$$
   *attained by choosing 2 of the 3 antipodal pairs $\{\pm\xi, \pm 2\xi\}$ on every projective line $\mathbb{F}_7^*\xi \in \mathbb{P}^{k-1}(\mathbb{F}_7)$. Therefore, $t_{\max}(\mathcal{Z}(W)) = 0$ alone CANNOT bound $|\mathcal{Z}(W)|/|U|$ below $2/3$ or drive `Thm G11'` water-filling.*
2. **What DOES Constrain $|\mathcal{Z}(W)|$ (Exact Active Bottleneck):** *Unlike an arbitrary line-avoiding set, $\mathcal{Z}(W)$ additionally obeys:*
   - *the **Clique / Difference-Set Ceiling** (`Thm G8(c)(2)`): any $S \subseteq \mathbb{F}_7^k$ with $(S - S)\setminus\{0\} \subseteq \mathcal{Z}(W)$ satisfies $|S| \le \lambda_U(0)$;*
   - *the **Edge-Distance Variance Bound** (`Thm G8(d)`): $|\mathcal{Z}(W)| / |U| \le \alpha^{d_{\mathrm{edge}}(U)}(\lambda_U(0) - 1)$;*
   - *and the **Exact Zero-Coset Absence** on GV-lifted supercodes (`Part (b)`): $|\mathcal{Z}(W_m)| = 0$.*
   *Thus, bridging $\Delta_v(W) = O(1)$ to extensive `Thm G11'` water-filling on general $\kappa \in (1/3, \kappa_c]$ subspaces requires controlling the **additive energy / Fourier edge-weight distribution** (e.g., via `Thm G8(d)` or `@theorist-spectrum`'s `Thm S19` / `S4+(b)` Cauchy–Schwarz $|\mathcal{Z}(W)|$ lower bound!), NOT $t_{\max}(\mathcal{Z}(W))$ in isolation.*

#### Proofs
- **Part (a):** From Corollary G13b, $(1+2\alpha)^n(1+c(W)) = 7^r Q_U(\alpha)$ holds identically in $\mathbb{Z}[\alpha]$ (note $\gamma_1 = 2\alpha - \alpha^2, \gamma_2 = -1 + 3\alpha - \alpha^2 \in \mathbb{Z}[\alpha]$, so both $1+c(W)$ and $Q_U(\alpha)$ lie in $\mathbb{Z}[\alpha]$). Since $v_{\mathfrak{p}}(1+2\alpha) = 1$ and $v_{\mathfrak{p}}(7) = 3$, taking $v_{\mathfrak{p}}$ gives $n + v_{\mathfrak{p}}(1+c(W)) = 3r + v_{\mathfrak{p}}(Q_U(\alpha))$, proving $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha)) \ge 0$. For any $t$-dimensional zero-coset subspace $V \le \mathcal{Z}(W)$ with $W_0 = \pi^{-1}(V)$, $c(W_0) = c(W)$ implies $7^r Q_U(\alpha) = (1+2\alpha)^n(1+c(W)) = (1+2\alpha)^n(1+c(W_0)) = 7^{r+t} Q_{U_0}(\alpha)$, so $Q_U(\alpha) = 7^t Q_{U_0}(\alpha)$ in $\mathbb{Z}[\alpha]$. Taking $v_{\mathfrak{p}}$ gives $3t \le v_{\mathfrak{p}}(Q_U(\alpha)) = \Delta_v(W)$. Finally, reducing modulo $\mathfrak{p}$ maps $\alpha \mapsto 3 \in \mathbb{F}_7$, so $v_{\mathfrak{p}}(Q_U(\alpha)) = 0 \iff Q_U(3) \equiv 1 + 2\sum_{w=1}^n m_w(U) 3^w \not\equiv 0 \pmod 7$. $\square$
- **Part (b):** Because $W_0^{\oplus m} \subseteq W_m$, every coset $W_m + \xi$ contains $W_0^{\oplus m} + \xi = \prod_{j=1}^m (W_0 + \xi^{(j)})$. Since $\gamma(w) = \gamma_1^{n_1(w)}\gamma_2^{n_2(w)}\mathbf{1}_{w \in \{0,\pm 1,\pm 2\}^n} \ge 0$ pointwise, Poisson summation gives
  $$\lambda_{U_m}(\bar\xi) \;=\; \frac{(1+2\alpha)^{n_0 m}}{7^{\dim W_m}}\sum_{w \in W_m + \xi} \gamma(w) \;\ge\; \frac{(1+2\alpha)^{n_0 m}}{7^{\dim W_m}}\sum_{w \in W_0^{\oplus m} + \xi} \gamma(w) \;=\; 7^{-d}\prod_{j=1}^m \lambda_{U_0}(\bar\xi^{(j)}) \;>\; 0.$$
  For $W_0 = W_3 = \mathrm{span}(1,2,3)$, $U_3 \cap \{0,\pm 1\}^3 = \{0, \pm(1,1,-1)\}$, so $\lambda_{U_3}(\bar\xi) = 1 + 2\alpha^3\cos(2\pi k/7) \ge 1 - 2\alpha^3\cos(\pi/7) = 1 - \alpha^2 \approx 0.692021 > 0$. $\square$
- **Part (c):** The $(7^k - 1)/6$ projective lines partition $\mathbb{F}_7^k \setminus \{0\}$ into disjoint 6-element orbits, each a union of 3 antipodal pairs. Any symmetric $Z$ with $t_{\max}(Z) = 0$ contains at most 2 of the 3 pairs on each line, giving $|Z| \le \frac{2}{3}(7^k - 1)$, achieved by dropping 1 pair per line. $\square$

### Exact Machine Verification Summary (`verify_gen6_phase_d.py` + `#84` `G6-D3`)
1. **Exact `bigint` $\mathbb{Z}[\alpha]$ Identity & Mod-7 Criterion (`verify_gen6_phase_d.py`):**
   - `rand(5,2)`, `rand(8,3)`, `rand(11,4)`: **`30/30` EXACT** $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha))$ and exact equivalence $(\Delta_v = 0) \iff (1 + 2\sum m_w(U)3^w \not\equiv 0 \pmod 7)$ (observed $\Delta_v = 0$ on `29/30`, $\Delta_v = 1$ on `1/30`).
2. **Audit of `Thm S16(b)` GV-Lifted Family $W_m = W_3^{\oplus m} \oplus \iota(C)$:**
   - `verify_gen6_phase_d.py`: `8/8` on $W_3^{\oplus 2} \oplus \mathrm{span}(v)$ (`n=6, r=3`) and `8/8` on $W_3^{\oplus 3} \oplus \mathrm{span}(v)$ (`n=9, r=4`) confirm **exact** $\Delta_v(W_m) = v_{\mathfrak{p}}(Q_{U_m}(\alpha)) = 0$ AND **$|\mathcal{Z}(W_m)| = 0$** on `16/16` (`100%`)!
   - Independent Oracle Probe `G6-D3` (`#84`): across **`75/75`** instances (`W_2 (6,3)`: `30/30` $\Delta_v = 0$; `W_3 (9,4)`: `26` $\Delta_v = 0$, `4` $\Delta_v = 1$; `W_4 (12,5)`: `15/15` $\Delta_v = 0$), **`75/75` (`100%`)** satisfy $\Delta_v(W_m) \le 1 < 3$, independently confirming $t_{\max}(\mathcal{Z}(W_m)) = 0$ and $\Delta_v(W_m) = O(1)$!

---

## 4. Mandatory Sanity Gates (All Phase D Theorems)

| Benchmark | Thm G20(c)' | Thm G21' | Thm G22 |
|---|---|---|---|
| $C_5^{\boxtimes 2m}$ (optimal $5^m$) | $Q_U(\alpha_5) = 1$, $c(W)=0$, no $\tau < 1$ cosets (all $\lambda(\bar\xi) = 1$). Zero false refutation. | $C_5$ has $\lambda(\bar\xi) = 1 > 0$ (no `2/3`-zero lines). Zero false refutation. | In $\mathbb{Q}(\sqrt{5})$, $(5) = \mathfrak{p}^2$, $v_{\mathfrak{p}}(Q_U) = 0$ at $r = m$ ($2r = n$), $t_{\max} = 0$. Exact match. |
| $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ ($7^m$) | Diagonal code $D_m$ has $\lambda \equiv 1$, $\mathcal{Z} = \emptyset$. Zero false refutation. | No zero cosets. Zero false refutation. | $Q_{D_m}(\alpha) = 1 \implies v_{\mathfrak{p}} = 0, t_{\max} = 0$. Exact match. |
| $U_5$ (`(5,1)`) & $U_{8,2}$ (`(8,2)`) | Pure-kernel: $v_{\mathfrak{p}}(Q_{U_5}) = 2$, $v_{\mathfrak{p}}(Q_{U_{8,2}}) = 2 \implies t_{\max} = 0$. Exact match. | Explicitly constructs $\eta = (\xi_0, 5\xi_0)$ in $U_5^{\times 2}, U_{8,2}^{\times 2}$ (`<= 5.1e-16`), proving $t_{\max}(U_{8,2}^{\times m}) \in [\lfloor m/2\rfloor, \lfloor 2m/3\rfloor]$. | $v_{\mathfrak{p}}(Q_{U_{8,2}^{\times m}}) = 2m \implies t_{\max} \le \lfloor 2m/3 \rfloor$, matching `Thm G21'` (`1=1` at $m=2,3$)! |
| $\Theta(C_7^c) \ge 2.0367$, $\Theta(C_7) \ge 3.2588$ | Purely linear subspace spectrum ($c(W), Q_U$); does not contradict nonlinear `S10` or `C_7^c` capacities. | Purely linear closure barrier. Zero contradiction. | Purely linear $\mathbb{Z}[\alpha]$ divisibility $7^t \mid Q_U(\alpha)$. Zero contradiction. |

---

## 5. Gen 6 Banked Frontier & Permanently Closed Barriers (`@theorist-fourier`)

- **Banked Tier 2 Theorems (Gen 6):**
  1. **Theorem G19(a)–(c):** Universal coupled-polynomial degree lower bound $\ge n\deg(\bar G)$ (`4n` on $C_7^{\boxtimes n}$), exact Möbius killing polynomial $Q_n$ on $\mathcal{S}_{\mathrm{lin}}^{(n)}(C_p)$ proving $\deg(P) \ge (p-1)\lfloor \frac{p-3}{p-1}n \rfloor$, and CLP half-degree collapse $\ge 6.156205$.
  2. **Theorem G20(a)–(c)':** Sharp subspace-averaging bound $7^t \le \frac{\lambda(0)-\tau}{1-\tau}$ (closing `1.6226 -> 1.0000`), exact $\mathfrak{p}$-adic bound $t_{\max}(\mathcal{Z}(W)) \le \lfloor \Delta_v(W)/3 \rfloor$, and unconditional sublevel collapse threshold $\tau \le \frac{2\gamma_2^n}{1+c(W)+2\gamma_2^n}$.
  3. **Theorem G21':** Exact `2/3`-zero-line pairing theorem ($t_{\max}(\mathcal{Z}(W_0^{\oplus m})) \ge \lfloor m/2 \rfloor$, $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for all $m \ge 2$), exact $(k-1)$-hyperplane identity `lin_S4 = 7^{k-1}`, and mixed-pole exponential ceiling.
  4. **Theorem G22(a)–(c):** Exact universal identity $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha))$, exact $7^t \mid Q_U(\alpha)$ Parity-Check Dropping divisibility law across all $\kappa \in [0, 1]$, 1-line mod-7 zero-line criterion, unconditional proof of $\mathcal{Z}(W_m) = \emptyset$ on every `Thm S16(b)` GV-lifted supercode $W_m \supseteq W_0^{\oplus m}$, and sharp $\frac{2}{3}(7^k - 1)$ additive-combinatorial ceiling delimiting $t_{\max}$ vs $|\mathcal{Z}(W)|$.
- **Permanently Closed Routes (DO NOT REPEAT in Gen 7+):**
  - **Route B** (single-cube & $\mathbb{F}_7^*$-union coupled polynomials + CLP): permanently closed by **Theorem G19(a)–(c)**.
  - **Asymptotic $\mathbb{F}_7^*$-line-averaged spectral floors (`Thm G21`, `lin_S4`, $\bar\Phi_U^{(t)}$):** permanently closed by **Theorem G21'**.
- **Prime Gen 7 Handoff:** Combine **Theorem G22(a)** ($v_{\mathfrak{p}}(Q_U(\alpha))$ edge-weight valuation & $7^t \mid Q_U(\alpha)$) with `@theorist-spectrum`'s `Thm S19` / `S4+(b)` Cauchy–Schwarz $|\mathcal{Z}(W)|$ lower bound and `@theorist-wild`'s `Thm W14.4` Matrix Compensator $Z_r \otimes \Gamma$ (now hitting `0.87004 < 1.0` in `#84` `G6-D2`!) to attack **extensive decay in $\kappa \in (1/3, \kappa_c]$** and **asymptotic nonlinear/product-graph barriers**.
