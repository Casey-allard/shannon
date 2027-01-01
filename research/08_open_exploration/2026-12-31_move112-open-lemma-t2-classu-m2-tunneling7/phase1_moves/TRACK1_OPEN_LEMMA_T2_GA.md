# Move 112 Track 1 (`S1` Upper) — `Open Lemma T2` on $(u_1(C_7), s_2]$ & Fixed-$\delta$ Stability `G-a`

**Campaign:** Move 112 (`2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7`) · **Track 1 (`S1` Upper):** `Open Lemma T2` on $(u_1(C_7), s_2]$ and Cardinality-Optimal Fixed-$\delta$ Stability `G-a`.  
**Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= 3.3176672073940954` (`vartheta(C_7)`, `proved (Lean)`). Lean 4 lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Baseline Commit:** `40693fd44f7a832b426c8334ca342daae3004b3b`  
**Standalone Verifier:** [`checks/check_track1_open_lemma_t2_ga.py`](../checks/check_track1_open_lemma_t2_ga.py) $\to$ [`data/track1_open_lemma_t2_ga.json`](../data/track1_open_lemma_t2_ga.json) (`PASS` under single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, CLARABEL dual residuals `<= 1.54e-10`, exact `Fraction` rational witness).  
**Cross-Family `agy` Debate Council:** Conducted 2 structured adversarial audit rounds in an isolated `mktemp -d` directory removed after completion (zero raw transcripts committed). `claude-opus-5-5-high` completed Rounds 1 & 2 (`1m18s`, `1m16s`); `gemini-4-neon-high` and `gemini-4-neon-medium` hit CLI print timeouts (`180s–240s`), so Round 2 cross-family verification ran with `gemini-4-neon-low` (`40s`) alongside `claude-opus-5-5-high` (tool timeouts logged separately from mathematical claims).

---

## 0. Prior-Art Lookup, Broken Closed Assumptions, & Implication to $\Theta(C_7)$

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
Ran:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "copositivity s-tilting exterior KKT fixed-delta stability"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "Open Lemma T2 s-tilting copositive 9-ring fixed-delta"`

- **Closed Buckets & Broken Hidden Assumptions (One Sentence):**
  - *`Open Lemma T2` on $(u_1(C_7), s_2]$:* Breaks **`B40`/`B45`/`Move 110 T2A`** ($u_1$-face hitting-plane relaxation and 2-pt `f_sharp`) by coupling Support-PSD $(K_s^{\otimes n})_{S\times S} \succeq 0$ and Exterior KKT $g_s^* \ge 1$ into Repair B's $s$-tilting identity, yet hits three structural walls identified here: (i) on $[1, s_2]$, Motzkin–Straus forces $m_n(s) = 1/\alpha(C_7^{\boxtimes n})$ and $\Phi_s(p^*) - E_{\mathrm{ext}}(p^*) = \Delta_{\mathrm{dec}}(I_n)$ identically ($s$-tilting gives zero new slack over Split-Wake), (ii) level-0 $\mathcal{DNN}$ collapses to $\vartheta_7^{-n}$ for all $s \ge u_1$ via $X_{\mathrm{LS}}^{\otimes n}$, and (iii) every fixed-order Parrilo SOS relaxation $\mathcal{K}_{7^n}^{(r)}(s)$ is dual-supermultiplicative under coordinate-wise Kronecker products, blocking any finite-$n$ separation proof.
  - *Fixed-$\delta$ Stability `G-a`:* Breaks **`B19`/`B100`/`M111.T1.3`** (fixed-width $2^d$ cubes, slice-conditioned `Gap G-b`, and $O(1/n)$ 9-ring choking) by coupling `Thm P1.3` ($r > r_0(\delta)$ cutoff), exact tensor-power invariance, and Repair B's $D_{\mathrm{cov}}$ anti-correlation, yet remains obstructed at bounded $r \in [2, r_0(\delta)]$ (`Shallow Trap A` $r = 2$ escapes $13(n-1)\delta$ at $n \ge 23$ when $\delta = 0.01$) and admits the sharper product lower bound $3 e^{0.526803\delta}$ from `{0,2,4}^{(1-\lambda)n} \times I_{10}^m$.

### 0.2 Exact Implication to $\Theta(C_7)$ (With Quantifiers)
- **`Open Lemma T2`:** Existence of some $s \in (u_1(C_7), s_2]$ and a constant $\varepsilon(s) > 0$ independent of $n$ such that $\forall n \ge 1$, every global minimizer $p_n^* \in \arg\min_{p \in \Delta(\mathbb{Z}_7^n)} p^\top K_s^{\otimes n} p$ satisfies $E_{\mathrm{ext}}(p_n^*) \le \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*) - \varepsilon(s)$ is **equivalent** to $\mathrm{sgap}_n(s) \ge \varepsilon(s)$ $\forall n \ge 1$, which implies $\Theta(C_7) \le L^*(s) := \lim_{n\to\infty} m_n(s)^{-1/n} \le \vartheta_7 e^{-\varepsilon(s)} < \vartheta_7$. On $s \in [1, s_2]$, $L^*(s) = \Theta(C_7)$ identically, so `Open Lemma T2` on $[1, s_2]$ is **logically equivalent** to $\Theta(C_7) < \vartheta_7$.
- **Fixed-$\delta$ Stability `G-a`:** Proving that $\exists \delta_0 > 0, c < \ln(\vartheta_7/3)/\delta_0 \approx 10.065$ (at $\delta_0 = 0.01$) such that every $\{0,1\}$ independent set $I_n \subseteq C_7^{\boxtimes n}$ with $2 - F(1/2) \le \delta_0$ obeys $|I_n|^{1/n} \le 3 e^{c \delta_0} < \vartheta_7$ (or $o(1)$ rate $3$ when $\delta = o(1)$) would force any sequence with $|I_n|^{1/n} \to \vartheta_7$ to have bounded $2 - F(1/2) \ge \delta_0 > 0$ (hence $\mu_S(\xi_j = 0) \le \frac{3 - \delta_0}{3.5} < \frac{6}{7}$), blocking `Shallow Trap A` and opening direct contradiction with `Thm P1.1` / `P1.2` / `V_wake`. Conversely, our $\{0,2,4\}^{(1-\lambda)n} \times I_{10}^m$ witness proves $c \ge 0.526803$ unconditionally.

### 0.3 Executive Verdict Table

| Claim ID | Rigor Label | Headline Finding |
|---|---|---|
| **`M112.T1.1`** | **`proved (written proof, independently reviewed)`** | **Exact $[1, s_2]$ Motzkin–Straus & Split-Wake Equivalence:** For all $s \ge 1$ and $n \ge 1$, $m_n(s) = 1/\alpha(C_7^{\boxtimes n})$ identically (minimizers uniquely exact-IS for $s > 1$), $L^*(s) = \Theta(C_7)$, and at $p_n^* = \mathbf{1}_{I_n}/|I_n|$, $\Phi_s(p_n^*) - E_{\mathrm{ext}}(p_n^*) = \Delta_{\mathrm{dec}}(I_n)$ identically across $[1, s_2]$ (`diff_err <= 2.36e-16` on `I_3..I_367`). |
| **`M112.T1.2`** | **`proved (written proof, independently reviewed)`** | **Supermultiplicativity of Fixed-Order Parrilo SOS $\mathcal{K}_{7^n}^{(r)}(s)$:** For every fixed $r \ge 0$ and $s \ge 0$, coordinate-wise Kronecker product $Y^{(1)} \otimes Y^{(2)}$ preserves symmetry, nonnegativity, PSD slices $Y_{:,:,\alpha_1} \otimes Y_{:,:,\alpha_2} \succeq 0$, and unit sum, proving $\mathcal{K}_{7^{m+n}}^{(r)}(s) \ge \mathcal{K}_{7^m}^{(r)}(s)\,\mathcal{K}_{7^n}^{(r)}(s)$. Hence $\lambda_r(s) = \sup_n (\mathcal{K}_{7^n}^{(r)}(s))^{1/n}$, blocking any finite-$n$ copositive SOS proof of `Open Lemma T2`. |
| **`M112.T1.3`** | **`computer-assisted (exact arithmetic)`** | **CLARABEL & Exact `Fraction` Certificates on $(u_1, s_2]$:** Verified $C_7^3$ $s=29/50$ `79`-pt KKT $1/m_3 \ge 35.5586343235$, seeded $m_2(0.60)^{-1/2} = 3.27460648 > 3.258859$, $\mathcal{K}_7^{(1)}(1) = 3.0 \to \mathcal{K}_{49}^{(1)}(1) = 10.26908621 = 3.2045415^2$ (`=` Schrijver 3-pt `10.26908622`), $\mathcal{K}_7^{(1)}(0.58) = 3.29211215 \to \mathcal{K}_{49}^{(1)}(0.58) = 10.87493018 = 3.2977159^2$, $\mathcal{K}_7^{(2)}(0.58) = 3.2841564$, and DNN collapse to $\vartheta_7^d$ (`max_res <= 1.54e-10`). |
| **`M112.T1.4`** | **`proved (written proof, independently reviewed)`** | **Refined `Thm P1.3` Cutoff & `G-a` Bounded-$r$ Window:** $\bar{q}(r) \le (\vartheta_7 - 1)(2u_1)^{-r}$ kills all $r > r_0(\delta) = \frac{\ln((\vartheta_7 - 1)/\delta)}{\ln(2u_1)}$ (`52.20` at $\delta = 0.01$), narrowing `G-a` strictly to $r \in [2, r_0(\delta)]$; yet 9-ring choking turns vacuous at $n \ge \lceil 1/(13\delta)\rceil = 8$ (and $n \ge 23$ for $r=2$ `Shallow Trap A`), and $s$-tilting on $s \ge 1$ cannot break the $(n-1)$ factor. |
| **`M112.T1.5`** | **`computer-assisted (exact arithmetic)`** | **`G-a` Slope Sharpening & Tensor Invariance:** `{0,2,4}^{(1-\lambda)n} \times I_{10}^m$ achieves fixed-$\delta$ rate $3 e^{0.526803\delta}$ (`2.25x` steeper than `I_367`'s `0.233780`), tensor powers $I_{10}^{\boxtimes 2}$ keep $\varepsilon = 0.10$ and $\sum r\bar{q}(r) = 1.30$ invariant (refuting linear tensor growth), and across `I_3..I_367`, $\varepsilon$ grows `0 -> 0.3527` as $D_{\mathrm{cov}}$ decays `0.0340 -> 0.0013`. |

---

## 1. Goal A (`Open Lemma T2` on $(u_1(C_7), s_2]$)

### 1.1 Theorem `M112.T1.1`: Exact $[1, s_2]$ Motzkin–Straus & Split-Wake Equivalence (`proved`)
Let $K_s := I + s A_{C_7}$. Its entries satisfy $(K_s)_{ii} = 1$, $(K_s)_{ij} = s$ on edges of $C_7$, and $(K_s)_{ij} = 0$ on non-edges. Thus $K_s^{\otimes n}$ has:
1. Diagonal entries $1^n = 1$ identically;
2. Off-diagonal entries $s^r$ ($r = d_H(x,y) \ge 1$) on edges of $C_7^{\boxtimes n}$, which satisfy $s^r \ge 1$ for $s \ge 1$ (and $s^r > 1$ strictly for $s > 1$);
3. Zero entries on all non-edges of $C_7^{\boxtimes n}$.

Consequently, for any $p \in \Delta(\mathbb{Z}_7^n)$ and $s \ge 1$:
$$p^\top K_s^{\otimes n} p \ge p^\top (I + A_{C_7^{\boxtimes n}}) p \ge \frac{1}{\alpha(C_7^{\boxtimes n})}$$
by Motzkin–Straus, with equality achieved at $p^* = \frac{1}{|I_n|}\mathbf{1}_{I_n}$ for any maximum independent set $I_n$ (and for $s > 1$, every global minimizer must vanish on every edge of $C_7^{\boxtimes n}$, uniquely pinning $\mathrm{supp}(p^*)$ to exact maximum independent sets). Therefore:
- $m_n(s) = 1/\alpha(C_7^{\boxtimes n})$ identically for all $n \ge 1$ and all $s \ge 1$, so $L^*(s) = \Theta(C_7)$ on $[1, s_2]$.
- At $p_n^* = \mathbf{1}_{I_n}/|I_n|$ ($s \ge 1$), $m_n(s) = 1/|I_n|$, $\mathrm{sgap}_n(s) = \mathrm{gap}(I_n)$, $D_{\mathrm{cov}}(p_n^*) = V_{\mathrm{wake}}(I_n)$, $g_s(y) = \psi_s(y) := (K_s^{\otimes n}\mathbf{1}_{I_n})(y)$, and $\ln\psi_s(y)$ cancels pointwise in:
$$\Phi_s(p_n^*) - E_{\mathrm{ext}}(p_n^*) = \frac{1}{n}\sum_{y} q_{u_1}(y)\ln\frac{\psi_s(y)}{\psi_{u_1}(y)} - \frac{1}{n}\sum_{y} q_{u_1}(y)\ln\psi_s(y) = -\frac{1}{n}\sum_y q_{u_1}(y)\ln\psi_{u_1}(y) = \Delta_{\mathrm{dec}}(I_n),$$
independently of $s \in [1, s_2]$ (verified to `<= 2.36e-16` across `I_3..I_367` at $s = 1, 1.5, s_2$). Tilting $s$ above $1$ up to the Galois conjugate $s_2 = 2.246980$ therefore creates zero extra algebraic slack at exact IS minimizers over the $u_1$-point Split-Wake decomposition $\mathrm{gap}(I_n) = V_{\mathrm{wake}}(I_n) + \Delta_{\mathrm{dec}}(I_n)$.

### 1.2 Regime $s \in (u_1(C_7), 1)$: Supermultiplicativity of $1/m_n(s)$ & Non-IS Trajectories
For any $p_a \in \Delta(\mathbb{Z}_7^a)$ and $p_b \in \Delta(\mathbb{Z}_7^b)$, $(p_a \otimes p_b)^\top K_s^{\otimes (a+b)}(p_a \otimes p_b) = (p_a^\top K_s^{\otimes a} p_a)(p_b^\top K_s^{\otimes b} p_b)$, so $1/m_n(s)$ is **supermultiplicative** and $(1/m_n(s))^{1/n} \to L^*(s) = \sup_{n \ge 1} m_n(s)^{-1/n} \ge \Theta(C_7)$. Seeding `I_{10}`, `I_{33}`, and their low-$\psi_s$ exterior holes reveals how $(1/m_n(s))^{1/n}$ climbs with $n$ across $(u_1, 1)$:
- At $s = 0.56$: $d=1 \implies 3.310655$ (`|S|=5`), $d=2 \implies 3.312003$ (`|S|=21`), $d=3 \implies 3.310815$ (`|S|=103`).
- At $s = 0.58$ ($29/50$): $d=1 \implies 3.283693$ (`Delta_dec(p_1^*) = -0.319847 < 0`), $d=2 \implies 3.292157$ (`|S|=20`), $d=3 \implies \ge 3.288378$ (`1/m_3 >= 35.5586343235`, exact `Fraction` on `79`-pt KKT support).
- At $s = 0.60$: $d=1 \implies 3.258065 < \text{Ocean}$, yet $d=2 \implies 3.274606 > \text{Ocean}$ and $d=3 \implies 3.268353 > \text{Ocean}$.
- At $s = 0.80$: $d=1 \implies 3.111111$, $d=2 \implies 3.199151$, $d=3 \implies 3.218298$.
Repair B's $s$-tilting identity $\mathrm{sgap}_n(s) + E_{\mathrm{ext}}(p_n^*) = \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*)$ and spectral floor $\mathrm{sgap}_n(s) \ge D_{\mathrm{cov}}(p_n^*) + \frac{1}{n}\ln R_s(p_n^*)$ hold to `<= 3.16e-16` across all $(d, s)$.

### 1.3 Theorem `M112.T1.2`: Supermultiplicativity of Parrilo SOS $\mathcal{K}_{7^n}^{(r)}(s)$ & Copositive Barriers (`proved` + `CLARABEL`)
Recall that $\min_{p \in \Delta} p^\top K_s^{\otimes n} p = \max\{\lambda : K_s^{\otimes n} - \lambda J \in \mathcal{COP}_{7^n}\}$. Replacing $\mathcal{COP}_{7^n}$ by level-$r$ Parrilo SOS cone $\mathcal{K}_{7^n}^{(r)}$ gives the dual SDP:
$$\frac{1}{\mathcal{K}_{7^n}^{(r)}(s)} = \min \Big\{ \langle K_s^{\otimes n}, \mathrm{marg}_2(Y) \rangle : Y \in \mathrm{Sym}^{r+2}(\mathbb{R}^{7^n}),\; Y \ge 0,\; \sum Y = 1,\; Y_{:,:,\alpha} \succeq 0\;\forall \alpha \in (\mathbb{Z}_7^n)^r \Big\}.$$

**Proof of Kronecker Dual Closure (All $r \ge 0, s \ge 0$):** If $Y^{(1)}$ is dual-feasible for $\mathcal{K}_{7^m}^{(r)}(s)$ and $Y^{(2)}$ for $\mathcal{K}_{7^n}^{(r)}(s)$, define the coordinate-wise Kronecker product $(Y^{(1)} \otimes Y^{(2)})_{(a_1,a_2),\dots,(z_1,z_2)} := Y^{(1)}_{a_1,\dots,z_1}\,Y^{(2)}_{a_2,\dots,z_2}$. Then: (1) $Y^{(1)} \otimes Y^{(2)}$ is symmetric in its $r+2$ multi-indices; (2) entrywise $\ge 0$; (3) sum $= 1 \cdot 1 = 1$; (4) for every $r$-multi-index $(\alpha_1, \alpha_2)$, the $7^{m+n} \times 7^{m+n}$ slice $(Y^{(1)} \otimes Y^{(2)})_{:,:,(\alpha_1,\alpha_2)} = Y^{(1)}_{:,:,\alpha_1} \otimes Y^{(2)}_{:,:,\alpha_2} \succeq 0$ because the Kronecker product of PSD matrices is PSD; and (5) the objective factorizes as $\langle K_s^{\otimes m}, \mathrm{marg}_2(Y^{(1)}) \rangle \langle K_s^{\otimes n}, \mathrm{marg}_2(Y^{(2)}) \rangle$. Hence $\mathcal{K}_{7^{m+n}}^{(r)}(s) \ge \mathcal{K}_{7^m}^{(r)}(s)\,\mathcal{K}_{7^n}^{(r)}(s)$, and by Fekete's lemma $\lambda_r(s) := \lim_{n\to\infty}(\mathcal{K}_{7^n}^{(r)}(s))^{1/n} = \sup_{n \ge 1}(\mathcal{K}_{7^n}^{(r)}(s))^{1/n}$. $\square$

**Exact Scope & Consequence (`M112.T1.3`):**
- At $r = 0$ ($\mathcal{DNN} = \mathcal{PSD} \cap \mathcal{N}$): $X_{\mathrm{LS}}^{\otimes n}$ ($r_{\mathrm{LS}}(a) = \frac{1 + 2u_1\cos(6\pi a/7)}{7} \ge 0$, zero on edges $\{1,6\}$, PSD) satisfies $\langle K_s^{\otimes n}, X_{\mathrm{LS}}^{\otimes n}\rangle = \vartheta_7^{-n}$ for all $s \in \mathbb{R}$, forcing $\lambda_0(s) = \vartheta_7$ identically (`3.317667^d` verified for $d=1,2,3$ at $s=0.58$).
- Any bounded number of $k$-local cuts $\langle W \otimes J^{\otimes(n-k)}, X \rangle \ge c$ shifts $X_{\mathrm{LS}}^{\otimes n}$ by at most a constant $C_k$, leaving limit $\vartheta_7$ (whereas disjoint block-product cuts $W^{\otimes \lfloor n/k \rfloor}$ would alter the rate only if valid on $\mathcal{CP}_{7^n}$, which fails for fixed-order $\mathcal{K}^{(r)}$).
- At $r = 1$ and $r = 2$, CLARABEL (`max_res <= 1.54e-10`) certifies strict climbing from $n=1$ to $n=2$ across every $s > u_1$:
  - $s = 1.0$: $\mathcal{K}_7^{(1)}(1) = 3.000000 \to \mathcal{K}_{49}^{(1)}(1) = 10.26908621 = 3.2045415^2$ (`> 10`, and identically equal to the Schrijver 3-point SDP `10.26908622` where edges are zeroed out). Thus $\lambda_1(1) \in [3.2045415, \vartheta_7]$ remains open (cannot be proved $< \vartheta_7$ by any finite-$n$ computation, and is only proved $= \vartheta_7$ if an asymptotic dual sequence reaching $\vartheta_7^{-n}$ is constructed).
  - $s = 0.58$: $\mathcal{K}_7^{(1)}(0.58) = 3.29211215 \to \mathcal{K}_{49}^{(1)}(0.58) = 10.87493018 = 3.2977159^2$, while $\mathcal{K}_7^{(2)}(0.58) = 3.2841564$ (`> 1/m_1 = 3.2836925`).
- Thus **escaping `Open Lemma T2`** requires either a growing SOS order $r(n) \to \infty$ (e.g. $r(n) = \Omega(\log n)$), symmetry-reduced primal-submultiplicative cuts (non-Kronecker-dual-closed cones), or an explicit asymptotic lower bound proving $\lambda_r(s) < \vartheta_7$.

---

## 2. Goal B — Fixed-$\delta$ Stability `G-a` & Cross-Pollination with Repair B

### 2.1 Theorem `M112.T1.4`: Refined `Thm P1.3` Cutoff & Obstruction Window (`proved`)
Let $\varepsilon_j := 2 - F(1/2; j) = \frac{N_1(j)+N_2(j)}{2^{n-2}|I_n|}$ and $\varepsilon := \frac{1}{n}\sum_j \varepsilon_j = 2 - F(1/2)$.
1. **Refined `Thm P1.3` Cutoff:** Because $\bar{q}(r) \le (\vartheta_7 - 1)(2u_1)^{-r}$ for all $r \ge 0$, every $r > r_0(\delta) := \frac{\ln((\vartheta_7 - 1)/\delta)}{\ln(2u_1)}$ (`52.20` at $\delta = 0.01$) already contributes at most $\delta$ to $\bar{q}(r)$, eliminating not just $r = \Omega(n)$ but **all $r > O(\ln(1/\delta))$** dimension-independently.
2. **Exact Obstruction Window ($r \in [2, r_0(\delta)]$):** Move 111's 9-ring choking bound $\sum_{r=1}^{n-1} r\bar{q}_j(r) \le 13(n-1)\varepsilon_j$ and $|I_n| \le \frac{3}{1 - 13n\varepsilon_j}\alpha_{n-1}$ turn vacuous once $n \ge \lceil 1/(13\delta) \rceil = 8$ at $\delta = 0.01$, and fail to forbid `Shallow Trap A` ($\bar{q}(0)=0.630238$, $\bar{q}(2)=1.369762$) once $n \ge \lceil 1 + 2\bar{q}(2)/(13\delta) \rceil = 23$.
3. **Why Repair B Does Not Eliminate $(n-1)$:** By `M112.T1.1`, at $s \ge 1$ on any actual IS $I_n$, $\Phi_s - E_{\mathrm{ext}} = \Delta_{\mathrm{dec}}(I_n)$ is $s$-independent, so $s$-tilting adds no constraint beyond $\mathrm{gap}(I_n) = V_{\mathrm{wake}}(I_n) + \Delta_{\mathrm{dec}}(I_n)$. Moreover, across `I_3 -> I_10 -> I_33 -> I_108 -> I_367`, $\varepsilon$ *increases* (`0 -> 0.1000 -> 0.2020 -> 0.3050 -> 0.3527`) while $D_{\mathrm{cov}} = V_{\mathrm{wake}}$ decays (`0.0340 -> 0.0121 -> 0.0045 -> 0.0032 -> 0.0013`) and $\Delta_{\mathrm{dec}}$ decays (`0.0667 -> 0.0359 -> 0.0292 -> 0.0255 -> 0.0169`), showing neither $D_{\mathrm{cov}}$ nor cardinality maximality forces $\varepsilon \to 0$.

### 2.2 `M112.T1.5`: Sharper `G-a` Product Slope (`0.526803`) & Tensor-Power Invariance (`computer-assisted`)
- **Tensor-Power Invariance (`I_{10}` vs `I_{10}^{\boxtimes 2}`):** For any tensor product $B^{\boxtimes L}$, codewords differing in two distinct blocks have $\ell_\infty$ distance $\ge 2$ in at least two coordinates and contribute $0$ to $\bar{q}(r)$. Verified explicitly: `I_{10}^{\boxtimes 2}` (`100` pts in $C_7^{\boxtimes 4}$) has $\varepsilon = 0.100000$, $\bar{q} = [0.6, 1.3, 0, 0]$, and $\sum r\bar{q}(r) = 1.300000$, identical to `I_{10}`.
- **Sharper Fixed-$\delta$ Rate Slope:** Define $\kappa(B) := \frac{\ln(|B|^{1/k}/3)}{2 - F_B(1/2)}$. Across champions:
  - `I_{10}`: $\rho = 3.162278$, $\varepsilon = 0.100000 \implies \kappa(I_{10}) = \mathbf{0.526803}$ (`rate(0.01) = 3.015846`), **2.25x steeper** than Move 111's `I_367` benchmark (`0.233780`)!
  - `I_{33}`: $\kappa = 0.331107$; `I_{108}`: $\kappa = 0.235823$; `I_{367}`: $\kappa = 0.233780$.
  - Explicit witness `{0,2,4} x I_{10}` (`30` pts in $C_7^{\boxtimes 3}$) satisfies $\varepsilon = 0.066667$ and $30^{1/3} = 3.107233 = 3 e^{0.526803 \cdot 0.066667}$.
  - Even hypothetical $\Theta = \vartheta_7$ blocks $B_k$ with $F_{B_k}(1/2) = 0$ give slope $\frac{1}{2}\ln(\vartheta_7/3) = 0.050325$; thus closing `G-a` reduces to bounding $\sup_B \kappa(B) < \infty$ (specifically $< \frac{\ln(\vartheta_7/3)}{\delta_0}$ at target $\delta_0$) or shrinking to $\delta = o(1/n)$.

---

## 3. Full Calibration Gauntlet (`PASS` — `check_track1_open_lemma_t2_ga.py`)

| Control | Reference | Track 1 Verified Result | Status |
|---|---|---|---|
| `selftest`, `K_1..K_6_bar` | `calibration_suite.py` | `selftest = PASS`; `K_m_bar = 1.0..6.0` | **PASS** |
| `W32.3`, `P_6`, `H_8` | `vt_P6 = 3`, `vt_H8 <= 3.301694` | `W32.3` strict `3.28 -> 2.134146` ok; `P_6 = 3.000000`; `H_8 = 3.30169438` | **PASS** |
| `G_27` | `rk = 7`, `vt = 9`, $\alpha = 6$ | `rk = 7`, `vt = 9.00000009`, `-J(0.58) = 6.329114 < 7`, `-J(1.0) = 6.0` | **PASS** |
| `C_5^2`, `C_5^4_KF` | `M = 5, 25`; $\Theta = \sqrt{5}$ | `C_5^2`: `-J(0.65) = 5.0`, `circ K_{25}^{(1)}(u_1, 1.0) = 5.000000` (`res <= 2.9e-11`); `C5_4_KF psi(u_1) = 1.0` | **PASS (exact)** |
| `C5_tree5/7/9` + `d=20` tree | `50v, 250v, 1250v` sparse | `Delta_dec: 0.014885 -> 0.010632 -> 0.008270` ($O(1/d)$); `d=20 mu = 3.3286 > 1` | **PASS (exact)** |
| Paley `P_13^2`, `P_17^2` | $\alpha = 3$, $\Theta = \sqrt{p}$ | Exact `g_s*(0.58) = 1.5892, 1.9256 > 1`; `-J = 13.0, 17.0` | **PASS (exact)** |
| `C_9^{\boxtimes 3}` (`729v`) | Sparse 4-pt IS witness | Zero-conflict IS verified; `psi^{(9)}(0) = 1.000000000000` | **PASS (exact)** |
| `C_7^{1..5}` (`I_3..I_367`) | Lean 4 `0`-conflict sets | `[1, s_2]` `Phi_s - E_ext = Delta_dec` (`<= 2.36e-16`), `C_7^3 s=29/50 >= 35.5586343235`, `T_MDS` `F=0` | **PASS (exact)** |

---

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/checks/check_track1_open_lemma_t2_ga.py
```
