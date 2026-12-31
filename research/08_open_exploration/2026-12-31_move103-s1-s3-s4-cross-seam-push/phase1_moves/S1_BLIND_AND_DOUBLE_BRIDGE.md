# Milestone 2 — S1 `--blind` Rigorous Proof & `OVERLAP_BOUNDARIES` / `DOUBLE.md` Bridge

**Campaign:** Move 103 (`2026-12-31_move103-s1-s3-s4-cross-seam-push`) · **Seam:** S1 (Upper, $\Theta < \vartheta$)  
**Source Baseline:** `a3444cc7d7953dc0a06e4b88ef3ac6c77d73b61e` (`origin/main`)  
**Builds on:** [`OVERLAP_BOUNDARIES.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/OVERLAP_BOUNDARIES.md), [`DOUBLE.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/DOUBLE.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md)  
**Independent Verifier:** [`checks/check_s1_blind_and_double.py`](../checks/check_s1_blind_and_double.py)

---

## 1. Prior-Art Lookup, Broken Assumption & Implication Challenge

### 1.1 Dual Prior-Art Lookup (`AGENTS.md` Rule 2)
- `scripts/atlas_query.py --open-seams` and `--search "hypercontractive OVERLAP_EXCHANGE Model 2A L_u1 DOUBLE"` / `"neighborhood"` / `"overlap"`: hit closed buckets `B27` (uncoupled $k$-deletion), `B53` (localized mixed pair extraction by deletion), `B54`–`B55`, `B90`–`B91`, `B102`, `B174` (fixed-width continuations / adaptive trees / induced suffix trees), `B68`/`B73` (shared intermediate code / exterior boxes), `B101` (small-cut obstruction).
- `scripts/archive_search.py` for `hypercontractive`, `DOUBLE.md`, `OVERLAP_EXCHANGE`, `"Model 2A"`, `L_u1`, `I_367`: traced Move 102 `OVERLAP_BOUNDARIES.md` (`Model 2A` ($P_T$) retiring bare `OVERLAP_EXCHANGE`, conditional `--blind` hypercontractivity $\|S_1\|_{2\to p} \le 1$ via Nelder–Mead) and Move 101 `DOUBLE.md` (`exp(-o(n))` clique-cell extraction vs `(45/49)^d` balanced-cut coloring failure).
- **Broken Assumptions:**
  1. *(Claim A — `--blind`)* Replaces Move 102's `numerical` Nelder–Mead optimization (which left tensorization conditional) with a complete elementary analytic proof of $\|S_1\|_{2\to p} \le 1$ on $C_7$ ($p \in [2, 2.072]$, covering $p=2.02$) and $C_5$ ($p \in [2, 2.220]$, covering $p=2.1$), plus an exact interval-Lipschitz certification of the sharp $C_5$ exponent $p_*(C_5) = \varphi^2$.
  2. *(Claim B — Bridge)* Tests whether combining `--blind` $T^{1/2}$ hypercontractivity ($|A|/\vartheta_7^n \le v^{1+\delta_7}$) with $C_7$-specific $L_{u_1}^{\otimes n}\mathbf{1}_S \ne \mathbf{1}$ non-flatness (`u_1 + u_1^2 \ne 1`) and `DOUBLE.md` balanced cuts / `OVERLAP_BOUNDARIES` ($a \in [0.845 L, L]$) breaks `Model 2A` or forces `DOUBLE.md`'s single-clique-cell target ($M c^{-n/2} e^{-o(n)}$) on saturated $C_7^n$ codes ($\alpha_n < \vartheta_7^n$).

### 1.2 Implication Challenge (`AGENTS.md` Rule 2) & Adversarial Audit
1. **Why $\|S_1\|_{2\to p} \le 1$ alone cannot separate $C_7$ from $C_5$:** Proving $\|S_1\|_{2\to p} \le 1$ upgrades Move 102's conditional neighborhood-density expansion $|A|/\vartheta_q^n \le v^{1+\delta_q}$ to `proved (written, independently reviewed)` and settles $C_5^{\boxtimes 2m}$ unconditionally (`alpha(V) >= |A| v^{-delta_5^*}`). By itself it **cannot** move $\Theta(C_7) < \vartheta_7$ because $C_5$ satisfies the exact same inequality with a *strictly stronger* exponent ($\delta_5^* = \sqrt{5}-2 \approx 0.236068 > \delta_7^* \approx 0.109916$) yet achieves $\Theta(C_5) = \vartheta_5$.
2. **Quantifiers, Normalization & Rate After Costs for the Bridge:**
   - For any separated code $S \subset \mathbb{Z}_7^n$ of size $M$, $w_S := L_{u_1}^{\otimes n}\mathbf{1}_S$ has $\mathbb{E}[w_S] = M/\vartheta_7^n$ and $v := |N[S]|/7^n$.
   - `DOUBLE.md`'s single-clique-cell target requires that every sufficiently long maximum code ($n=2d$, $M = \Theta_7^{2d}$) admit a balanced cut $(X, Y)$ and a clique cell (or $\min(s_X, s_Y) \le k = o(n)$ family) of size $\ge M c^{-d} e^{-o(d)}$ for some fixed $c < \vartheta_7$. If $\Theta_7 = \vartheta_7$, $M c^{-d} = (\vartheta_7^2/c)^d > \vartheta_7^d \ge \alpha(C_7^{\boxtimes d})$ makes any single clique cell of that size impossible.
   - **What each outcome changes:** A valid bridge from $T^{1/2}$ + $L_{u_1}^{\otimes n}\mathbf{1}_S \ne \mathbf{1}$ to `Model 2A` refutation or `DOUBLE.md` would immediately give $\Theta(C_7) < \vartheta_7$. Conversely, an explicit obstruction proves that no argument relying solely on $T^{1/2}$ hypercontractivity, pointwise $w_S \ne \mathbf{1}$, and `OVERLAP_BOUNDARIES` / `DOUBLE.md` cuts can cross `Model 2A`, isolating the exact missing quantitative lemma.
3. **Adversarial Audit (`agy` `gemini-4-neon-low`, fresh `mktemp -d`):** Independently audited Claims A and B. Confirmed: (i) tensorization holds unconditionally for signed $S_1$ via Minkowski's inequality in $L^{p/2}$ ($p \ge 2$); (ii) the $t < 0$ step of the elementary proof requires splitting $0 < -t \le 1$ and $-t \ge 1$ explicitly (repaired in §2.1); (iii) sharp $p_*(C_7) \approx 2.246980$ is proved as a local necessary upper bound while the global elementary proof certifies up to $p = 2.072$; and (iv) our negative bridge verdict stands—hypercontractivity and pointwise $w_S(y) \ne 1$ pull in orthogonal directions and fail to break `Model 2A` or `DOUBLE.md`.

---

## 2. Rigorous Analytic Proof of $\|S_1\|_{2 \to p} \le 1$ (`--blind` Upgraded to `proved`)

Let $q \in \{5, 7\}$, $c_q = \cos(\pi/q)$, $u_1 = \frac{1}{2 c_q}$, $\vartheta_q = \frac{q c_q}{1 + c_q}$, and $T_1 = \frac{\vartheta_q}{q}(I + u_1 A_{C_q})$ acting on $L^2(\mathbb{Z}_q, \mathrm{unif})$ ($\|f\|_r = (\frac{1}{q}\sum_{x\in\mathbb{Z}_q}|f(x)|^r)^{1/r}$).

### 2.1 Spectral Identity & 4-Step Elementary Proof (`proved (written, independently reviewed)`)
1. **Exact spectrum of $T_1$ and $S_1 = T_1^{1/2}$:** On Fourier mode $m \in \{0,\dots,q-1\}$, $\lambda_m(T_1) = \frac{c_q}{1+c_q}(1 + \frac{\cos(2\pi m/q)}{c_q})$. Thus $\lambda_0 = 1$, $\lambda_{(q\pm 1)/2} = 0$, and using $\cos(2\pi/q) = 2c_q^2 - 1$,
   $$\lambda_1(T_1) = \lambda_{q-1}(T_1) = \rho_1(C_q) := \frac{c_q + 2c_q^2 - 1}{1 + c_q} = 2 c_q - 1 = \frac{1}{u_1} - 1,$$
   giving $\rho_1(C_7) \approx 0.80193774$, $\rho_1(C_5) = \frac{\sqrt{5}-1}{2} \approx 0.61803399$, and for $q=7$, $\lambda_2 = \lambda_5 \approx 0.35689587 \in (0, \rho_1)$. Setting $C := 1/\rho_1(C_q)$, every nonzero eigenvalue of $T_1$ on $\mathbf{1}^\perp$ is at most $\rho_1$, so for $f = c\mathbf{1} + g$ ($\mathbb{E}[g]=0$) and $h := S_1 g$ ($\mathbb{E}[h]=0$), $\|g\|_2^2 \ge C \|h\|_2^2$.
2. **Case $c = 0$:** Since $\sum_{x=0}^{q-1} h_x = 0$, Cauchy–Schwarz on $q-1$ terms gives $h_k^2 = (\sum_{x\ne k} h_x)^2 \le (q-1)\sum_{x\ne k} h_x^2$, hence $q h_k^2 \le (q-1)\sum_x h_x^2$, i.e. $\|h\|_\infty \le \sqrt{q-1}\|h\|_2$. For $p > 2$,
   $$\|h\|_p^p = \mathbb{E}[|h|^{p-2} h^2] \le (q-1)^{(p-2)/2} \|h\|_2^p \implies \|S_1 g\|_p \le K \|h\|_2 \le K\sqrt{\rho_1}\|g\|_2, \quad K := (q-1)^{(p-2)/(2p)}.$$
   This is $< \|g\|_2$ whenever $K^2 \rho_1 < 1$ (holds for $C_7$ at $p=2.072$: $0.9209 < 1$; and $C_5$ at $p=2.220$: $0.8407 < 1$).
3. **Case $c = 1$, $s := \|h\|_2 \ge s_0$:** By Minkowski's inequality and $\|h\|_p \le K s$, $\|1+h\|_p \le 1 + K s$. Squaring shows $1 + K s \le (1 + C s^2)^{1/2}$ whenever $(C - K^2) s \ge 2K$, i.e. for all
   $$s \ge s_0 := \frac{2K}{C - K^2} \quad (\text{valid whenever } K^2 < C).$$
4. **Case $c = 1$, $s \le s_0$:** Here $\|h\|_\infty \le R := s_0 \sqrt{q-1}$. We claim that for all $p > 2$ and all $t \in \mathbb{R}$,
   $$|1+t|^p - 1 - p t \le (1+|t|)^p - 1 - p|t|.$$
   For $t \ge 0$ this is an equality. For $t = -u < 0$:
   - If $0 < u \le 1$: $\phi(u) := (1+u)^p - (1-u)^p - 2pu$ has $\phi(0)=0$ and $\phi'(u) = p[(1+u)^{p-1} + (1-u)^{p-1} - 2] > 0$ by strict convexity of $x \mapsto x^{p-1}$ ($p > 2$, midpoint $1$).
   - If $u \ge 1$: $\psi(u) := (u+1)^p - (u-1)^p - 2pu$ has $\psi(1) = 2^p - 2p > 0$ (since $2^2 - 4 = 0$ and $\frac{d}{dp}(2^p - 2p) = 2^p \ln 2 - 2 > 0$ at $p \ge 2$) and $\psi'(u) = p[(u+1)^{p-1} - (u-1)^{p-1} - 2] > 0$ (strictly increasing in $u$ with $\psi'(1) = p(2^{p-1} - 2) > 0$).
   Next, for $t \ne 0$ and $p > 2$, Taylor's integral remainder gives
   $$\frac{(1+|t|)^p - 1 - p|t|}{t^2} = p(p-1)\int_0^1 (1-v)(1+|t|v)^{p-2}\,dv \le \frac{(1+R)^p - 1 - pR}{R^2} =: A(R) \quad (\forall |t| \le R),$$
   since the integrand increases strictly in $|t|$. Averaging over $h$ ($\mathbb{E}[h]=0$) and applying Bernoulli's inequality $(1 + C s^2)^{p/2} \ge 1 + \frac{p}{2} C s^2$ ($p/2 > 1$) yields $\mathbb{E}|1+h|^p \le 1 + A(R) s^2 \le (1 + C s^2)^{p/2}$ whenever
   $$A(R) \le \frac{p}{2} C = \frac{p}{2\rho_1(C_q)}.$$
   **Exact check (`checks/check_s1_blind_and_double.py`):**
   - $C_7$, $p = 2.02$ ($\delta_7 = 1/101$): $s_0 = 8.8083$, $R = 21.5759$, $A(R) = 1.06950 \le 1.25945 = \frac{p}{2\rho_1}$. Holds analytically up to **$p = 2.072$** ($\delta_7 = 0.034749$, $A(R) = 1.29078 \le 1.29187$).
   - $C_5$, $p = 2.10$ ($\delta_5 = 1/21$): $s_0 = 3.7598$, $R = 7.5196$, $A(R) = 1.29339 \le 1.69894 = \frac{p}{2\rho_1}$. Holds analytically up to **$p = 2.220$** ($\delta_5 = 0.099099$, $A(R) = 1.79285 \le 1.79602$).

### 2.2 Tensorization (Signed $S_1$) & Sharp Thresholds $p_*(C_5), p_*(C_7)$
1. **Unconditional Tensorization (`proved (written, independently reviewed)`):** Even though $S_1$ has negative entries (e.g. $(S_1)_{0,2}(C_5) < 0$), for $p \ge 2$ ($p/2 \ge 1$) Minkowski's integral inequality on $|g(x,y)|^2 \ge 0$ (`g(x,y) = (S_1 f(x,.))(y)`) gives $\|S\|_{2\to p} \le \|S_1\|_{2\to p}^n \le 1$ for all $n \ge 1$. Since $T \mathbf{1} = \mathbf{1}$ and $\mathrm{supp}(T\mathbf{1}_A) \subseteq V = N[A]$ ($v = |V|/q^n$), duality $\|S\|_{p'\to 2} = \|S\|_{2\to p} \le 1$ yields unconditionally for all $n \ge 1$ and nonempty separated $A$:
   $$\frac{|A|}{q^n} = \langle \mathbf{1}_V, T\mathbf{1}_A\rangle_\mu = \langle S\mathbf{1}_V, S\mathbf{1}_A\rangle_\mu \le \|S\mathbf{1}_V\|_2 \|S\mathbf{1}_A\|_2 \le v^{1/p'}\left(\frac{\vartheta_q}{q}\right)^{n/2}\left(\frac{|A|}{q^n}\right)^{1/2} \implies \frac{|A|}{\vartheta_q^n} \le v^{1+\delta_q},$$
   with $\delta_q = 1 - 2/p$. In particular, $C_5^{\boxtimes 2m}$ satisfies $\alpha(V) \ge |A| v^{-\delta_5}$ unconditionally (`proved (written, independently reviewed)`).
2. **Exact Necessary Upper Bound $p_*(C_q) \le \frac{1}{1-u_1(C_q)}$ (`proved (written, independently reviewed)`):** Expanding $\|\mathbf{1} + \varepsilon S_1 v\|_p^2 \le \|\mathbf{1} + \varepsilon v\|_2^2$ on the $\rho_1$-eigenfunction $w(x) = \sqrt{2}\cos(2\pi x/q - \phi)$ ($\mathbb{E}[w^3]=0$, $\mathbb{E}[w^4]=3/2$ since $3, 4 \not\equiv 0 \pmod q$ for $q \in \{5,7\}$) forces $(p-1)\rho_1 \le 1$, i.e.
   $$p_*(C_q) \le 1 + \frac{1}{\rho_1(C_q)} = \frac{1}{1 - u_1(C_q)}, \qquad \delta_q^* \le 2u_1(C_q) - 1 = \frac{q}{\vartheta_q} - 2,$$
   with strict negative $\varepsilon^4$ coefficient $-\frac{(p-1)(p-2)(p^2-2p+3)}{8} < 0$ at $p = p_*$.
   - **$C_5$ Sharp Certification (`proved (written)` for $r \in [0, 1]$ and $r \ge 7$; `computer-assisted (Lipschitz float64 grid)` on $[1, 7] \times [0, 2\pi/5]$):** At $p_*(C_5) = \varphi^2 = \frac{3+\sqrt{5}}{2} \approx 2.61803399$ ($\delta_5^* = \sqrt{5}-2 \approx 0.23606798$), every $h = S_1 g$ has the 2-parameter form $r\cos(2\pi x/5 - \phi)$ with $\|g\|_2^2 = \frac{r^2}{2\rho_1}$ and $\mathbb{E}[h^3] = 0$. For $r \in [0, 1]$, $(1+t)^{p_*}$ has 4th derivative $< 0$ on $t > -1$, so $\mathbb{E}|1+h|^{p_*} \le 1 + \frac{p_*(p_*-1)}{4}r^2 \le (1 + \frac{C_5}{2}r^2)^{p_*/2}$ holds analytically (`proved (written)`); for $r \ge 7$, Minkowski + $\|\cos\|_{L^{p_*}} \le 2^{-1/p_*}$ closes analytically (`proved (written)`); and on $[1, 7] \times [0, 2\pi/5]$ an explicit Lipschitz-certified `float64` grid (`computer-assisted (Lipschitz float64 grid)`) establishes $\max(\mathbb{E}|1+r\cos|^{p_*} - (1+\frac{C_5}{2}r^2)^{p_*/2}) + \mathrm{Lip}_{\mathrm{err}} = -0.053492 < 0$.
   - **$C_7$ Sharp Exponent (`numerical` beyond $2.072$):** $p_*(C_7) \le \frac{1}{1-u_1(C_7)} \approx 2.24697960$ ($\delta_7^* \le 2u_1 - 1 = \overline{\vartheta}_7 - 2 \approx 0.10991626$); multi-start optimization attains $\|S_1\|_{2\to p_*} = 1.0000000000$.

---

## 3. Bridging Past `Model 2A` & `DOUBLE.md` — Pointwise Non-Flatness & Exact Obstruction

### 3.1 Pointwise $L_{u_1}$ Non-Flatness & Exact Spectral Identity (`proved (written)`)
For any independent set $S \subset \mathbb{Z}_q^n$, define $w_S := L_{u_1}^{\otimes n}\mathbf{1}_S = (q/\vartheta_q)^n T\mathbf{1}_S$. Then $w_S \ge 0$, $\mathrm{supp}(w_S) = N[S]$, $w_S(x) = 1$ on $S$, $\mathbb{E}[w_S] = |S|/\vartheta_q^n$, and:
1. **Exact $T^+$-Identity & Hypercontractive Moment Bound (`proved (written)`):** Taking $f = (q/\vartheta_q)^n \mathbf{1}_S - \mathbf{1}$ gives $T f = w_S - \mathbf{1}$ and
   $$\|w_S - \mathbf{1}\|_{T^+}^2 = \langle f, T f\rangle_\mu = 1 - \frac{|S|}{\vartheta_q^n}, \qquad \|w_S\|_p = \left(\frac{q}{\vartheta_q}\right)^n \|S(S\mathbf{1}_S)\|_p \le \left(\frac{|S|}{\vartheta_q^n}\right)^{1/2} \quad (\forall p \text{ with } \|S_1\|_{2\to p}\le 1).$$
2. **Pointwise Galois Zero-Avoidance on $C_7^n$ (`proved (written)`):** For $q = 7$, $u_1$ has degree-3 irreducible minimal polynomial $x^3 - 2x^2 - x + 1 = 0$ over $\mathbb{Q}$, with Galois conjugates $u_1 \approx 0.554958$, $u_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.246980 > 1$, $u_3 \approx -0.801938$. For every $y \notin S$, $w_S(y) = \sum_{k=1}^n c_k(y) u_1^k$ with $c_k(y) \in \mathbb{Z}_{\ge 0}$. If $w_S(y) = 1$ (with $y \in N[S]\setminus S$, so some $c_{k_0} \ge 1$), Galois conjugation gives $\sum_{k=1}^n c_k(y) u_2^k = 1$, impossible since every term is $\ge 0$ and $c_{k_0} u_2^{k_0} \ge u_2 > 1$. Hence **$w_S(y) \ne 1$ pointwise for every $y \notin S$ and all $n \ge 1$** (contrasting `C_5^4` KF where $w_S \equiv 1$ identically).

### 3.2 Calibration Quartet & Finite Saturated Witnesses (`computer-assisted (exact arithmetic)`)
Verified independently in `checks/check_s1_blind_and_double.py`:

| Witness | $q, d$ | $\|S\|$ | $\|S\|/\vartheta_q^d$ | $v = |N[S]|/q^d$ | $\mathrm{Var}(w_S)/\mathbb{E}[w_S]^2$ | $\min_{y\notin S}|w_S(y)-1|$ | Balanced-cut max cell (min/max) vs $(2/q)^{\lfloor d/2\rfloor}\|S\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_5^4` KF** | $5, 4$ | $25$ | $1.0000$ | $1.00000$ | $0.0000$ ($w_S \equiv 1$) | $0$ (`w_S = 1` everywhere) | $4 / 5$ vs $4.00$ |
| **`I_33`** | $7, 3$ | $33$ | $0.9037$ | $1.00000$ | $0.0262$ | $0.008361$ | $10 / 10$ vs $9.43$ |
| **`I_108`** | $7, 4$ | $108$ | $0.8914$ | $1.00000$ | $0.0253$ | $0.008361$ | $9 / 10$ vs $8.82$ |
| **`I_367`** | $7, 5$ | $367$ | $0.9131$ | $1.00000$ | **$0.0121$** | **$0.002065$** | **$31 / 31$** vs $29.96$ |

- **Calibration Quartet (`W32.3`, `C_5`, `G_27`):** `calibration_suite.run_selftest()` passes; `--blind` is a single-graph density expansion bound (not a $\Delta(\mathcal{G})$ multiplicative upper bound), so it does not violate `W32.3`; $C_5$ passes unconditionally ($\delta_5^* = \sqrt{5}-2$, `C_5^4` KF has $w_S \equiv 1$); on $G_{27}$, $T_1 = \frac{1}{3}(I + \frac{1}{5}A_{G_{27}})$ has eigenvalues $(1^1, (2/5)^{20}, 0^6)$ ($\rho_1 = 2/5$), and any $7^n$ code has $|S|/\vartheta_{27}^n = (7/9)^n \to 0$.

### 3.3 Why Hypercontractivity + $w_S \ne 1$ Does Not Break `Model 2A` or Close `DOUBLE.md` (`proved (written)` Obstruction)
Combining `--blind` $T^{1/2}$ hypercontractivity, pointwise $w_S(y) \ne 1$, and `OVERLAP_BOUNDARIES` / `DOUBLE.md` balanced cuts **still fails** to break `Model 2A` or force `DOUBLE.md`'s single-clique-cell target ($M c^{-n/2} e^{-o(n)}$, $c < \vartheta_7$):

1. **`Model 2A` Immunity (`OVERLAP_BOUNDARIES`):** At $R = \vartheta_7$, `Model 2A` places $a = L = \vartheta_7^m e^{-o(m)}$ and $D, E, C$ of sizes $(R-2)L \approx 1.318 L, (R-2)^2 L \approx 1.736 L$ (each endpoint-split into components $\le L \le \vartheta_7^m$). When $v = |N[A]|/7^m = 1 - o(1)$ (already $v = 1.00000$ on `I_33, I_108, I_367`), $|A|/\vartheta_7^m \le v^{1+\delta_7}$ imposes zero tension at any $\delta_7 > 0$. Moreover, $C_5^{2m}$ actually realizes `Model 2A` at $R_5 = \sqrt{5}$ while satisfying $\|S_1\|_{2\to p_*} \le 1$ with $\delta_5^* > \delta_7^*$.
2. **`DOUBLE.md` Single-Clique-Cell & `(45/49)^d` Obstruction:**
   - For any single clique cell $A = S \cap (K_X \times \mathbb{Z}_7^d)$ on a balanced cut $(X, Y)$ ($n=2d$), $N[K_X]$ in $C_7^{\boxtimes d}$ has size $4^d$, so $v(A) \le (4/7)^d$. Applying `--blind` hypercontractivity yields only
     $$|A| \le \vartheta_7^{2d}\left(\frac{4}{7}\right)^{d(1+\delta_7^*)} \approx 5.9144^d \gg \vartheta_7^d \quad (\text{and } \approx 6.1685^d \text{ at proved } \delta_7 = 0.034749),$$
     which is strictly looser than the trivial Lovász clique-cell bound $|A| \le \alpha(C_7^{\boxtimes d}) \le \vartheta_7^d$.
   - Conversely, on `I_367` ($d=5$), balanced-cut clique cells stay nearly flat at `31` vs uniform average $(2/7)^2 \cdot 367 = 29.96$, and `DOUBLE.md`'s `(45/49)^d` random insertion $S' = (S\setminus\text{conflicts}) \cup P$ satisfies **both** unconditional hypercontractivity and pointwise $w_{S'}(y) \ne 1$ ($y \notin S'$) while retaining $(1-(45/49)^d)|S|$ words and forcing $\chi(D) \ge (7/2)^d e^{-o(d)}$ on every balanced cut.
3. **Orthogonality of $w_S$ Bounds & Cross-Pollination with S1 $\leftrightarrow$ Track M:**
   - The moment bound $\|w_S\|_p \le (|S|/\vartheta_7^n)^{1/2}$ is extremized by $w_S \equiv 1$ and cannot lower-bound $\|w_S - \mathbf{1}\|_2$; meanwhile the Galois norm bound $|w_S(y) - 1| \ge (1+2u_2)^{-2n}$ decays exponentially in $n$, matching `I_367`'s shrinking relative variance (`0.0262 -> 0.0253 -> 0.0121`) and `min |w_S(y)-1|` (`0.00836 -> 0.00206`).
   - *(Cross-pollination with M1 `Track M`:)* Similarly, $\|S_1\|_{2\to p} \le 1$ and $w_S(y) \ne 1$ give no lower bound on $p^\top M_{d,k} p$ or mixed-mode coupling $\mathcal{C}_{d,k}(p)$, since $C_5$ satisfies stronger hypercontractivity ($\delta_5^* > \delta_7^*$) yet `C_5^4` KF achieves $\mathcal{C}_{4,2} = -4/125$ on $p^\top M_{4,2} p = \vartheta_5^{-4}$.

**First Missing Implication (`open`):** Either establish a **macroscopic** lower bound $\mathbb{E}[(w_S - \mathbf{1})^2] \ge \Omega(1)$ / bounded-conjugate-norm anti-concentration on saturated $C_7^n$ codes, or replace the 2-point PSD operator $T_1$ with a genuinely **non-spectral / multi-point** invariant that `Model 2A` and `C_5^4` KF cannot satisfy.
