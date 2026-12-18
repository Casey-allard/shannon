# Generation 20 Phase D Report (Repair & Mutation) — Track Fourier (`@theorist-fourier`)

**Inputs Addressed:**
- Coordinator Phase B directive (`#322`): $W_r$-restricted / weight-$\ge d_0$ coset exclusion and Schrijver $\vartheta'$-coset positivity beyond `Thm G64(a)`.
- Oracle Phase B verification (`#325`): `G20-F1` (`76/76` `Rand-H` $B < \vartheta$, high-$n$ crossing to $n = 52$, exact 8D `rfftn` Radial LP on `AF12_nt392 = 3.277698`, `AF12_minEc = 3.244049`, `SA12_d5_2 = 3.288204`) and `G20-F2` ($d_0 \in \{0, 2, 3\}$ invariance at $n = 9..12$ + `3/3` $C_5$ Gate `G1` PASS).
- Red-Team Phase A audit (`#326`, [`diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/redteam/diagnosis_fourier.md)): Surgical Patch `F20-2` (`Thm G64(c)` prose on L45), Red-Team w.h.p. variance upgrade to `Thm G63(c)`, and Structural Note `F20-1`.

**Machine Verification:** [`verify_gen20_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/fourier/verify_gen20_phase_d.py) (**`2.64s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero imports from oracle/redteam/other tracks).

---

## 1. Surgical Repairs & Upgrades to Phase A (`Thm G63(c)'` & `Thm G64(c)'`)

### Theorem G63(c)' (W.H.P. Upgrade of Weight-1 Collapse with Exact $\beta$-Range)
Incorporating Red-Team's 2-line Cauchy–Schwarz second-moment bound (`#326`), for **every** $x_0 \neq 0$, **every** rate $R \le R_W^* = \log_7(Z_1) = 0.383701$, and **every** $\beta \in [\alpha_1, 2.094515]$ (with minimum base `0.703305` at $\beta = 1$, $\le 0.775769$ through $\alpha_2 = 2.246980$, and $< 1$ on $[\alpha_1, 17.913825)$, noting $\lim_{\beta\to\infty} \frac{Z_1(1+2\beta^2)}{(1+2\beta)^2} = \frac{Z_1}{2} = 1.054958 > 1$):
$$\mathrm{Var}_H\!\left(\Psi_H^{(\beta)}(x_0 + H)\right) \;\le\; 6\!\left(\frac{7^R(1 + 2\beta^2)}{(1 + 2\beta)^2}\right)^{\!n} \;\le\; 6 \cdot 0.765887^n \;\longrightarrow\; 0$$
*(verified against `N = 600` Monte Carlo `Rand(6,2)` at $\beta = 0.65$: $\mathrm{empVar} = 0.1459 < 6\rho^6 = 0.5292$)*. By Chebyshev, the first-crossing threshold $\beta_*^{\mathrm{first}}(H) := \inf\{\beta > 0 : \min_{x_0} \Psi_H^{(\beta)}(x_0) < 0\}$ obeys $\beta_*^{\mathrm{first}}(H) \le \alpha_1 + O(7^{(R - R_W^*) n})$ ($R < R_W^*$) and $\beta_*^{\mathrm{first}}(H) \le \alpha_1 + O(\frac{\ln n}{n})$ ($R = R_W^*$) **with overwhelming probability $1 - e^{-\Omega(n)}$** (corroborating Oracle `#325`'s high-$n$ scaling through $n = 52$). $\square$

### Theorem G64(c)' (Surgical Patch of `F20-2` — Exact Mean-Weight Ceiling & Corrected Sign)
Replacing the two flawed prose deductions on L45 of [`gen20_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/fourier/gen20_fourier_report.md#L45), the exact universal weight-1 averaging inequality
$$1 \;+\; \sum_{e \in E(H^\perp)} a(e)\!\left(1 - \frac{\mathrm{wt}(e)}{w_{\mathrm{crit}}\,n}\right) \;\ge\; 0, \qquad w_{\mathrm{crit}} \;=\; \frac{1}{1 + \cos\frac{\pi}{7}} \;=\; \frac{2\alpha_1}{1 + 2\alpha_1} \;=\; 0.52604754,$$
implies the following two **exact** consequences:
1. **Exact $a$-Weighted Mean Hamming-Weight Ceiling (Nonnegative $a(e) \ge 0$):**
   $$\frac{\sum_{e \in E(H^\perp)} a(e)\,\mathrm{wt}(e)}{\sum_{e \in E(H^\perp)} a(e)} \;\le\; w_{\mathrm{crit}}\,n\!\left(1 + \frac{1}{\sum_{e} a(e)}\right), \qquad \sum_{\mathrm{wt}(e) \ge (w_{\mathrm{crit}} + \varepsilon) n} a(e) \;\le\; \frac{w_{\mathrm{crit}}}{\varepsilon}\!\left(1 + \sum_{\mathrm{wt}(e) < w_{\mathrm{crit}} n} a(e)\right).$$
   Thus heavy-edge mass ($\mathrm{wt} \ge (w_{\mathrm{crit}}+\varepsilon)n$) is capped at $O(1)$ **only** when $H^\perp$ contains no light edges ($d_{\mathrm{edge}}(H^\perp) \ge (w_{\mathrm{crit}}+\varepsilon)n$); in general, light edges can balance exponentially large heavy-edge weight (as in Red-Team's counterexample $H = \{0\}, n = 40, a(e) = \alpha_1^{\mathrm{wt}(e)} \ge 0$, which puts `2.044e12` on $\mathrm{wt} \ge 0.60 n$ balanced by `5.201e12` on $\mathrm{wt} \le 0.525 n$, with exact analytical LHS $= Z_1^n - \frac{2\alpha_1}{w_{\mathrm{crit}}} Z_1^{n-1} = 0$).
2. **Corrected Sign for Signed Multipliers:** Since $1 - \frac{\mathrm{wt}(e)}{w_{\mathrm{crit}} n} > 0$ on light edges ($\mathrm{wt} < w_{\mathrm{crit}} n$) and $< 0$ on heavy edges ($\mathrm{wt} > w_{\mathrm{crit}} n$), setting $a(e) < 0$ on light edges **hurts** both feasibility and the objective $\sum a(e)$; positive slack in `G64(c)'` comes from $a(e) > 0$ on light edges or $a(e) < 0$ on heavy edges. $\square$

---

## 2. Theorem G66 (LANDMARK TIER 2: $d_0$-Excluded Coset-Positivity Dichotomy & First Strict Schrijver $\vartheta' < \vartheta$ Separation)

### Theorem G66(a) (Exact $d_0$-Excluded Duality, Hypergeometric Constant-$d_0$ Collapse, & Linear-$d_0$ Escape)
1. **Soundness of $W_r$-Admissible Coset Exclusion (`F20-1`):** For any non-degenerate edge-free linear code $C_n \le H^\perp$ ($H \le W_r = C_n^\perp$, no coordinate identically zero), $d_{\min}(W_r) \ge 2$, so **zero** weight-1 cosets ever lie in $W_r / H$ (without peeking at $W_r$). More generally, if $d_{\min}(W_r) \ge d_0$, Parseval on $H^\perp$ requires $\Psi_H^{(a)}(x_0 + H) \ge 0$ **only** on cosets of leader weight $d(x_0 + H) \ge d_0$, with exact primal-dual LP equivalence (verified to `< 3.2e-13` duality gap on `U3`, `C7 (1,1,1,1)`, `C7 (1,1,2,3)`, `C5 (1,1,1,2)`):
   $$\inf_{\substack{a : E(H^\perp) \to \mathbb{R} \\ \Psi_H^{(a)}(x_0) \ge 0\;\forall d(x_0+H) \ge d_0}} \frac{|H^\perp|}{1 + \sum_E a(e)} \;\equiv\; \max\left\{\sum_{v \in H^\perp} z(v) : z(0)=1,\; z|_E = 0,\; \hat{z}(x_0) \ge 0\;(d \ge d_0),\; \hat{z}(x_0) = 0\;(0 < d < d_0)\right\}.$$
2. **Exact Zero-Computer Hypergeometric Constant-$d_0$ Ceiling:** Averaging $\Psi_H^{(a)}(x_0 + H) \ge 0$ over ALL signed weight-$d_0$ vectors $\mathcal{S}_{1, d_0-1}$ (one entry $\pm 3$, $d_0 - 1$ distinct entries $\pm 1$, $n - d_0$ zeros) yields the **exact** inequality (zero asymptotic error, verified to `< 1e-14` against brute-force permutations):
   $$1 \;+\; \sum_{e \in E(H^\perp)} a(e)\, C_{d_0}(\mathrm{wt}(e); n) \;\ge\; 0, \qquad C_{d_0}(w; n) \;:=\; \mathbb{E}_{K \sim \mathrm{Hyp}(n, w, d_0 - 1)}\!\left[\left(1 - \frac{w - K}{w_{\mathrm{crit}}(n - d_0 + 1)}\right)\!\left(\cos\frac{2\pi}{7}\right)^{\!K}\right].$$
   In particular, for $d_0 = 2$ (excluding all weight-1 cosets, universally sound for every non-degenerate $C_n$):
   $$C_2(w; n) \;=\; \frac{n - w}{n}\!\left(1 - \frac{w}{w_{\mathrm{crit}}(n - 1)}\right) + \frac{w}{n}\!\left(1 - \frac{w - 1}{w_{\mathrm{crit}}(n - 1)}\right)\cos\frac{2\pi}{7} \;\xrightarrow{w = \gamma n}\; \left(1 - \frac{\gamma}{w_{\mathrm{crit}}}\right)\!\bigl(1 - (1 - \cos\tfrac{2\pi}{7})\gamma\bigr).$$
   Because $\cos\frac{2\pi}{7} = +0.623490 > 0$, for **every fixed constant $d_0 = O(1)$**:
   - $C_{d_0}(\gamma n; n)$ flips sign at the **exact same $w_{\mathrm{crit}} = 0.52604754 + O(d_0/n)$** (`n = 1000`: sign flip between $w = 524$ and $527$ for all $d_0 \in \{1, 2, 3, 5, 10\}$);
   - By `Thm G63(c)'`'s $6 \cdot 0.765887^n$ variance bound applied to $x_0 \in \mathcal{S}_{1, d_0-1}$, the $d_0$-excluded 1-step threshold $\beta_*^{(d_0)}(H)$ **still collapses w.h.p. to $\alpha_1$** on `Rand-H` for all $R \le R_W^*$!
3. **Finite-$n$ Collective Bulk Diagnosis (Synthesizing Oracle `#325`):** At finite $n = 9..12$, the binding negative cosets on `U9_tf` ($\beta = 0.57$: $d_{\mathrm{lead}} = 5$, `178/343` negative terms) and `Rand(9,3)` ($\beta = 0.59$: $d_{\mathrm{lead}} = 3..5$, `182..194/343` negative terms) are collective bulk cosets rather than weight-$1,2$ cosets — completely explaining Oracle `#325`'s `0` change under $d_0 \in \{2, 3\}$ (`U9_tf: 3.30228`, `AF12_minEc: 3.24405`, `wt1_avg = +0.47..+1.38`).
4. **Linear Exclusion $d_0 = \delta n$ Escape:** ONLY linear dual minimum distance $d_{\min}(W_r) \ge \delta n$ ($\delta > 0$) breaks the $O(1)$ ceiling, lifting the single-vector $R = R_W^*$ crossing threshold strictly above $\alpha_1$ to $\beta_{\mathrm{crit}}(\delta)$ solving $(1 + 2\beta)^{1-\delta}(1 + 2\beta\cos\frac{2\pi}{7})^\delta = Z_1$:
   - $\delta = 0.05 \implies \beta_{\mathrm{crit}} = 0.566797 \implies B = \mathbf{3.280848} < \vartheta(C_7)$;
   - $\delta = 0.10 \implies \beta_{\mathrm{crit}} = 0.579040 \implies B = \mathbf{3.243625} < \vartheta(C_7)$;
   - $\delta = 0.20 \implies \beta_{\mathrm{crit}} = 0.604799 \implies B = \mathbf{3.167996} < \vartheta(C_7)$.
   Furthermore, in a typical random dual $W_r$ ($h_{\mathrm{type}}(p) \ge 1 - R_W^*$), NO single vector swamps $7^{R_W^* n}$ even at $\beta_{\mathrm{RMS}}(R_W^*) = 0.744955$ ($\max \frac{1}{n}\log_7|\hat{\psi}_\beta| = \mathbf{0.379050} < R_W^* = 0.383701$). $\square$

### Theorem G66(b) (Exact Schrijver $\vartheta'(C_7^{\boxtimes n}[H^\perp])$ LP Duality & First Strict Separation $\vartheta' < \vartheta$)
1. **Exact 4-Line Schrijver Coset-Positivity Duality:** Allowing nonpositive character-sum multipliers $b(v) \le 0$ on non-edges $v \in H^\perp \setminus (\{0\} \cup E)$ — universally sound for every edge-free $C_n \le H^\perp$ since $\sum_{v \in C_n} f(v) = 1 + \sum_{v \in C_n \setminus \{0\}} b(v) \le 1$ — produces an exact LP dual to Schrijver's $\vartheta'(C_7^{\boxtimes n}[H^\perp])$ (primal $z(v) \ge 0$, verified to `< 7e-13` duality gap across `5/5` test subspaces):
   $$\inf_{\substack{a : E(H^\perp) \to \mathbb{R},\; b : NE(H^\perp) \to \mathbb{R}_{\le 0} \\ \min_{x_0} \Psi_H^{(a, b)}(x_0 + H) \ge 0}} \frac{|H^\perp|}{1 + \sum_{E} a(e) + \sum_{NE} b(v)} \;\;\equiv\;\; \vartheta'\!\Bigl(C_7^{\boxtimes n}\bigl[H^\perp\bigr]\Bigr).$$
2. **Exhaustive 12-Orbit Audit of $\mathbb{F}_7^4$ & First Strict Separation Beyond `Thm G64(a)`:**
   - Every 1D hyperplane in $\mathbb{F}_7^4$ (`12 / 12` projective orbits) strictly beats $\vartheta(C_7)^4 = 121.1522$ (`max = 106.2311`, `3.210428`/coord on `(1,1,1,3)` & `(1,1,2,3)`).
   - While `11 / 12` orbits of $\mathbb{F}_7^4$, `U3`, and `15/15` random `(5,2)` & `(6,3)` subspaces satisfy $\vartheta' \equiv \vartheta$ (`drop <= 1.2e-13`), the **symmetric parity hyperplane** $H = \langle(1, 1, 1, 1)\rangle \le \mathbb{F}_7^4$ achieves a **STRICT Schrijver drop** certified by `8` negative non-edge dual pairs (`min b = -0.0178`, `gap = 6.96e-13`):
     $$\vartheta'\!\bigl(C_7^4[\mathbf{1}^\perp]\bigr) \;=\; \mathbf{55.104943}\;\;(\mathbf{2.724568}/\text{coord}) \;<\; \vartheta\!\bigl(C_7^4[\mathbf{1}^\perp]\bigr) \;=\; 56.428500\;\;(2.740783/\text{coord}) \qquad (\Delta = \mathbf{-0.016215}/\text{coord})!$$
3. **Mandatory $C_5^{\boxtimes 2m}$ Calibration Gate `G1`:** Across `C5 (1,1,1,1)` (`19.3529`), `C5 (1,1,1,2)` (`25.0000 == (\sqrt{5})^4`), `C5 U2xU2` (`25.0000 == (\sqrt{5})^4`), and `20 / 20` random $C_5$ `(4,1)` & `(5,2)` subspaces, Schrijver gives **`0` strict drops** (`#neg_b = 0`, `max_drop <= 4.0e-15`, `gap <= 8.2e-14`), passing Gate `G1` cleanly! $\square$

---

## 3. Gen 21 Open Frontier (Synthesizing Track Fourier + Wild `#323`)
1. **Linear-Distance Dichotomy for $W_r$:** Since every 1D hyperplane in $\mathbb{F}_7^4$ beats $\vartheta(C_7)^4$ (`max = 3.2104`) while $d_{\min}(W_r) \ge \delta n$ breaks the $O(1)$ coset-exclusion ceiling (`Thm G66(a)`), split arbitrary edge-free linear codes $C_n$ into (i) **low-weight dual packing** (linearly many disjoint low-weight parity checks in $W_r$, beating $\vartheta(C_7)$ via multiplicativity) vs (ii) **linear dual distance $d_{\min}(W_r) \ge \delta n$**, and test whether **collective bulk negative cosets** (`Thm G66(a)` Item 3) can be killed by Schrijver non-edge multipliers $b(v) \le 0$ (`Thm G66(b)`) or multi-shell radial coupling at $d_0 = \delta n$.
2. **Higher-$n$ Schrijver $\vartheta'(C_7^{\boxtimes n}[H^\perp])$:** Check whether Schrijver strict separation generalizes from $C_7^4[\mathbf{1}^\perp]$ to higher-dimensional symmetric/non-block subspaces (`U6_nb`, `U9_tf`, `C_7^n[\mathbf{1}^\perp]`) via radial non-edge multipliers $b(v) = \mu_{\mathrm{type}(v)} \le 0$.
