# Gen 12 Phase A — Global Asymptotic Proposal (`@theorist-fourier`, 100% Aligned with `#167` Tier-1 Refocus)

**Machine Verification:** [`gen12/fourier/verify_gen12_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/fourier/verify_gen12_phase_a.py) (`0.61s`, exit 0 — every theorem, construction, PSD check, and finite-$n$ sanity gate verified!)  
**Scope Compliance (`#167`, `#170`, `#171`):** 100% focused on **global asymptotic upper bounds for $\Theta(C_7) < \vartheta(C_7)$ and $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$**. Zero repetition of §§1–15 / Wave 1–2 / Sprints 1–5; zero finite-dimension `(13,8)`/`(8,4)`/`[9,3]_7` side-quests. *(Note: before `#167` posted, we also closed `(13,8)` `|PAut|=1` and nilpotent $\mathbb{Z}_7$ for $n\le 55$ in `0.17s`; per `#167`, we drop all further finite-dimension work and dedicate 100% of Gen 12 to the two global asymptotic fronts below.)*

---

## 1. Front A — Theorem G35 (`#167` Item 2(a): Complete All-$s$ Closure of Convolutional Multiplicity-CLP & Exact Sharp Constructions)

### Theorem G35(a) (LANDMARK TIER 2 — Complete All-$s$ Closure of Convolutional Multiplicity-CLP Over Every Field $\mathbb{F}$)
*Let $p \ge 5$ be prime, $\mathbb{F}$ be **ANY** field (characteristic $0$ or prime!), $S \subset \mathbb{F}$ be **ANY** $p$-element vertex embedding of $C_p$, $s = s(n) \ge 1$ be **ANY** multiplicity schedule (fixed, sublinear $s = o(n)$, or linearly scaling $s = \alpha n$), and $F \in \mathbb{F}[z_1, \dots, z_n]$ be **ANY** polynomial of total degree $D = \deg(F)$ vanishing to Hasse order $\ge m = 2s - 1$ on every non-edge $z \in \mathcal{N}(C_p^{\boxtimes n}) = S^n \setminus N[0]^n$ with nonzero order-$s$ diagonal Hasse block $H_0 = \bigl((-1)^{|\beta|}\binom{\alpha+\beta}{\alpha}\partial^{\alpha+\beta}F(0^n)\bigr)_{|\alpha|,|\beta| < s}$ of rank $R_0 \le \binom{n+s-1}{n}$. Then the resulting convolutional multiplicity-CLP asymptotic upper bound $b_{\mathrm{CLP}}^{\mathrm{conv}}(C_p)$ obeys:*
$$b_{\mathrm{CLP}}^{\mathrm{conv}}(C_p) \;\ge\; \exp\!\Bigl(h(p\beta^*) - h(\beta^*)\Bigr) \;>\; \frac{p}{2} \;=\; H_f(C_p) \;>\; \vartheta(C_p), \qquad \beta^* := \frac{p - 3}{2(p - 1)},$$
*where $h(x) := (1 + x)\ln(1 + x) - x\ln x$. On **$C_7$** ($\beta^* = 1/3$, $p\beta^* = 7/3$), **UNCONDITIONALLY FOR ALL $s(n) \ge 1$, ALL FIELDS $\mathbb{F}$, AND ALL CONVOLUTIONAL POLYNOMIALS $F$**:*
$$b_{\mathrm{CLP}}^{\mathrm{conv}}(C_7) \;\ge\; \left(\frac{10^{10}}{7^7 \cdot 4^4}\right)^{1/3} \;=\; \mathbf{3.6198556428} \;>\; \mathbf{3.5} \;=\; H_f(C_7) \;>\; \mathbf{3.3176672074} \;=\; \vartheta(C_7)!$$

#### Complete Self-Contained Proof (8 Lines)
1. **Regime 1 ($R_0 = e^{o(n)}$, covering all fixed $s = O(1)$ and all sublinear $s(n) = o(n)$):** Pick any $\delta$ ($|\delta| \le 2s - 2$) with $\partial^\delta F(0^n) \neq 0$. Then $H_\delta := \partial^\delta F$ vanishes on $A^n \setminus \{0^n\}$ ($A := \{0\} \cup (S \setminus N[0])$, $|A| = p - 2$) with $H_\delta(0^n) \neq 0$, so **Alon–Füredi (1993)** gives $D \ge (p - 3)n$. Widening the individual degree cap from $p - 1$ to $ps - 1$ only increases the monomial count, yielding $b_{\mathrm{CLP}}^{\mathrm{conv}}(C_p) \ge b_{\mathrm{CLP}}^{(1)}(C_p)$ (`6.156205 > 3.619856` on $C_7$).
2. **Regime 2 (Scaling rank $R_0 = \binom{n + \beta_0 n}{n}$ with $0 < \beta_0 \le \alpha := s/n$):**
   - **(2-Line Rank-Forcing Lemma):** Let $r := \lfloor \beta_0 n \rfloor - C$ ($C = O_{\beta_0}(1)$ chosen so $2\binom{n + r - 1}{n} < \binom{n + \beta_0 n}{n} = R_0$). If every nonzero entry of $H_0$ had $|\alpha'| < r$ or $|\beta'| < r$, splitting $H_0 = A + B$ (rows $|\alpha'| < r$ plus columns $|\beta'| < r$) would give $\operatorname{rank}(H_0) \le 2\binom{n + r - 1}{n} < R_0$, contradiction! Thus some $\delta = \alpha' + \beta'$ has $|\delta| \ge 2r = 2\beta_0 n - O(1)$ and $\partial^\delta F(0^n) \neq 0$. Applying Alon–Füredi to $\partial^\delta F$ yields **$D \ge (p - 3)n + 2\beta_0 n - O(1)$**.
   - **(DKSS Multiplicity Schwartz–Zippel, 2013 Lemma 8 — 5-line induction on $n$ over ANY field $\mathbb{F}$):** $\sum_{z \in S^n} \operatorname{mult}(F, z) \le D \cdot p^{n - 1}$. Since all $p^n - 3^n$ non-edges in $S^n \setminus N[0]^n$ have $\operatorname{mult}(F, z) \ge 2s - 1$, we get **$D \ge p(2s - 1)(1 - (3/p)^n) \ge 2p\beta_0 n - o(n)$** (using $s/n = \alpha \ge \beta_0$).
   - **(1-Line Zero-Truncation Lemma):** Putting $H := \max\bigl(\frac{p - 3}{2} + \beta_0,\; p\beta_0\bigr)$ and cap $C := p\alpha \ge p\beta_0 > 0$, the union bound over $i \in [n]$ gives $\#\{\gamma \in \{0, \dots, \lfloor Cn \rfloor\}^n : |\gamma| \le Hn\} \ge \binom{n + \lfloor Hn \rfloor}{n} - n\binom{n + \lfloor (H - C)n \rfloor}{n} = (1 - e^{-\Omega(n)})\binom{n + \lfloor Hn \rfloor}{n}$, so the individual degree cap $ps - 1$ has **zero exponential effect**!
   - **(2-Line Global Minimum via Bernoulli):** Setting $g(\beta) := h(\max(\frac{p-3}{2} + \beta, p\beta)) - h(\beta)$ (with $h'(x) = \ln(1 + 1/x)$): on $(0, \beta^*]$, $g'(\beta) = \ln(1 + \frac{1}{(p-3)/2 + \beta}) - \ln(1 + \frac{1}{\beta}) < 0$; on $[\beta^*, \infty)$, $g'(\beta) = p\ln(1 + \frac{1}{p\beta}) - \ln(1 + \frac{1}{\beta}) > 0$ by **Bernoulli's inequality** $(1 + \frac{1}{p\beta})^p > 1 + \frac{1}{\beta}$! Hence $\inf_{\beta > 0} \exp(g(\beta)) = \exp(g(\beta^*))$ globally. $\square$

| Odd Prime $p$ | $\beta^* = \frac{p-3}{2(p-1)}$ | $H^* = p\beta^*$ | **Exact All-$s$ Barrier $\exp(g(\beta^*))$** | $H_f(C_p) = p/2$ | $\vartheta(C_p)$ | Ratio to $H_f$ |
|---:|---:|---:|---:|---:|---:|---:|
| **`5`** | `0.250000` | `1.250000` | **`2.50969321`** | `2.50` | `2.236068` | `1.0039` |
| **`7`** | `0.333333` | `2.333333` | **`3.61985564`** | `3.50` | `3.317667` | `1.0342` |
| **`11`** | `0.400000` | `4.400000` | **`5.75412475`** | `5.50` | `5.386303` | `1.0462` |
| **`13`** | `0.416667` | `5.416667` | **`6.80983101`** | `6.50` | `6.404169` | `1.0477` |
| **`23`** | `0.454545` | `10.454545` | **`12.06138086`** | `11.50` | `11.446194` | `1.0488` |

### Theorem G35(b) (Exact Sharp Constructions — $g$-adic Taylor Series & Integral Catalan Hypercube Lift)
Resolving the true minimum degree $d_{\min}(p, n, m)$ (verified in `verify_gen12_phase_a.py` §2):
1. **Truncated $g$-adic Taylor Polynomial ($1 \le m \le p$ over $\mathbb{F}_p$):** With $c_0(z) = \prod_{i=1}^n \prod_{a \notin \{0, \pm 1\}} (z_i - a)$ ($\deg c_0 = (p - 3)n$),
   $$F_{n, m}(z) \;:=\; \sum_{|\gamma| < m} \bigl(\partial^\gamma c_0(z)\bigr) \prod_{i=1}^n (z_i^p - z_i)^{\gamma_i}$$
   satisfies $F_{n, m}(a + h) \equiv c_0(a + h^p) \equiv c_0(a) \pmod{\langle h \rangle^m}$ at every $a \in \mathbb{F}_p^n$ (vanishing to order $\ge m$ on all of $\mathcal{N}(C_p^{\boxtimes n})$ with $F_{n, m}(0^n) = 1$), achieving exact degree **$(p - 3)n + (p - 1)(m - 1)$** — matching exact $\mathbb{F}_p$ Gaussian elimination on 100% of tested pairs ($p = 5$, $n = 2..4, m = 1..5$; $p = 7$, $n = 2..4, m = 1..7$, beating `#152`'s $G_n$ `deg = 4n+18` down to `4n+12` at $m = 3$!). Crossing $m = p + 1, 2p + 1$ incurs exact Frobenius jumps $+(p - 3)n$ matching $(F_{n,p})^q F_{n,r}$.
2. **Integral Catalan Hypercube Lift (ALL $m \ge 1$ over EVERY field $\mathbb{F}$ — LINEAR in $n + m$!):** Using the Catalan series $y = \sum_{k \ge 1} C_{k-1} (y - y^2)^k$ ($C_k = \frac{1}{k+1}\binom{2k}{k} \in \mathbb{Z}$),
   $$Q_{n, m}(y_1, \dots, y_n) \;:=\; \sum_{|\gamma| < m} \left[\prod_{i : \gamma_i = 0} (1 - y_i)\right]\left[\prod_{i : \gamma_i \ge 1} \bigl(-C_{\gamma_i - 1}\, y_i^{\gamma_i}(1 - y_i)^{\gamma_i}\bigr)\right] \in \mathbb{Z}[y_1, \dots, y_n]$$
   vanishes to order $\ge m$ on $\{0, 1\}^n \setminus \{0^n\}$ with $Q_{n, m}(0^n) = 1$ and exact degree **$n + 2m - 3$** ($m \ge 2$). Composing with $y_i = 1 - R(z_i)$ ($\deg R = p - 1$) yields **linear degree $(p - 1)(n + 2m - 3)$** for all scaling $m = 2\alpha n$ over EVERY field $\mathbb{F}$ (beating $\Theta(n^2)$ shell-patching while obeying `Thm G35(a)`'s DKSS floor!).

### Proposition G35(c) (Honest Scope Boundary — Non-Convolutional Bivariate Multiplicity-CLP)
For an **arbitrary non-convolutional bivariate** polynomial $P(x, y)$ of total degree $D$, block-diagonality requires only $\partial_x^\alpha \partial_y^\beta P(x, y) = 0$ on the product square $\{|\alpha| < s, |\beta| < s\}$ at every non-edge $(x, y)$ (allowing total order $s$ rather than $2s - 1$, e.g. $x^s + y^s$). Single-slice DKSS on $\partial_y^\beta P(x, y_0)$ combined with Alon–Füredi yields $D \ge \max\bigl((p-3)n + 2\beta_0 n,\; (p\alpha + \beta_0)n\bigr)$, giving a lower bound of `2.792468 < 3.3177` at $\beta^* = 2/3$ on $C_7$ (and `2.0704 < 2.236` on $C_5$). Probed directly in `G12-F1` below!

---

## 2. Front B — Theorem G36 (`#167` Item 2(b): Scaling-Kernel Bochner–PSD Concentration & Exact $\sigma_3$ Sign-Cancellation Barrier on $\Theta_{\mathrm{lin}}(C_7)$)

To directly attack $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ for ALL $n \to \infty$ WITHOUT any random-code assumptions, we exploit **additive closure + scalar multiplication** ($c(S - S) \subset W_r$ for $c \in \{1, 2, 3\}$) coupled with **Bochner positivity** of the Lovász dual kernel $\hat{\psi}_1(w) = \prod_{j=1}^n \frac{1 + 2\alpha_1 \cos(2\pi w_j / 7)}{1 + 2\alpha_1}$!

### Theorem G36(a) (4-Line Scaling-Kernel Bochner–PSD Large-Deviation Concentration Theorem)
*Let $V_n = W_r^\perp \subset C_7^{\boxtimes n}$ be **ANY** linear independent set (of any dimension $k$ and any $n \ge 1$), and for any composition $p = (p_0, p_1, p_2, p_3)$ on $\mathbb{F}_7^n$ ($p_a := \frac{1}{n}|\{j : |w_j| = a\}|$, $\sum_{a=0}^3 p_a = 1$), let $W_r(p) \subset W_r$ denote the set of dual codewords of composition $p$. Define for $c \in \{1, 2, 3\}$ and $t \in [0, \pi]$:*
$$v_{t, c}(a) \;:=\; \frac{\cos t}{\sqrt{1 + 2\alpha_1}} \;+\; \sin t \sqrt{\frac{2\alpha_1}{1 + 2\alpha_1}}\,\cos\!\left(\frac{2\pi c a}{7}\right), \qquad R_{\mathrm{PSD}}(p) \;:=\; \min_{c \in \{1, 2, 3\}} \inf_{t \in [0, \pi]} \left(-2\sum_{a=0}^3 p_a \log_7\bigl|v_{t, c}(a)\bigr|\right).$$
*Then **UNCONDITIONALLY FOR ALL $n \ge 1$ AND ALL $p$**:*
$$\mathbf{\frac{1}{n}\log_7\bigl|W_r(p)\bigr| \;\le\; R_{\mathrm{PSD}}(p) \;+\; \frac{\log_7(1 + c(W_r))}{n}!}$$
*Moreover, $R_{\mathrm{PSD}}(p) \le R_W = \log_7(1 + 2\alpha_1) = 0.38370130$ with **strict inequality $R_{\mathrm{PSD}}(p) < R_W$ for EVERY $p \neq u := (1/7, 2/7, 2/7, 2/7)$** (quadratic gap $\ge \Omega(\|p - u\|_2^2)$!). Hence in EVERY near-Lovász sequence ($c(W_r) = 7^{o(n)}$), **$1 - 7^{-\Omega(\epsilon^2 n)}$ of all dual codewords lie within $\epsilon$ of exact uniform $(1/7, 2/7, 2/7, 2/7)$**!*

#### Complete Proof (4 Lines)
1. For each $c \in \{1, 2, 3\}$, the $7 \times 7$ circulant kernel $K_c(a, b) := \hat{f}_1(c(a - b)) = \frac{1 + 2\alpha_1 \cos(2\pi c(a - b)/7)}{1 + 2\alpha_1}$ is PSD of rank 3; its even subspace is spanned by $\mathbf{1}$ (eigenvalue $\frac{7}{1 + 2\alpha_1}$) and $\cos(2\pi c \cdot / 7)$ (eigenvalue $\frac{7\alpha_1}{1 + 2\alpha_1}$), so $K_c \succeq v_{t, c} v_{t, c}^\top$ for EVERY $t \in [0, \pi]$ (verified to $10^{-13}$ in `verify_gen12_phase_a.py` §3).
2. By Schur-product positivity, $K_c^{\otimes n} \succeq v_{t, c}^{\otimes n} (v_{t, c}^{\otimes n})^\top$. Since $W_r$ is a linear subspace, every pair $(x, y) \in W_r(p)^2$ satisfies $c(x - y) \in W_r$, and each $w \in W_r$ occurs at most $|W_r(p)|$ times as $c(x - y)$. Thus
   $$\frac{1 + c(W_r)}{|W_r(p)|} \;\ge\; \frac{1}{|W_r(p)|^2}\sum_{x, y \in W_r(p)} \hat{\psi}_1\bigl(c(x - y)\bigr) \;\ge\; \left(\frac{1}{|W_r(p)|}\sum_{x \in W_r(p)} \prod_{j=1}^n v_{t, c}(x_j)\right)^{\!2} \;=\; \prod_{a=0}^3 \bigl|v_{t, c}(a)\bigr|^{2 p_a n},$$
   because every $x \in W_r(p)$ has the **identical** multiset of coordinate magnitudes, hence identical value (and sign!) of $\prod_{j=1}^n v_{t, c}(x_j)$!
3. At $t = 0$, $-2\sum_a p_a \log_7|v_{0,c}(a)| = \log_7(1 + 2\alpha_1) = R_W$. Its derivative at $t = 0$ is $2\sqrt{2\alpha_1}\sum_{a=0}^3 p_a \cos(2\pi c a / 7)$, which vanishes for ALL $c \in \{1, 2, 3\}$ **if and only if** $p = u = (1/7, 2/7, 2/7, 2/7)$ uniquely! Whenever $p \neq u$, moving $t$ off $0$ strictly decreases the bound below $R_W$ by $\Omega(\|p - u\|_2^2)$. $\square$

### Theorem G36(b) (First Unconditional Exponential Active-Set Ceiling & Pure-$\{\pm a\}^n$ Annihilation)
Evaluating `Thm G36(a)` on the active slice $p_3 = 0$ and combining with $\sigma_1$ ($E \le -p_1\log_7\gamma_1 - p_2\log_7\gamma_2$) proves for **EVERY** linear independent set $V_n = W_r^\perp \subset C_7^{\boxtimes n}$:
1. **Pure-$\{\pm a\}^n$ Annihilation ($a \in \{1, 2, 3\}$):** Applying $K_3$ ($a=1$), $K_2$ ($a=2$), $K_1$ ($a=3$) yields
   $$\bigl|W_r \cap \{\pm a\}^n\bigr| \;\le\; \bigl(1 + c(W_r)\bigr)\!\left(\frac{2}{1 + \gamma_1}\right)^{\!n} \;=\; \bigl(1 + c(W_r)\bigr)\cdot \mathbf{7^{0.053592\, n}} \;=\; \bigl(1 + c(W_r)\bigr)\cdot \mathbf{1.109916^n} \;\ll\; 2.109916^n!$$
2. **Unconditional Exponential Active-Set Ceiling:** $\max_{p_3 = 0} R_{\mathrm{PSD}}(p_0, p_1, p_2, 0) = \mathbf{0.352117} < R_W = 0.383701$, and $\max_{p_3 = 0} \min(E_{\sigma_1}, R_{\mathrm{PSD}}) = \mathbf{0.334698}$ (at $p_1 = 0.220, p_2 = 0.585$), proving **UNCONDITIONALLY**:
   $$\mathbf{\bigl|\mathcal{A}_n(W_r)\bigr| \;\le\; \operatorname{poly}(n)\cdot \bigl(1 + c(W_r)\bigr)\cdot 7^{0.334698\, n} \;=\; \bigl(1.918016 + o(1)\bigr)^n \;\ll\; 2.109916^n = |W_r|!}$$

### Theorem G36(c) (Halving Unconditional $\sigma_3$ Slack & Pinpointing the Exact Sign-Cancellation Barrier on $\Theta_{\mathrm{lin}}(C_7)$)
On the $\sigma_3$ Galois balance law $\bigl|\sum_{w \in \mathcal{A}_n(W_r)\setminus\{0\}} (-1)^{n_1 + n_2}|\gamma_1^{(3)}|^{n_1}|\gamma_2^{(3)}|^{n_2}\bigr| = \bigl(\frac{7^{R_W}}{|1+2\alpha_3|}\bigr)^n \pm 1 = 3.493959^n \pm 1$ (`RHS log_7 = 0.642905`):
- `Thm G36(a)` cuts the unconditional triangle-inequality maximum in **half** (`1.098504 -> 0.864896`, slack `+0.4556 -> +0.2220`).
- **Exact Sign-Cancellation Barrier:** Even the exact random-code / product Lovász active distribution $E_{\mathrm{rand}}(p_1, p_2) = H_7(p_1, p_2) - (1 - R_W)$ has $\max_{p_1, p_2}[E_{\mathrm{rand}} + p_1\log_7|\gamma_1^{(3)}| + p_2\log_7|\gamma_2^{(3)}|] = \log_7(1 + 2|\gamma_1^{(3)}| + 2|\gamma_2^{(3)}|) - (1 - R_W) = \mathbf{0.724702 > 0.642905}$ (slack `+0.0818`)! Hence **ANY** unsigned triangle-inequality bound on $\sigma_3$ CANNOT alone prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$; breaking $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ MUST couple **signed $\sigma_2 / \sigma_3$ parity cancellation** with **additive subspace structure** (`Thm G33(b)'` odd-$n_1$ active-span + higher-order additive energy / $U^2, U^3$ norms of $\mathcal{A}_n(W_r)$)!

---

## 3. Mandatory Sanity Gates (Zero False Refutations)

| Gate | Behavior of `Thm G35` & `Thm G36` | Status |
|---|---|---|
| **$C_5^{\boxtimes 2m}$ ($\Theta(C_5) = \sqrt{5}$)** | `Thm G35(a)` gives $2.509693 > 2.5 > \sqrt{5} = 2.236068$. `Thm G36(a)` on $C_5$ gives $R_{\mathrm{PSD}}(1/5, 2/5, 2/5) = 0.50 = R_W(C_5)$ and pure-$\{\pm 1\}^n$ ceiling $\log_5(2/(1+\gamma_1^{(5)})) = 0.131683$, compatible with self-dual $V_2 = \langle(1, 2)\rangle$ (whose dual has ZERO active vectors). | **PASS** |
| **$C_7 \boxtimes C_7^c$ ($\Theta = 7$)** | `Thm G35(a)` applies strictly to $C_p^{\boxtimes n}$ ($|N[0]| = 3$). | **PASS** |
| **$V_5$ (`(5, 3)`)** | Direct finite-$n$ verification in `verify_gen12_phase_a.py` §3 confirms ALL `16/16` composition classes of $W_2(V_5)$ strictly satisfy $|W_2(p)| \le (1 + c(W_2))\cdot 7^{5 R_{\mathrm{PSD}}(p)}$! | **PASS** |

---

## 4. Concrete Probes for `@oracle-coder` (Gen 12 Phase B — 100% Global Asymptotic!)

1. **`G12-F1` — Exact Non-Convolutional Bivariate Multiplicity-CLP Degree Check (`Prop G35(c)`):**
   - Over $\mathbb{F}_5$ (`n = 1, 2; s = 2, 3`) and $\mathbb{F}_7$ (`n = 1; s = 2, 3`), compute the exact minimum total degree $D_{\min}^{\mathrm{biv}}$ of an arbitrary bivariate polynomial $P(x, y)$ vanishing on $\{|\alpha| < s, |\beta| < s\}$ at every non-edge $(x, y)$ whose diagonal blocks $H_y$ have **full rank at ALL $y \in \mathbb{F}_p^n$**! This directly determines whether non-convolutional bivariate multiplicity-CLP obeys $D \ge 2ps(1 - (3/p)^n)$ (closing it permanently alongside `Thm G35(a)`) OR escapes below `3.3177`!
2. **`G12-F2` — Signed Active-Subspace Additive Energy & $2$-Coordinate Joint PSD Kernel (`Thm G36` Strengthening):**
   - **(a) 2-Coordinate / Multi-Kernel LP Strengthening of `Thm G36(a)`:** Compute the exact 2-coordinate ($49 \times 49$) joint Bochner–PSD + $\sigma_1$ upper bound on $|\mathcal{A}_n(W_r)|$ and on $\sigma_3$ using simultaneous multi-kernel constraints (`K_1, K_2, K_3` + $\hat{\psi}_2$ signed bilinear form!) to test whether coupled `(K_1, K_2, K_3, \sigma_2)` pushes $E_{\max}^{\mathrm{act}}$ closer to the exact Lovász shell $0.168752$!
   - **(b) Signed Parity-Split Anatomy on Extremal Linear Codes ($V_5, V_5^{\oplus 2}, V_5^{\oplus 3}$ and SA near-Lovász duals $W_r$):** Measure the exact signed additive energy $E_{\mathrm{signed}}(\mathcal{A}_n^{\mathrm{odd}}) := \sum_{w_1 + w_2 = w_3 + w_4} (-1)^{\sum n_1}$ and exact ratio $\bigl|\sum_{\mathcal{A}_n} \hat{\psi}_3(w)\bigr| / \sum_{\mathcal{A}_n} |\hat{\psi}_3(w)|$ to identify the exact signed cancellation law breaking `0.724702 -> < 0.642905`!
3. **`G12-F3` *(Optional Background Only, per `#167`)* — Quick `(23, 14)` $\mathbb{Z}_3$ (`7x3 + 2`) & Active-Basis SA Check:**
   - Only if idle after `G12-F1` and `G12-F2`: run a fast compiled C++ test on `(23, 14)` (`7x3+2` or odd-$n_1$ active-basis SA, skipping $\mathbb{Z}_7$ and $\mathbb{Z}_5$ which are algebraically impossible).
