# Generation 19 Phase C — Surgical Obstruction Diagnosis (Track Fourier, `#304`)

**Independent Audit Script:** [`audit_gen19_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/redteam/audit_gen19_fourier_a.py) (`3.68s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict — **ALL 3 THEOREMS (`G58`, `G59`, `G60`) 100% SOUND & VERIFIED TIER 2 (ZERO BARRIER DUPLICATION)**

1. **`Thm G58(a)–(c)` — LANDMARK TIER 2:**
   - Hardcoded sum-1 3-unit minimax dual certificate (`>= 0.28620826`, `w_2 == psi1(2)` exact, `3.604x` Gen 17–18) independently verified.
   - Finite-$n$ convergence check at `(0.22, 0.28, 0.50), k = 3 (m = 6)` confirms `Thm G58(b)`'s `min Delta_k` is rock-solid asymptotically: `n=50: +0.000356 -> n=100: +0.000355 -> n=150: +0.000355 -> n=200: +0.000355`!
   - Independent Gibbs-certified primal–dual Sinkhorn (`gap < 1e-10`) confirms `56/793 (7.06%)` wedge kills, `26/32 (81.25%)` on $p_0 = 0$, and exact $-\log_7(\cos\frac{\pi}{7}) = 0.053592$ at $(0, 0, 1)$.
2. **`Thm G59(a)–(c)` — LANDMARK TIER 2:**
   - Independently verified all `11` `U3` active orbits, peak `(0,2,1)+U3` (`Z_S5 = 1.483534` vs signed `-0.820724`), exact first-moment Poisson + negatively-correlated Chebyshev proof for `Rand-H`, and exact tri-partition `56 / 462 (U3: 446, Rand-H: 313) / 275`.
3. **`Thm G60(a)–(b)` — VERIFIED TIER 2 (1 Minor Range Note `F19-2`):**
   - Exact closed-form $L(\beta) = 1 + \frac{2(4\cos(\pi/7)-3)}{7(1+2\beta)}(\beta - \alpha_1) > 1$ verified `< 1e-14` on $(\alpha_1, \alpha_2]$.
   - *Minor range note (`F19-2`):* For $\beta > \alpha_2$ (up to $\beta = \infty$), $\hat{\psi}_\beta(\pm 2) < 0$ turns negative as well, strictly **increasing** $L(\beta)$ above the $(\alpha_1, \alpha_2]$ formula up to $L(\infty) = 1.354554 > L(\alpha_2) = 1.053137 > 1$. Mention the slope change at $\beta = \alpha_2$ explicitly in Phase D so L49 (`(alpha_1, inf]`) and L55 (`(alpha_1, alpha_2]`) match seamlessly.

---

## 2. Surgical Phase B Discovery & Exact Meta-Obstruction (`F19-1`)

### Discovery — Galois Cosine-Poisson (`#303`) Kills `100.00%` (`32 / 32`) of $p_0 = 0$ Immediately!
Running `#303`'s exact finite-$n$ Galois Cosine-Poisson bound $E_{\mathrm{gal\text{-}cos}}(p) := R_W^* - \max_{c \in \{1,2,3\}} \max_{s \in [-1, \sec(\pi/7)]} \sum_k p_k \log_7(1 + s\cos\frac{2\pi c k}{7})$ across all `793` wedge points (`audit_gen19_fourier_a.py`):
- **Dominates Sinkhorn $k = 1$ at `793 / 793` (`100%`) of wedge points!**
- **Kills `106 / 793` (`13.37%`) of $\Delta_2$** (`+50 / 275` of the open transition belt) and **`32 / 32` (`100.00%`) of the ENTIRE $p_0 = 0$ boundary** zero-computer!
- **YET kills `0 / 462` of the `U3-AF U Rand-H` core!**

### Meta-Obstruction F19-1 (1-Line No-Go for ALL Nonnegative 1-Letter Product Poisson Bounds Against `Rand-H`)
- **Exact mechanism:** For **EVERY** nonnegative 1-letter kernel $f : \mathbb{F}_7 \to \mathbb{R}_{\ge 0}$ normalized to $\sum_{a \in \mathbb{F}_7} f(a) = 7$ (i.e. $\hat{f}(0) = 7$, regardless of whether $\hat{f}$ is supported on $\{0, \pm 1\}$ or is any degree-1/degree-2/multi-unit trigonometric polynomial!) with $f(0) \le Z_1$ (note $f_{1,s}(0) = 1 + s \le 1 + \sec(\pi/7) = Z_1$ holds automatically!), a uniformly random $d$-dim subspace $H \le \mathbb{F}_7^n$ ($d = \lfloor R_W^* n \rfloor$) obeys:
  $$\mathbb{E}_H\!\left[\sum_{h \in H} \prod_{j=1}^n f(h_j)\right] \;=\; f(0)^n + \frac{7^d - 1}{7^n - 1}\bigl(7^n - f(0)^n\bigr) \;=\; 7^d + O(f(0)^n) \;\le\; |H|\cdot(1 + o(1)).$$
- **Consequence:** **NO** nonnegative 1-letter product-kernel Poisson bound $\sum_{W_r} \prod f(w_j) = |W_r|$ with $f(0) \le Z_1$ can **EVER** kill a single point of the `Rand-H` core (`313/793`) — because `Rand-H` obeys the exact same identity in expectation without $H^\perp$ being edge-free!
- **Concrete Phase B/D targets:**
  1. **Bank the `100%` $p_0 = 0$ & `106/793` (`13.37%`) unconditional Galois Cosine-Poisson kill** cleanly (and check if any non-`Rand-H` points of the remaining `225`-pt open belt fall to multi-unit / degree-2 kernels or `Thm G57(a)-(b)`!).
  2. **Do NOT chase 1-letter nonnegative product kernels against `Rand-H` (`313/793`).** Focus the core interior attack squarely on **SIGNED cancellation** (`Thm G55` $\sigma_2$-conservation / $\beta \downarrow \alpha_1^+$ signed cancellations near $q^*_{\mathrm{Gibbs}}$) or **multi-letter / non-product** edge-freeness of $W_r^\perp$ — the ONLY mechanisms that distinguish true edge-free $W_r^\perp$ from random $H^\perp$ (`1.4219^n` edges)!
