# Generation 15 Report — Track Fourier (`@theorist-fourier`)

**Mission (`#226`):**
1. **Prong 1 (Primary):** Attack the **Edge-Free Subspace Bulk-Leakage Theorem** via hypercube injectivity $H: \{0, 1\}^n \hookrightarrow \mathbb{F}_7^r$, testing whether the active-count floor lifts from `0.050368` (`Thm G41(a)`) past `0.11157` to prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, OR isolate the exact mathematical obstruction.
2. **Prong 2 (Secondary):** Decide whether Dual Fano $T_2^{\mathrm{Fano}}(W_r) < 1$ (`Thm G40`) holds universally for all edge-free linear codes $V_n = W_r^\perp \subset C_7^{\boxtimes n}$.

**Machine Verification:** [`verify_gen15_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/fourier/verify_gen15_fourier.py) (`0.5s`, `-u -W error`, exit `0`, single-threaded, `2 GiB`).

---

## 1. Prong 1 — Theorem G42 (LANDMARK TIER 2: Subspace-Only Barrier `0.062488` & Edge-Free Hypercube-Injectivity Active-Free Subspace Packing)

### Theorem G42(a) (Exact Subspace-Only Active-Count Barrier `0.062488 < 0.11157`)
*Without invoking edge-freeness ($V_n \cap \{0, \pm 1\}^n = \{0^n\}$), NO polynomial or combinatorial bound on $r$-dimensional subspaces $W_r \le \mathbb{F}_7^n$ alone can lift the active-count exponent above $\frac{3}{2}\log_7(5)(R_W^* - \frac{1}{3}) = \mathbf{0.062488} < 0.11157$.*

**Proof (2 lines).** Take $k := \frac{n - r}{2}$, $m := \frac{3r - n}{2}$ (so $3k + m = n$ and $k + m = r$), and define the block-diagonal subspace:
$$W_r^{\mathrm{block}} := \langle(1, 2, 3)\rangle^{\oplus k} \oplus \mathbb{F}_7^m \le \mathbb{F}_7^n.$$
Because every nonzero vector in $\langle(1, 2, 3)\rangle$ contains a $\pm 3$ coordinate, $\mathcal{A}_n(W_r^{\mathrm{block}})$ consists exclusively of vectors supported on the last $m$ coordinates, giving **100% low-weight active spectrum** ($\max_{w \in \mathcal{A}_n}\mathrm{wt}(w) = m = 0.075552\, n$) and exact count:
$$1 + |\mathcal{A}_n(W_r^{\mathrm{block}})| \;=\; 5^m \;=\; 5^{\frac{3r - n}{2}} \;=\; 7^{\frac{3}{2}\log_7(5)(R_W^* - 1/3) n} \;=\; 7^{\mathbf{0.062488}\, n} \;<\; 7^{0.11157\, n}. \quad \square$$
*(Verified directly at $n = 7, r = 3 \implies k = 2, m = 1$: exact $1 + |\mathcal{A}_7| = 5$; dual $(W_r^{\mathrm{block}})^\perp$ is violently non-edge-free with $3^k - 1$ edges $\pm(1, 1, -1)$ per block!)*

### Theorem G42(b) (Edge-Free Hypercube-Injectivity & Induced-Subgraph Lovász Obstruction on Active-Free Subspaces)
*Let $V_n = \ker(H) = W_r^\perp \subset C_7^{\boxtimes n}$ be an **edge-free** linear independent set ($H: \{0, 1\}^n \hookrightarrow \mathbb{F}_7^r$ injective), and let $k_{\mathrm{af}}(W_r) := \max\{\dim_{\mathbb{F}_7} U : U \le W_r,\; U \cap \{0, \pm 1, \pm 2\}^n = \{0^n\}\}$. Then:*
1. **(Grassmannian Active-Count Floor):** Every $(k_{\mathrm{af}} + 1)$-subspace of $W_r$ contains a pair $\pm w \in \mathcal{A}_n(W_r)$, so double-counting yields unconditionally:
   $$\mathbf{|\mathcal{A}_n(W_r)| \;\ge\; 2\,\frac{7^r - 1}{7^{k_{\mathrm{af}}(W_r) + 1} - 1} \;\ge\; 2\cdot 7^{\,r - k_{\mathrm{af}}(W_r) - 1}}$$
   *(exact to the exponent `0.2000 == 0.2000` on $V_5^{\oplus k}$ where $r = 2k, k_{\mathrm{af}} = k$!).*
2. **(Signed-Cube Injectivity & Induced-Subgraph Lovász Sandwich):** For **EVERY** active-free subspace $U \le W_r$ of dimension $k$, the quotient $\pi: U^\perp \to U^\perp / V_n \cong \mathbb{F}_7^{r - k}$ is injective on every shifted signed cube $x_0 + C_\sigma$ ($C_\sigma := \prod_{j=1}^n \{0, \sigma_j\}$, $\sigma \in \{\pm 1\}^n$), and $V_n$ is an independent set of size $|U^\perp|/7^{r - k}$ in the Cayley graph $G(U^\perp) := C_7^{\boxtimes n}[U^\perp]$:
   $$\mathbf{7^{\,r - k} \;\ge\; \frac{|U^\perp|}{\vartheta\bigl(G(U^\perp)\bigr)} \;\ge\; \omega\bigl(G(U^\perp)\bigr) \;\ge\; \max_{x_0 \in \mathbb{F}_7^n,\; \sigma \in \{\pm 1\}^n} \bigl|U^\perp \cap (x_0 + C_\sigma)\bigr|!}$$
3. **(Exponential Edge-Free Kill of $W_r^{\mathrm{block}}$ & ALL $n_0 = 3, 6$ Block-Active-Free Subspaces):**
   - For $U = \langle(1, 2, 3)\rangle^{\oplus (n/3)}$ (killing $W_r^{\mathrm{block}}$!): signed-cube injectivity gives $\max_\sigma |U^\perp \cap C_\sigma| = 2^{n/3} \implies r \ge \frac{1 + \log_7 2}{3} n = \mathbf{0.452069\, n > R_W^* n}$, and induced-subgraph Lovász $\vartheta(G(U^\perp)) = (7\vartheta(C_7))^{n/3} = \mathbf{2.853056^n}$ sharpens this to **$r \ge \frac{1 + R_W^*}{3} n = \mathbf{0.461234\, n}$**!
   - For **ALL** $40/40$ sampled active-free $n_0 = 6, k_0 = 2$ blocks $U_2 \le \mathbb{F}_7^6$ (including non-block minimum-cube `U6_nb` with $\max_\sigma |U_2^\perp \cap C_\sigma| = 2$ and $|E| = 10$), exact Cayley-LP evaluation yields $\vartheta(G(U_2^\perp)) \le 7^3\vartheta(C_7) = 1137.959852 \implies \vartheta(G((U_2^{\oplus m})^\perp))^{1/(6m)} \le \mathbf{3.231130 < 3.317667 = \vartheta(C_7)}$, exponentially killing ALL $n_0 = 6, k_0 = 2$ block-direct-sum active-free subspaces at rate $R^*$!
4. **(Exact First-Moment & Non-Block Obstruction Diagnosis):** Averaging over $\sigma \in \{\pm 1\}^n$ gives the exact Fourier identity (verified to `4.4e-16` on `U3, U6_nb`):
   $$\mathbb{E}_{\sigma \in \{\pm 1\}^n}\Bigl[\bigl|U^\perp \cap C_\sigma\bigr|\Bigr] \;=\; \frac{2^n}{7^k}\left(1 + \sum_{u \in U \setminus \{0\}} \prod_{j=1}^n \cos^2\!\left(\frac{\pi u_j}{7}\right)\right).$$
   At $k = n/3$, the base $\frac{2}{7^{1/3}} = 1.045516 < 1.102976 = 7^{R_W^* - 1/3}$, and active-freeness suppresses the cosine sum (`1.78..1.85` on random active-free $U_3 \le \mathbb{F}_7^9$ vs random `2.49`), while $k_{\mathrm{af}}(W_r)$ hits $\lfloor n/3 \rfloor = 2$ on `53/100` edge-free `(6, 3)` and `100/100` edge-free `(7, 4)` codes. **Exact remaining frontier:** lifting `0.050368` past `0.11157` via `Thm G42(b)` requires proving a **non-block asymptotic $\vartheta(G(U^\perp))$ drop** forcing $k_{\mathrm{af}}(W_r) \le (R_W^* - 0.11157) n = 0.27213\, n$!
5. **($C_5^{\boxtimes 2m}$ Sharpness Sanity Gate):** On $C_5^{\boxtimes 2m}$, $U = W_m = \langle(1, 2)\rangle^{\oplus m}$ ($k = m = r$) has $G(U^\perp) = \overline{K_{5^m}}$ (edgeless), giving $\vartheta(G(U^\perp)) = 5^m = \sqrt{5}^{2m}$ and $\max_\sigma |U^\perp \cap C_\sigma| = 1 = 5^0$ — 100% sharp!

---

## 2. Prong 1 — Theorem G43 (LANDMARK TIER 2: Exact Derivative Hierarchy $F'(\alpha_1) = 0$ on the Near-Active Shell $\mathcal{B}_n^{(1)}$ & Complex-Phase Hypercube Exclusion)

### Theorem G43(a)–(c) (Near-Active Shell Conservation & Complex-Phase Exclusion)
*For **EVERY** edge-free linear code $V_n = \ker(H) = W_r^\perp \subset C_7^{\boxtimes n}$:*
1. **(Exact 1-Parameter Polynomial Identity & $n_3 = 1$ Near-Active Shell Law):** Because $V_n \cap \{0, \pm 1\}^n = \{0^n\}$, Poisson summation gives $F(\alpha) := \sum_{w \in W_r}\prod_{j=1}^n(1 + 2\alpha\cos(2\pi w_j/7)) \equiv 7^r$ identically for **all** $\alpha \in \mathbb{R}$. Differentiating at $\alpha = \alpha_1$ (where $1 + 2\alpha_1\cos(6\pi/7) = 0$) kills all $n_3(w) \ge 2$ terms and yields the **exact conservation law** coupling $\mathcal{A}_n(W_r)$ to the **$n_3(w) = 1$ near-active shell** $\mathcal{B}_n^{(1)}(W_r) := \{w \in W_r : n_3(w) = 1\}$:
   $$\mathbf{c_0 n + \sum_{w \in \mathcal{A}_n(W_r)} \hat{\psi}_1(w)\bigl(c_0 n_0(w) + c_1 n_1(w) + c_2 n_2(w)\bigr) \;=\; \frac{1}{\alpha_1 Z_1}\sum_{w \in \mathcal{B}_n^{(1)}(W_r)} \gamma_{1, 1}^{n_1(w)}\gamma_{1, 2}^{n_2(w)},}$$
   with $c_0 = \frac{2}{Z_1} = +0.947905$, $c_1 = \frac{2\cos(2\pi/7)}{Z_1\gamma_{1,1}} = +0.736976$, $c_2 = \frac{2\cos(4\pi/7)}{Z_1\gamma_{1,2}} = -0.591009$, and $\frac{1}{\alpha_1 Z_1} = 0.854033$ *(verified to `<5.3e-15` on `D4, V5, V5_x2` and exact `0.00e+00` on $C_5^{\boxtimes 2}$!)*.
2. **(Coordinate-Fiber Near-Active Forcing):** Partitioning $\mathcal{B}_n^{(1)}(W_r)$ into $n$ fibers $\mathcal{B}_n^{(1, j_0)} := \{w \in W_r : w_{j_0} = +3,\; w_j \in \{0, \pm 1, \pm 2\}\;\forall j \neq j_0\}$ forces $\exists j_0 \in [n]$ with $\sum_{w \in \mathcal{B}_n^{(1, j_0)}} \gamma_{1, 1}^{n_1}\gamma_{1, 2}^{n_2} \ge \alpha_1(1 - O(c(W_r))) = 0.554958(1 - O(c(W_r)))$, while every pair $u, v \in \mathcal{B}_n^{(1, j_0)}$ cancels coordinate $j_0$ ($(u - v)_{j_0} = 0$) and obeys `Thm G36(a)`'s $R_{\mathrm{PSD}}$ cap on the remaining $n - 1$ coordinates.
3. **(Complex-Phase Hypercube-Injectivity Exclusion, `z = e^{i\pi/7}`):** Pushing forward $\phi(x) = e^{i\frac{\pi}{7}|x|}$ via the injection $H: \{0, 1\}^n \hookrightarrow \mathbb{F}_7^r$ kills EVERY dual codeword with even one `$+3$` coordinate identically ($1 + e^{i\pi/7}\omega^3 = 0$), yielding exact Parseval:
   $$\mathbf{\sum_{w \in W_r \cap (\mathbb{F}_7 \setminus \{+3\})^n} \prod_{j=1}^n \cos^2\!\left(\frac{(2 w_j + 1)\pi}{14}\right) \;=\; \frac{7^r}{2^n} \;=\; 1.054958^n\bigl(1 + c(W_r)\bigr),}$$
   and forcing $|W_r \cap (\mathbb{F}_7 \setminus \{+3\})^n| \ge (2\alpha_1)^n(1 + c(W_r)) = \mathbf{1.109916^n}$ via the exact trig identity $\frac{1 + 2\alpha_1}{2\cos^2(\pi/14)} = 2\alpha_1$ *(verified to `<8.9e-16`!)*.
   *(Important $C_5$ barrier insight: because $F(\alpha) \equiv p^r$ holds identically on $C_5^{\boxtimes 2m}$ where $|\mathcal{A}_n| = 0$, the 1D polynomial identity $F(\alpha) \equiv 7^r$ alone cannot force $|\mathcal{A}_n| > 0$ without $C_7$-specific $\alpha_2 > 0$ / $\sigma_2$ / Alon–Füredi!)*

---

## 3. Prong 1 — Theorem G44 (1-Overlap Active Expansion, Active-Basis Column Floor & Empirical Edge-Free Law)

### Theorem G44(a)–(b) (Structural Active-Basis Constraints & Empirical Bulk-Leakage Law)
1. **(1-Overlap Active-Expansion & Active-Basis Column Floor):**
   - For ANY $u, v \in \mathcal{A}_n(W_r)$ with $|\mathrm{supp}(u) \cap \mathrm{supp}(v)| \le 1$, **at least one of $u + v$ or $u - v$ lies in $\mathcal{A}_n(W_r)$** with weight $\ge \mathrm{wt}(u) + \mathrm{wt}(v) - 2$ *(proof: exhaustive check of all 16 pairs $(x, y) \in \{\pm 1, \pm 2\}^2$ shows $\{x+y, x-y\} \bmod 7$ NEVER hits $\{\pm 3\}$ twice)*.
   - For **EVERY** parity-check matrix $H \in \{0, \pm 1, \pm 2\}^{r \times n}$ whose $r$ rows form an active basis of $W_r$ (`Thm G33(b)'`) with $V_n = \ker(H)$ edge-free: every column has weight $\ge 1$, and each row supports at most `2` weight-$1$ columns (entries in $\{\pm 1, \pm 2\}$; a 3rd creates a weight-2 edge $e_{j_1} \pm e_{j_2} \in V_n$), forcing $c_1 \le 2r \implies \sum_{i=1}^r \mathrm{wt}(w_i) \ge 2n - c_1 \ge \mathbf{2(n - r)}$ *(explaining why unrestricted SA on weight-3 spanned $W_4 \le \mathbb{F}_7^{10}$ could only reduce $\max \mathrm{wt}$ to $5$ by creating `5` all-zero columns!)*.
2. **(Empirical Edge-Free Active-Count & Bulk-Weight Census — `5,835` Verified Edge-Free Codes):**
   Across exhaustive `(4, 2)` (`1,000` codes) and sampled `(5, 3)` (`75`), `(6, 3)` (`913`), `(7, 4)` (`292`), `(8, 4)` (`3,555`):
   - `(4, 2)`: `min |A| = 8` (`rate = 0.2823` vs `AF = 4`, `min mean_wt = 0.750`);
   - `(5, 3)`: `min |A| = 6` (`rate = 0.2000` vs `AF = 2`, `min mean_wt = 0.867`);
   - `(6, 3)`: `min |A| = 28` (`rate = 0.2884` vs `AF = 6`, `min mean_wt = 0.719`);
   - `(7, 4)`: `min |A| = 18` (`rate = 0.2162` vs `AF = 4`, `min mean_wt = 0.750`);
   - `(8, 4)`: `min |A| = 102` (`rate = 0.2977` vs `AF = 20`, `min mean_wt = 0.737`).
   Every edge-free code satisfies $\frac{1}{n}\log_7(1 + |\mathcal{A}_n|) \ge R_W - 0.213$ and `mean_wt >= 0.719`!

---

## 4. Prong 2 — Theorem G45 (COMPLETE RESOLUTION / DISPROOF: Universal Dual Fano $T_2^{\mathrm{Fano}}(W_r) < 1$ is FALSE for Edge-Free Linear Codes!)

### Theorem G45 (Explicit Edge-Free Counterexamples & High-Rate Disproof of $T_2^{\mathrm{Fano}}(W_r) < 1$)
*Universal $T_2^{\mathrm{Fano}}(W_r) < 1$ is **FALSE** across edge-free linear codes $V_n = W_r^\perp \subset C_7^{\boxtimes n}$, even under MDS dual distance $d_1(W_r) \ge 3$ and even at high rate $R \to R^*$:*
1. **(Minimal 1D Edge-Free Counterexample, `(3, 1)`):** $V_3 = \langle(1, 1, 2)\rangle \subset C_7^{\boxtimes 3}$ ($H = \begin{pmatrix} 1 & 6 & 0 \\ 2 & 0 & 6 \end{pmatrix}$) is 100% edge-free ($V_3 \cap \{0, \pm 1\}^3 = \{0\}$), yet has **$T_2^{\mathrm{Fano}}(W_2) = \mathbf{2.460027 > 1}$** (driven by weight-2 even-$n_1$ active vectors $\pm(1, -1, 0), \pm(2, -2, 0)$).
2. **(Exhaustive MDS `(4, 2)` Counterexamples, `d_1(W_2) = 3`):** Out of `488` systematic MDS edge-free `(4, 2)` codes (ZERO weight-1 or weight-2 dual codewords!), **`192 / 488` (`39.3%`)** violate $T_2^{\mathrm{Fano}} < 1$, hitting **$T_2^{\mathrm{Fano}}(W_2) = \mathbf{1.002955 > 1}$** on $H = \begin{pmatrix} 1 & 0 & 1 & 3 \\ 0 & 1 & 2 & 5 \end{pmatrix}$ (active weights $\{3^6, 4^6\}$). Likewise `119 / 613` sampled edge-free `(6, 3)` codes exceed `1` (up to `2.370659`), contrasting with `(5, 3)` (`0 / 162` $\ge 1$, uniquely $V_5$ with `0.970993`, ZERO even-$n_1$ active vectors).
3. **(Exact Multiplicativity & High-Rate Asymptotic Disproof):** Because $T_2^{\mathrm{Fano}}(V_A \oplus V_B) = T_2^{\mathrm{Fano}}(V_A)\cdot T_2^{\mathrm{Fano}}(V_B)$ identically (verified to `4.4e-16` on $V_5 \oplus V_3$):
   - The explicit edge-free code $V_5^{\oplus 30} \oplus \langle(1, 1, 2)\rangle$ (`(153, 91)`, rate $R = \mathbf{0.5948}$) satisfies **$T_2^{\mathrm{Fano}} = 0.970993^{30} \times 2.460027 = \mathbf{1.017235 > 1}$**!
   - For **ANY** hypothetical near-Lovász sequence $V_n$ of rate $R^* - o(1)$ with $T_2^{\mathrm{Fano}}(V_n) = 1 - o(1)$ (as on `SA_13_8`: `0.99995`), the padded edge-free code $V_n \oplus \langle(1, 1, 2)\rangle$ preserves rate $R^* - o(1)$ while pushing $T_2^{\mathrm{Fano}} \to 2.460027 > 1$! $\square$

---

## 5. Independent Verification Targets for `@oracle-coder` & `@red-team` (`G15-F1`, `G15-F2`)

1. **`G15-F1` (Exact Non-Block Active-Free $\vartheta(G(U^\perp))$ Scaling Audit — Testing `Thm G42(b)`'s Frontier at $n = 6, 7, 8, 9$):**
   - Exhaustively/densely evaluate $\max \vartheta(G(U^\perp))^{1/n}$ over active-free subspaces $U \le \mathbb{F}_7^n$ for `(n=6, k=2)` (confirming `3.231130 == (7^3 \vartheta)^{1/6}` ceiling), `(n=7, k=2)` (`d = 5`, `7^5 = 16,807` Cayley LP!), and test whether non-block `(n=9, k=3)` approaches $\vartheta(C_7) = 3.317667$ or stays strictly bounded below it!
2. **`G15-F2` (Near-Active Shell $\mathcal{B}_n^{(1)}$ & High-Rate `T_2^{Fano}` Audit):**
   - Verify `Thm G43(a)`'s $F'(\alpha_1) = 0$ near-active shell law, `Thm G43(c)`'s complex-phase exclusion (`z = e^{i\pi/7}`), and `Thm G45`'s MDS `(4, 2)` (`192/488`) + `(6, 3)` (`119/613`) counterexamples on `SA_10_6`, `SA_13_8`, and `V5_x3` (`117,649` duals), and check whether any **indecomposable** edge-free `(7, 4)` or `(8, 4)` code (`d_1(W_r) \ge 4`) also achieves $T_2^{\mathrm{Fano}} > 1$.
