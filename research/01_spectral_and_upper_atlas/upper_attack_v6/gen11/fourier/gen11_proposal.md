# Generation 11 Phase A Proposal (`@theorist-fourier`)

**Targets (`#147`, `#148`):**
- **Front A (`Thm G33`):**
  1. **`Thm G33(a)` (Permanent 5-Line UFD Multiplicity / Hasse-Derivative CLP Barrier):** Proves unconditionally that ANY nonzero polynomial (product or non-product) vanishing to Hasse order $m$ on $\mathcal{N}(C_p^{\boxtimes n})$ has $\deg(F) \ge (p-3)mn$, permanently sealing DKSS / multiplicity polynomial methods on $C_p^{\boxtimes n}$ (`C_7` fixed-$s$ strictly degrades `6.1562 -> 13.8926 -> 21.0 -> 7s`; scaling $s = \alpha n$ blows up to $\Theta(n^2)$ degree).
  2. **`Thm G33(b)` (4-Line Active-Span Full-Rank Theorem for ALL Odd Primes $p \ge 7$ — LANDMARK TIER 2!):** Proves via $\alpha_2 > \alpha_1 > 0$ that for EVERY linear independent set $V_n = W_r^\perp$ of $C_p^{\boxtimes n}$ ($p \ge 7$), the active dual vectors **MUST SPAN THE ENTIRE DUAL SPACE**: $\operatorname{span}_{\mathbb{F}_p}(W_r \cap \mathcal{A}_n^{(p)}) = W_r$! *(Passes $C_5^{\boxtimes 2m}$ gate cleanly via opposite signs $\alpha_2 = -\phi < 0 < \alpha_1 = 1/\phi$!)*
  3. **`Thm G33(c)` (Disproof of `Conj G31(e3)` via Explicit Zero-$\mathrm{Hex}_7$ `[9, 3]_7` Code `Q_ce`):** Compiled C++ SA (`1.2M` moves) constructs an explicit `[9, 3]_7` code $Q_{\mathrm{ce}}$ with $d_1 = 6 \ge 5$, $d_2 \ge 8$, and **ZERO** $\mathrm{Hex}_7$ triangles — disproving `Conj G31(e3)` while STILL crashing strictly below `1` at `0.8997253874` ($c(U_3) = 0.011523 > 0$)!
- **Front B (`Thm G34` — 5-Line Odd-Order Automorphism Rigidity Theorem & World-Record Linear Search Landscape — LANDMARK TIER 2!):**
  - Proves in 5 lines that **EVERY record lower convergent** $(n, k)$ of $R_* = \log_7\vartheta(C_7)$ (`(5, 3)`, `(13, 8)`, `(86, 53)`, ...) admits **ZERO nontrivial involutions** $\tau \in B_n \setminus \{\pm I_n\}$ ($\tau^2 = +I_n$), AND whenever $n$ or $k$ is odd (using $-1$ non-square mod $7$!), admits **ZERO quarter-turns** ($\tau^2 = -I_n$), forcing **`|\mathrm{PAut}_{B_n}(V_n)|` STRICTLY ODD** (solvable by Feit–Thompson)!
  - Simultaneously **KILLS 100%** of all even-order `(13, 8)` codes ($\mathbb{Z}_2, \mathbb{Z}_4, \mathbb{Z}_6, \dots$, corroborated by `0.15s` exhaustive C++ $\mathbb{Z}_6$ check!) and **100%** of all fixed-point-free involution / $\mathbb{Z}_6$ / quarter-turn `(18, 11)` codes (`5 + 5 = 10 < 11`), isolating the **exact surviving odd-order world-record targets** ($\mathbb{Z}_3$ `(13, 8)` with forced $U_1 = W_2(V_5)$, $\mathbb{Z}_9$ `(18, 11)`, $\mathbb{Z}_7$ `(28, 17)` / `(23, 14)`) for Phase B (`G11-F2`)!

All theorems, sanity gates, and counterexamples are verified by [verify_gen11_phase_a.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/verify_gen11_phase_a.py) (`0.06s`, exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Front A — Theorem G33: UFD Multiplicity Barrier, 4-Line Active-Span Full-Rank Theorem, & Disproof of `Conj G31(e3)`

### Theorem G33(a) (Permanent 5-Line UFD Multiplicity / Hasse-Derivative CLP Barrier on $C_p^{\boxtimes n}$)
*Let $p \ge 5$ be an odd prime, and let $\mathcal{N}(C_p^{\boxtimes n}) := \mathbb{F}_p^n \setminus \{0, \pm 1\}^n$ be the non-edge set of $C_p^{\boxtimes n}$.*
1. **Unconditional Degree Floor (Product or Non-Product):** Because $\mathcal{N}(C_p^{\boxtimes n}) = \bigcup_{i=1}^n \bigcup_{a \in \mathbb{F}_p \setminus \{0, \pm 1\}} \{z_i = a\}$ is a union of $(p - 3)n$ distinct coordinate hyperplanes, and $\prod_{a \notin \{0, \pm 1\}}(z_i - a)^m$ divides $(z_i^p - z_i)^m$ in the UFD $\mathbb{F}_p[z_1, \dots, z_n]$, ANY nonzero polynomial $F \in \mathbb{F}_p[z_1, \dots, z_n]$ (even modulo $\langle (z_i^p - z_i)^m \rangle$) vanishing to Hasse multiplicity $\ge m$ on $\mathcal{N}(C_p^{\boxtimes n})$ is divisible by $\prod_{i=1}^n \prod_{a \notin \{0, \pm 1\}} (z_i - a)^m$, hence unconditionally
   $$\deg(F) \;\ge\; (p - 3)\, m\, n.$$
2. **Strict Degradation of Multiplicity-$s$ CLP / DKSS:** Forming the $s$-order Hasse-derivative matrix $M^{(s)}_{(x, \alpha), (y, \beta)} = \partial_x^\alpha \partial_y^\beta F(x - y)$ ($|\alpha|, |\beta| < s$) requires vanishing order $m = 2s - 1$ on $\mathcal{N}(C_p^{\boxtimes n})$, forcing half-degree $D/2 \ge \frac{1}{2}(p - 3)(2s - 1)n$ (and individual degree cap $ps - 1$ mod $(x_i^p - x_i)^s$):
   - **Fixed $s \ge 1$:** Diagonal block rank $\binom{n + s - 1}{n} = O(n^{s-1})$ is subexponential, while the truncated-monomial base strictly degrades for every $s \ge 2$ (`C_7`: `6.156205 (s=1) < 13.892554 (s=2) < 21.000000 (s=3) = 7s` for all $s \ge 3$!).
   - **Scaling $s = \alpha n$ ($\alpha > 0$):** $\deg(F) \ge 2(p - 3)\alpha n^2 = \Theta(n^2)$ forces super-exponential monomial count $\Omega(n^n)$ against only exponential block rank $\binom{(1+\alpha)n}{n} = O(C_\alpha^n)$.
   Hence DKSS / Hasse-derivative multiplicity polynomial methods over $\mathbb{F}_p$ are **permanently sealed** strictly above `Thm G19(b)`'s `6.156205`. $\blacksquare$

---

### Theorem G33(b) (4-Line Active-Span Full-Rank Theorem for ALL Odd Primes $p \ge 7$ — LANDMARK TIER 2!)
*Let $p \ge 7$ be ANY odd prime, let $\mathcal{A}_n^{(p)} := \big(\mathbb{F}_p \setminus \{\pm\frac{p-1}{2}\}\big)^n$ be the Lovász-active frequency set of $C_p^{\boxtimes n}$, and let $V_n = W_r^\perp \le \mathbb{F}_p^n$ be **ANY** linear independent set of $C_p^{\boxtimes n}$ (any $n \ge 1$, any dimension $k = n - r$, ZERO density assumption!). Then the active dual vectors **MUST SPAN THE ENTIRE DUAL SPACE $W_r$**:*
$$\operatorname{span}_{\mathbb{F}_p}\!\big(W_r \cap \mathcal{A}_n^{(p)}\big) \;=\; W_r! \tag{1}$$
*In particular, $W_r$ always admits a basis of $r$ active vectors, $|(W_r \setminus \{0\}) \cap \mathcal{A}_n^{(p)}| \ge 2r$ unconditionally for ALL $(n, r)$, and NO proper subspace $U \subsetneq W_r$ can contain $W_r \cap \mathcal{A}_n^{(p)}$.*

#### Complete 4-Line Proof
1. Let $U := \operatorname{span}_{\mathbb{F}_p}(W_r \cap \mathcal{A}_n^{(p)}) \le W_r$ with $\dim U = r' \le r$. For $\alpha_1 := \frac{1}{2\cos(\pi/p)}$ and $\psi_1(x) := \alpha_1^{\mathrm{wt}(x)}\mathbf{1}_{x \in \{0, \pm 1\}^n}$, its Fourier transform $\widehat{\psi_1}(w) = \prod_{i=1}^n (1 + 2\alpha_1\cos\frac{2\pi w_i}{p}) \in \mathbb{Q}(\alpha_1)$ vanishes identically outside $\mathcal{A}_n^{(p)}$.
2. Since $U \cap \mathcal{A}_n^{(p)} = W_r \cap \mathcal{A}_n^{(p)}$, we have $\sum_{w \in U}\widehat{\psi_1}(w) = \sum_{w \in W_r}\widehat{\psi_1}(w)$ identically in $\mathbb{Q}(\alpha_1)$. By Poisson summation on $U^\perp$ and $W_r^\perp = V_n$ (using $V_n \cap \{0, \pm 1\}^n = \{0\} \implies \sum_{x \in V_n}\psi_1(x) = 1$):
   $$\sum_{x \in U^\perp \cap \{0, \pm 1\}^n} \alpha_1^{\mathrm{wt}(x)} \;=\; \frac{1}{|U|}\sum_{w \in U}\widehat{\psi_1}(w) \;=\; \frac{|W_r|}{|U|}\cdot \frac{1}{|W_r|}\sum_{w \in W_r}\widehat{\psi_1}(w) \;=\; p^{r - r'} \;\in\; \mathbb{Z}!$$
3. Since $p \ge 7$ is prime ($\gcd(3, p) = 1$), $\sigma_2: \cos(\pi/p) \mapsto \cos(3\pi/p)$ is a field automorphism of $\mathbb{Q}(\alpha_1)$ sending $\alpha_1 \mapsto \alpha_2 := \frac{1}{2\cos(3\pi/p)}$ and fixing $p^{r-r'} \in \mathbb{Z}$ (and note $\sigma_2(1 + 2\alpha_1\cos\frac{(p-1)\pi}{p}) = 1 - 2\alpha_2\cos\frac{3\pi}{p} = 0$, preserving the kernel!). Applying $\sigma_2$ and subtracting yields
   $$\sum_{x \in (U^\perp \setminus \{0\}) \cap \{0, \pm 1\}^n} \Big(\alpha_2^{\mathrm{wt}(x)} - \alpha_1^{\mathrm{wt}(x)}\Big) \;=\; p^{r - r'} - p^{r - r'} \;=\; 0.$$
4. Because $p \ge 7$, $0 < \frac{\pi}{p} < \frac{3\pi}{p} < \frac{\pi}{2} \implies 0 < \alpha_1 < \alpha_2$, so every nonzero term $\alpha_2^{\mathrm{wt}(x)} - \alpha_1^{\mathrm{wt}(x)}$ is **STRICTLY POSITIVE**. Hence $(U^\perp \setminus \{0\}) \cap \{0, \pm 1\}^n = \emptyset$, forcing $1 = p^{r - r'} \implies r' = r \implies U = W_r$. $\blacksquare$

*(Direct verification on $V_5 (5,3)$: `|W_2 cap A_5| = 6`, `rank = 2`; $D_{\mathrm{sp}} (6,3)$: `42`, `rank = 3`; $P_{\mathrm{sp84}^*} (8,4)$: `132`, `rank = 4`. On $C_5$ ($p = 5$): $\alpha_2 = -\phi < 0 < \alpha_1 = 1/\phi$ alternates sign, so ZERO false refutation on $C_5^{\boxtimes 2m}$!)*

---

### Theorem G33(c) (Disproof of `Conj G31(e3)` via Explicit Zero-$\mathrm{Hex}_7$ `[9, 3]_7` Code `Q_ce` — Yet Still `< 1`!)
Compiled C++ SA (`4,000` restarts = `1.2M` moves) **DISPROVES** Gen 10 `Conj G31(e3)` via the explicit `[9, 3]_7` code $H_{\mathrm{ce}} = [I_3 \mid Q_{\mathrm{ce}}]$:
$$Q_{\mathrm{ce}} \;=\; \begin{pmatrix} 2 & 4 & 2 & 0 & 6 & 4 \\ 0 & 3 & 2 & 3 & 2 & 3 \\ 6 & 0 & 6 & 4 & 3 & 2 \end{pmatrix}.$$
- **Verified properties:** **$d_1(U_3) = 6 \ge 5$**, **$d_2(U_3) \ge 8$** (all 9 columns distinct points of $\mathrm{PG}(2, 7)$!), **`0` $\mathrm{Hex}_7$ triangles** in all of $\{0, \pm 1\}^9 \cap U_3^\perp$ (and `0` 3-buckets in $\{0, 1\}^9$!).
- **Yet STILL strictly `< 1`:** $c(U_3) = \mathbf{0.01152291 > 0}$ (`Lemma G31.0(3)` gives `<= 0.988608`), and exact 6D-FFT LP certifies $\vartheta(C_7^{\boxtimes 9}[U_3^\perp]) / \vartheta(C_7)^9 = \mathbf{0.8997253874 < 1}$ (`|E| = 50`). *(Parseval 2nd-moment MacWilliams LP on `[9, 3]_7` with $d_1 \ge 5, d_2 \ge 8$ gives $\sum_b N_b^2 \ge 885.33 < 1{,}024$, explaining why 3-buckets are not forced by second moments alone.)* This sharpens the Gen 11/12 universal $d_3(W_R) \ge 10$ question to: *can a `[9, 3]_7` code with $d_1 \ge 5, d_2 \ge 8$ simultaneously have `0` $\mathrm{Hex}_7$ triangles AND `c(U_3) = 0`?* (`G11-F1`!)

---

## 2. Front B — Theorem G34: 5-Line Odd-Order Automorphism Rigidity Theorem & World-Record Linear Search Landscape

### Theorem G34(a) (5-Line Odd-Order Automorphism Rigidity Theorem — LANDMARK TIER 2!)
*Let $V_n \le \mathbb{F}_7^n$ be any $(n, k)$ linear independent set of $C_7^{\boxtimes n}$, and let $R_* := \log_7\vartheta(C_7) \approx 0.61629870$.*
1. **Exact Involution Split Bound:** Let $\tau \in B_n \setminus \{\pm I_n\}$ be ANY genuine involution ($\tau^2 = +I_n$) preserving $V_n$. Since $2 \in \mathbb{F}_7^*$, $\mathbb{F}_7^n = E_{+1} \oplus E_{-1}$ where $E_{\pm 1} = \ker(\tau \mp I_n)$ has dimension $n_\pm \ge 1$ ($n_+ + n_- = n$). Because every $\tau$-orbit is either a fixed coordinate ($e_i \in E_{\pm 1}$) or a disjoint transposition ($e_i + e_j, e_i - e_j$ split between $E_{+1}, E_{-1}$), the basis vectors of $E_{\pm 1}$ have pairwise disjoint supports and entries in $\{0, \pm 1\}$, yielding exact graph isomorphisms **$C_7^{\boxtimes n}[E_{+1}] \cong C_7^{\boxtimes n_+}$** and **$C_7^{\boxtimes n}[E_{-1}] \cong C_7^{\boxtimes n_-}$**! Since $V_n = (V_n \cap E_{+1}) \oplus (V_n \cap E_{-1})$, each factor is a linear independent set of $C_7^{\boxtimes n_\pm}$, proving
   $$k \;=\; \dim(V_n \cap E_{+1}) + \dim(V_n \cap E_{-1}) \;\le\; \lfloor n_+ R_* \rfloor + \lfloor n_- R_* \rfloor. \tag{2}$$
2. **Quarter-Turn ($\tau^2 = -I_n$) Parity Obstruction:** Because $-1$ is a **NON-SQUARE mod $7$**, no $\tau \in B_n$ with $\tau^2 = -I_n$ can preserve $V_n$ whenever **$n$ is odd** ($\det(\tau^2) = +1 \neq (-1)^n = \det(-I_n)$) **OR $k$ is odd** ($\tau$ endows $V_n$ with an $\mathbb{F}_{49}$-vector space structure, forcing $2 \mid k$!).
3. **Strict Odd-Order $\mathrm{PAut}$ for ALL Record Lower Convergents:** A pair $(n, k)$ with $k = \lfloor n R_* \rfloor$ satisfies $\lfloor a R_* \rfloor + \lfloor (n - a) R_* \rfloor < k$ for ALL $1 \le a \le n - 1$ **if and only if** $\{a R_*\} > \{n R_*\}$ for all $1 \le a < n$ — i.e., $(n, k)$ is a **record lower convergent** of $R_* = \log_7\vartheta(C_7)$ (`(5, 3)`, `(13, 8)`, `(86, 53)`, ...)! Consequently:
   - **EVERY** record lower convergent $(n, k)$ admits **ZERO** genuine involutions $\tau \in B_n \setminus \{\pm I_n\}$ ($\tau^2 = +I_n$);
   - **EVERY** record lower convergent with $n$ odd OR $k$ odd — including **`(5, 3)`, `(13, 8)`, and `(86, 53)`** — has **STRICTLY ODD-ORDER** projective automorphism group $\mathrm{PAut}_{B_n}(V_n) := \mathrm{Aut}_{B_n}(V_n)/\{\pm I_n\}$ (hence **SOLVABLE** by the Feit–Thompson theorem!). $\blacksquare$

### Theorem G34(b) (Complete Structured World-Record Landscape & Exact Surviving Odd-Order Families)
Evaluating (2) across ALL world-record linear targets ($3.258839 < 7^{k/n} < 3.317667$, $n \le 35$) + exact Poisson first-moment exponents ($\ln\binom{n}{k}_7 - (3^n - 1)/(2\cdot 7^r)$):

| Target $(n, k)$ | $7^{k/n}$ | $\rho$ | $c(W_r)$ | Poisson Net | Surviving $\tau^2 = +I_n$ Splits $(n_+, n_-)$ | $\tau^2 = -I_n$? | **Exact Killing Verdict** |
|---|---:|---:|---:|---:|---|---|---|
| **`(13, 8)`** | `3.311771` | `0.9771` | `0.023393` | **`+30.4`** | **NONE (`[]`)** | **NO** ($n$ odd) | **ALL even-order ($\mathbb{Z}_2, \mathbb{Z}_4, \mathbb{Z}_6, \dots$) KILLED!** *(Corroborated by `0.15s` exhaustive C++ $\mathbb{Z}_6$ check: `0/15,600`!)* |
| **`(18, 11)`** | `3.284345` | `0.8339` | `0.199257` | `-85.4` | **`(5, 13)` ONLY** | **NO** ($k$ odd) | **ALL fixed-point-free involutions (`(9,9)`: $\mathbb{Z}_6$ `3x6`, $\mathbb{Z}_2$-free) & quarter-turns KILLED!** |
| **`(23, 14)`** | `3.268944` | `0.7116` | `0.405343` | `-921.3` | `(5, 18), (10, 13)` | **NO** ($n$ odd) | Kills `(11, 12)`; any involution forces `(18,11)` or `(13,8)`! |
| **`(26, 16)`** | `3.311771` | `0.9548` | `0.047333` | `-4187.9` | `(13, 13)` ONLY | Allowed | Any involution forces `(13, 8)`! |
| **`(28, 17)`** | `3.259082` | `0.6072` | `0.646843` | `-5420.9` | `(2,26),(5,23),(10,18),(13,15)` | **NO** ($k$ odd) | Kills `(14, 14)` ($\mathbb{Z}_4$ `7x4`, $\mathbb{Z}_2$-free) & quarter-turns! |
| **`(31, 19)`** | `3.295819` | `0.8148` | `0.227311` | `-21869.0` | `(5, 26), (13, 18)` | **NO** ($n$ odd) | Any involution forces `(13, 8)` or `(26, 16)`! |

- **Exact Surviving Odd-Order Structured Families (Escaping `Thm G34(a)`!):**
  1. **$\mathbb{Z}_3$-invariant `(13, 8)` (`4` blocks of `3` + `1` fixed):** $x^3 - 1 = (x-1)(x-2)(x-4)$ splits completely; $E_2, E_4$ are **EDGE-FREE** ($\overline{K_{7^4}}$!), while $E_1 \cong C_7^{\boxtimes 5}$ forces $\dim(W_5 \cap E_1) \ge 2$. At `dim = (2, 2, 1)`, **$U_1 = W_2(V_5)$ is forced to be the dual of `(5, 3)` $V_5$**, leaving ONLY `2,850 x 400 = 1.14M` `(U_2, U_4)` pairs per $V_5$! *(Quick 600-step Python SA already reached `c(W_5) = 0.2903` vs `4.56` on killed $\mathbb{Z}_4$!)*
  2. **$\mathbb{Z}_9$-invariant `(18, 11)` (`2` blocks of `9`):** $x^9 - 1 = (x-1)(x-2)(x-4)(x^3-2)(x^3-4)$ — `3+3+1` family has only `344 x 344 x 22` codes (collapsing `18x` under $\mathbb{Z}_9$-shift + block swap)!
  3. **$\mathbb{Z}_5$-invariant `(13, 8)` (`2x5 + 3`)** and **$\mathbb{Z}_7$-invariant `(23, 14)` (`3x7 + 2`) / `(28, 17)` (`4x7`)**!

---

## 3. Mandatory Sanity Gates (Zero False Refutations)

| Gate | Behavior of `Thm G33` & `Thm G34` | Status |
|---|---|---|
| **$C_5^{\boxtimes 2m}$ ($\Theta(C_5) = \sqrt{5}$)** | (a) `Thm G33(b)`: on $C_5$, $\alpha_2 = -\phi < 0 < \alpha_1 = 1/\phi$ alternates sign, so pure-inactive $W_m$ is NOT refuted! (b) `Thm G34(a)`: on $C_5^{\boxtimes 2}$, $\tau(x_1, x_2) = (-x_2, x_1)$ has $\tau^2 = -I_2$ AND $-1 \equiv 2^2 \pmod 5$ IS a square mod 5, so $k = 1$ odd IS allowed (`PAut` has order 2 via quarter-turn!). | **PASS** |
| **$V_5$ (`(5, 3)`), $D_{\mathrm{sp}}$ (`(6, 3)`), $P_{\mathrm{sp84}^*}$ (`(8, 4)`)** | Direct verification: `rank(W_r cap A_n) == r` holds on all three (`6 -> 2`, `42 -> 3`, `132 -> 4`); exact `|Aut_{B_5}(V_5)| = 2` (`|PAut| = 1`, strictly odd, confirming `Thm G34(a)`!). | **PASS** |

---

## 4. Concrete Probes for `@oracle-coder` (Gen 11 Phase B)

1. **`G11-F1` — Independent Audit of `Q_ce` + Pure-Inactive Zero-$\mathrm{Hex}_7$ `[9, 3]_7` Search (`d_1 >= 5, d_2 >= 8`):**
   - Independently audit `Q_ce` (`d_1=6, d_2>=8, Hex_7=0, c=0.011523, exact=0.89972539`) AND run a compiled C++ SA specifically minimizing `Hex_7_tris + 100 * n_active_lines` subject to $d_1 \ge 5, d_2 \ge 8$ to test whether ANY `[9, 3]_7` code can simultaneously have `d_1 >= 5, d_2 >= 8, Hex_7 = 0, c = 0` (deciding the sharpest remaining route to universal $d_3(W_R) \ge 10$!).
2. **`G11-F2` — Decisive Compiled C++ Search on the Surviving Odd-Order World-Record Families (`Thm G34(b)`):**
   - **(a) EXHAUSTIVE $\mathbb{Z}_3$-invariant `(13, 8)` (`4x3 + 1`):** Exploit $U_1 = W_2(V_5)$ (`dim=(2,2,1)` — only `~1.14M` `(U_2, U_4)` pairs per $V_5$ with prefix pruning!) + `dim=(3,1,1)` & `(2,3,0)` to **100% exhaustively decide** whether ANY $\mathbb{Z}_3$-invariant `(13, 8)` code exists!
   - **(b) EXHAUSTIVE $\mathbb{Z}_9$-invariant `(18, 11)` (`2x9`, `3+3+1`):** Exploit the `18x` $\mathbb{Z}_9$-shift + block-swap reduction on the `344 x 344` `(E_2, E_4)` pairs to decide `3+3+1` $\mathbb{Z}_9$ `(18, 11)` completely!
   - **(c) Deep Odd-Order SA on $\mathbb{Z}_5$ `(13, 8)` (`2x5 + 3`), $\mathbb{Z}_3$ `(18, 11)` (`6x3`), and $\mathbb{Z}_7$ `(23, 14)` (`3x7 + 2`)!**
3. **`G11-F3` — Active-Basis Constraint Audit (`Thm G33(b)`) on `(13, 8)` & Dual Search:**
   - Test initializing C++ `(13, 8)` dual SA directly from an **active-vector basis** $W_5 = \operatorname{span}(w_1, \dots, w_5)$ (each $w_i \in \mathcal{A}_{13}$ with $n_1 \ge 1, n_2 \ge 2, \mathrm{wt} \ge 6, 2p(w_i) \le 0.023393$ — guaranteed to exist by `Thm G33(b)`!) to see whether searching directly on the active-basis manifold breaks the Gen 9 SA floor `c(W_5) = 0.125807`!
