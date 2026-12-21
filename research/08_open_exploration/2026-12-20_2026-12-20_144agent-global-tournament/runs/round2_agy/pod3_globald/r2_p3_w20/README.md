# `r2_p3_w20` — Integer-$M$ Edge-Shell Gibbs KL Repair (`R2-P3-W20-INT-M-EDGE-SHELL-GIBBS-KL`)

Repairs `p3_w23`'s irrational-$|I|$ flaw (which assumed $M = \vartheta(C_7)^d \notin \mathbb{Z}$ and $\operatorname{supp}(q) \subseteq B_{\ge 1}$) by formulating and certifying the exact Donsker–Varadhan Gibbs KL lower bound on **all** $q^d - 1$ nonzero characters $\mathbb{Z}_q^d \setminus \{0\}$ for **literal integer** $M \in \{\lfloor \vartheta^d \rfloor, \lceil \vartheta^d \rceil\}$, using 100-digit directed-rounding `Decimal` interval arithmetic and exact integer $D_{2q}^d \rtimes S_d$ orbit multiplicities.

- **Status:** `computer-assisted (exact arithmetic)`
- **Candidate:** `is_candidate: false`, `gate_passed: false` (Gate v8 `25/26` checks pass; fails **solely** on `species1.c5_null_separation` because tight $C_5$ at $\lfloor \sqrt{5}^d \rfloor$ stays strictly positive).
- **Proves $\Theta(C_7) < \vartheta(C_7)$?** **No.**

---

## 1. Proved / Exact Results

1. **Exact irrationality of $\vartheta(C_7)^d$ ($d = 1\dots 12$):** Exact `Fraction` arithmetic in $\mathbb{Q}(\rho)$ ($\rho = 2\cos(\pi/7)$, $\rho^3 = \rho^2 + 2\rho - 1$) proves $\vartheta(C_7)^d = (7\rho/(2+\rho))^d \notin \mathbb{Q}$ (nonzero $\rho, \rho^2$ coordinates), hence never an integer.
2. **Exact algebraic Lovász embedding (all $q^d - 1$ nonzero orbit types, $d = 4\dots 7$):**
   $$\hat{K}_d(\chi) = \prod_{j=1}^d \bigl(1 + e_{\mathrm{Lov}} \cdot 2\cos(2\pi\chi_j/q)\bigr) = 1 + \sum_{r=1}^d e_{\mathrm{Lov}}^r \, e_r(\chi)$$
   is verified with `0` inside every 100-digit difference interval (`max_width <= 3.94e-95` for $C_7$, `<= 7.57e-93` for $C_5$). Thus exact edge-zero equalities $\mathbb{E}_q[e_r] = -\binom{d}{r}2^r/(q^d/M - 1)$ automatically force:
   $$\mathbb{E}_q[\hat{K}_d] = \bar{k}(q, d, M) := \frac{q^d/M - (q/\vartheta(C_q))^d}{q^d/M - 1}.$$
3. **Literal $M = \lceil \vartheta(C_7)^d \rceil \in \{122, 402, 1334, 4425\}$ (and $C_5$ odd $d=5,7$: $56, 280$) — exact infeasibility:**
   Since $\bar{k}.\mathrm{hi} < 0$ strictly while $\hat{K}_d \ge 0$ everywhere on $\mathbb{Z}_q^d \setminus \{0\}$, the explicit dual ray $\lambda(t) = -t(e_{\mathrm{Lov}}, e_{\mathrm{Lov}}^2, \dots, e_{\mathrm{Lov}}^d)$ certifies $D_{\mathrm{KL}}(q \| u) \ge t|\bar{k}| \to +\infty$ (checked across all $d = 4\dots 12$). This is strictly **Lovász's theorem (Bucket 3)** restated as Donsker–Varadhan infeasibility.
4. **Literal $M = \lfloor \vartheta(C_7)^d \rfloor \in \{121, 401, 1333, 4424\}$ — certified finite bounds (no $\operatorname{supp}(q) \subseteq B_{\ge 1}$ assumption!):**
   Here $\bar{k} > 0$, so $B_0$-leakage is allowed with exact Markov sandwich $s_0 = q(B_0 \setminus \{0\}) \in [\bar{k}/k_{\max,B_0},\, \bar{k}/k_{\min,B_0}]$. Using explicit dual vectors verified in 100-digit `Decimal` interval arithmetic (`D_lov` interval width $\le 6.22\times 10^{-43}$ on $C_7$, $\le 4.97\times 10^{-42}$ on $C_5$):

   | $d$ | $C_7$ $\lfloor \vartheta^d \rfloor$ | $C_7$ $\lceil \vartheta^d \rceil$ | $\bar{k}$ (floor) | $s_0^{\max}$ | $D_{\mathrm{full,LB}}$ | $D_{\mathrm{lov}}$ | $D_{\mathrm{exc,LB}}$ | $D_{\mathrm{cond},B_{\ge 1},\mathrm{LB}}$ | $\max q^*/\text{cap}$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | 4 | 121 | 122 (`infeas`) | `1.323e-3` | `4.11e-3` | `0.339174` | `0.291516` | **`0.047658`** | `0.047195` | `0.0298` |
   | 5 | 401 | 402 (`infeas`) | `2.403e-3` | `9.92e-3` | `0.234288` | `0.193539` | **`0.040749`** | `0.040166` | `0.0128` |
   | 6 | 1333 | 1334 (`infeas`) | `3.883e-4` | `2.13e-3` | `0.171663` | `0.139544` | **`0.032120`** | `0.032020` | `0.0060` |
   | 7 | 4424 | 4425 (`infeas`) | `3.385e-5` | `2.47e-4` | `0.123168` | `0.099216` | **`0.023952`** | `0.023942` | `0.0032` |

   *(Compare `p3_w23` irrational $M = \vartheta^d$: `0.047543, 0.040712, 0.032093, 0.023947`.)*
5. **Exact `C_5 @ sqrt(5)` control behavior (`floor(sqrt(5)^d) = {25, 55, 125, 279}`, `ceil = {25, 56, 125, 280}`):**

   | $d$ | $C_5$ $\lfloor \sqrt{5}^d \rfloor$ | $C_5$ $\lceil \sqrt{5}^d \rceil$ | $D_{\mathrm{full,LB}}$ | $D_{\mathrm{lov}}$ | $D_{\mathrm{exc,LB}}$ | $D_{\mathrm{cond},B_{\ge 1},\mathrm{LB}}$ | $\max q^*/\text{cap}$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | 4 | 25 (`exact`) | 25 (`exact`) | `0.152622` | `0.137201` | **`0.015421`** | `0.015421` | `0.0815` |
   | 5 | 55 | 56 (`infeas`) | `0.082924` | `0.071390` | **`0.011534`** | `0.011542` | `0.0451` |
   | 6 | 125 (`exact`) | 125 (`exact`) | `0.056365` | `0.047715` | **`0.008650`** | `0.008650` | `0.0265` |
   | 7 | 279 | 280 (`infeas`) | `0.033567` | `0.027679` | **`0.005888`** | `0.005888` | `0.0169` |

6. **Brute-force coordinate-by-coordinate cross-check ($d=4$, zero grouping):**
   - $C_7, M=121$ (all `2,400` modes of $\mathbb{Z}_7^4 \setminus \{0\}$): `0.339173676675` (`abs_diff = 2.22e-16`).
   - $C_5, M=25$ (all `544` modes of $B_{\ge 1}$): `0.015421319050` (`abs_diff = 2.91e-16`).

---

## 2. Numerical Audits (Not All-Code Bounds)

- **Extended $d = 4\dots 12$ scaling (`analysis_output.json`):** `C7_ceil` is infeasible at every $d = 4\dots 12$; `D_exc_LB / (3/7)^d` grows from `1.41x` ($d=4$) to `93.66x` ($d=12$); `C7/C5` excess ratio grows from `3.09x` to `5.96x`; minimizing Gibbs $q^*$ stays strictly below the pointwise Fourier cap (`max q*/cap` falls `0.0298 -> 0.0011`).
- **Full-lattice DFT audits of 9 zero-conflict witnesses (`analysis_output.json`):**
  Every witness passes `1_{0,1}^d * 1_I <= 1`, exact `e_1..e_d` (`<= 1.8e-15`), exact `K_hat = kbar` (`<= 5.0e-16`), Markov `s_0` enclosure, and every certified KL lower bound (including exact tight integer $C_5^4$ $M=25$: `D_obs=1.91690` vs `0.15262`; exact tight integer $C_5^6$ $M=125$: `D_obs=4.83628` vs `0.05637`; and new $C_7^6$ record $M=1118$: `D_obs=1.49003` vs `0.06956`, `exc_obs=1.44153` vs `0.02106`, `s_0=0.0459`).

*(Note on small-$M$ pole guard: when Markov $s_0^{\max} = \bar{k}/k_{\min,B_0} \ge 1$ — e.g. $C_7^7$ at $M=3670, 3686$ — `evaluate.py` sets `dkl_cond_b1_lb_nats = None` to avoid the $s_0 = 1$ linear-fractional pole.)*

---

## 3. What Fails / Is Killed

- **Gate v8 `species1.c5_null_separation` (`FAIL`):** `D_exc_LB` on tight $C_5$ at $\lfloor \sqrt{5}^d \rfloor$ is `0.015421, 0.011534, 0.008650, 0.005888 >> 1e-9` (Gate v8 passed `25/26` checks, failing solely here).
- **As a $\Theta(C_7) < \vartheta(C_7)$ obstruction (`killed`):** The $M = \lceil \vartheta^d \rceil$ infeasibility is pure Lovász $\vartheta$ (Bucket 3), and the $M = \lfloor \vartheta^d \rfloor$ minimizing Gibbs distribution $q^*$ satisfies the degree-2 edge-zero system, $\hat{K}_d = \bar{k}$, nonnegativity, and the pointwise Fourier cap with wide margin (`0.0298` down to `0.0032`). It is a certified **necessary** condition on Boolean independent sets, not an obstruction to $\Theta(C_7) = \vartheta(C_7)$.

---

## 4. Files & Reproduction

- `evaluate.py`, `output.json` — self-contained 100-digit interval-certified evaluator (`~1.8 s`)
- `manifest.json`, `gate_result.json` — Gate v8 manifest & result (`25/26` pass; fails only `species1.c5_null_separation`)
- `script.py`, `analysis_output.json` — $\mathbb{Q}(\rho)$ irrationality, $\hat{K}_d$ identity, $d=4$ brute-force check, $d=4\dots 12$ scaling, and 9-witness DFT audit
- `submission.json` — Round-2 submission record
