# r2_p6_w18 — Independent $\mathbb{Z}[\rho]$ Verification of Irrationality of $\vartheta(C_7)^d$

- **Pod:** `pod6_redteam`
- **Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)
- **Command:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`
- **Files:** `script.py` (stdlib only), `output.json`, `submission.json`, `README.md`

---

## Summary of Results

### 1. Proved (Written Proof — All $d \ge 1$)

Let $\rho = 2\cos(\pi/7)$. Its minimal polynomial over $\mathbb{Q}$ is $f(x) = x^3 - x^2 - 2x + 1$ with discriminant $\Delta = 49 = 7^2$, so $\mathbb{Q}(\rho)/\mathbb{Q}$ is a cyclic Galois cubic field ($\operatorname{Gal} = \langle \sigma \rangle \cong C_3$) with ring of integers $\mathcal{O}_K = \mathbb{Z}[\rho]$ and automorphisms:
- $\sigma(\rho) = 2\cos(3\pi/7) = -1 - \rho + \rho^2$
- $\sigma^2(\rho) = 2\cos(5\pi/7) = 2 - \rho^2$

Since $\vartheta(C_7) = \frac{7\rho}{2+\rho}$ and $(2+\rho)(\rho^2 - 3\rho + 4) = 7$ (with $N(2+\rho) = 7$, $N(\rho) = -1$):
- $\theta = \vartheta(C_7) = -1 + 6\rho - 2\rho^2 \in \mathbb{Z}[\rho]$, minimal polynomial $m_1(x) = x^3 + 7x^2 - 49x + 49$ ($\Delta = 153664 = 49 \cdot 56^2$).
- $\overline{\theta} = \vartheta(\overline{C_7}) = 7/\theta = 5 + 2\rho - 2\rho^2 \in \mathbb{Z}[\rho]$, minimal polynomial $x^3 - 7x^2 + 7x + 7$ (Eisenstein at $p = 7$).
- **Norm formulas (all $d \ge 1$):**
  $$N_{\mathbb{Q}(\rho)/\mathbb{Q}}(\vartheta(C_7)^d) = (-49)^d = (-1)^d \cdot 7^{2d}, \qquad N_{\mathbb{Q}(\rho)/\mathbb{Q}}(\vartheta(\overline{C_7})^d) = (-7)^d.$$
- **All-$d$ irrationality and non-integrality:** On $(-2, \infty)$, $t \mapsto \frac{7t}{2+t}$ is strictly increasing (derivative $\frac{14}{(2+t)^2} > 0$). Because $\rho_3 \in (-2, -1)$ and $0 < \rho_2 < \rho_1 < 2$, we have
  $$\theta_3 < 0 < \theta_2 < \theta_1 < 7 < |\theta_3|.$$
  Hence for **every** integer $d \ge 1$, $0 < \theta_2^d < \theta_1^d < |\theta_3|^d$, so $\sigma(\theta_1^d) = \theta_2^d \ne \theta_1^d$. Since $[\mathbb{Q}(\rho):\mathbb{Q}] = 3$ is prime, $\theta_1^d$ has exact degree $3$ over $\mathbb{Q}$ ($\mathbb{Q}(\vartheta(C_7)^d) = \mathbb{Q}(\rho)$), all three Galois conjugates are pairwise distinct, and $\vartheta(C_7)^d \notin \mathbb{Q}$ (in particular $\vartheta(C_7)^d \notin \mathbb{Z}$).
- **Ramification cross-check:** $(7) = \mathfrak{p}^3$ with $\mathfrak{p} = (2+\rho)$, $\theta = (-3 + 9\rho - 4\rho^2)\pi^2$ (norm of unit factor is $-1$), so $v_\mathfrak{p}(\theta^d) = 2d$. When $3 \nmid d$, $3 \nmid v_\mathfrak{p}(\theta^d)$ gives an independent proof of irrationality. When $3 \mid d$, $\theta^3 / 49 = -5 + 14\rho - 6\rho^2$ is a non-trivial real unit of norm $-1$ ($\ne \pm 1$), so $(\theta^3/49)^{d/3} \ne \pm 1$.

### 2. Exact Arithmetic (`computer-assisted (exact arithmetic)` — $d = 1 \dots 20$)

`script.py` verifies every property in exact Python `int` arithmetic in $\mathbb{Z}[\rho]$ and exact `fractions.Fraction` root bisection (260 iterations, width $2^{-260} \approx 5.398 \times 10^{-79}$):

- All 20 powers $d = 1 \dots 20$:
  - `(b_d, c_d) != (0, 0)` in $\mathbb{Z}[\rho]$ (non-integer).
  - All 3 Galois conjugates $\theta^d, \sigma(\theta^d), \sigma^2(\theta^d)$ pairwise distinct and satisfy $\sigma(\theta^d) = \sigma(\theta)^d$, $\sigma^2(\theta^d) = \sigma^2(\theta)^d$.
  - $N(\theta^d) = (-49)^d$, $N(\overline{\theta}^d) = (-7)^d$, $\theta^d \overline{\theta}^d = 7^d$.
  - Minimal polynomial $m_d(x) = x^3 - T_d x^2 + S_d x - N_d$ annihilates all 3 conjugates, matches trace recurrences and $S_d = (-7)^d \operatorname{Tr}(\overline{\theta}^d)$, and passes exhaustive Rational Root Theorem checks over all **880** signed divisors $\pm 7^k$ ($0 \le k \le 2d$), proving irreducibility over $\mathbb{Q}$.
  - $\Delta(m_d) = 49 \cdot [\mathbb{Z}[\rho]:\mathbb{Z}[\theta^d]]^2$, cross-checked against the exact $3\times 3$ basis-change determinant.
  - $v_7(T_d) \ge \lceil 2d/3 \rceil$, $v_7(S_d) \ge \lceil 4d/3 \rceil$, $v_7(N_d) = 2d$.
  - Exact certified `floor` and `ceil` bracketed by `Fraction` intervals (and confirmed by sign change of $m_d$); $d = 1 \dots 7$ match `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E3 exactly: `[3, 11, 36, 121, 401, 1333, 4424]`.
  - Distance to nearest integer satisfies the exact Liouville lower bound $|n - \theta_1^d| \ge 1 / (|n - \theta_2^d|\,|n - \theta_3^d|)$ for all $d = 1 \dots 20$.

Selected exact rows (full $d = 1 \dots 20$ table in `output.json`):

| $d$ | Norm $(-49)^d$ | $\lfloor \vartheta(C_7)^d \rfloor$ | $v_7(T_d, S_d, N_d)$ | $\mathrm{dist}(\theta_1^d, \mathbb{Z})$ | Liouville LB |
|---:|---:|---:|:---:|---:|---:|
| 1 | `-49` | `3` | `(1, 2, 2)` | `0.317667207394` | `3.971e-2` |
| 2 | `2401` | `11` | `(2, 3, 4)` | `0.006915699018` | `8.645e-4` |
| 3 | `-117649` | `36` | `(2, 4, 6)` | `0.482716730816` | `1.795e-5` |
| 7 | `-678223072849` | `4424` | `(6, 12, 14)` | `0.148957960520` | `8.046e-12` |
| 14 | `459986536544739960976801` | `19573094` | `(12, 20, 28)` | `0.002223153252` | `6.460e-23` |
| 20 | `6366805760909027985741435139224001` | `26100955285` | `(14, 27, 40)` | `0.006905097737` | `1.997e-32` |

Minimum distance to an integer across $d = 1 \dots 20$: `0.002223153252` at $d = 14$.

### 3. Numerical Cross-Check (`numerical`)

Independent 120-digit `Decimal` calculation (Machin's formula for $\pi$, Taylor series for $\cos$) and `math.cos` float64 cross-check confirm all three conjugates match their exact `Fraction` brackets:
- $\theta_1 = 3.31766720739409539273\ldots$ (`float64` diff `4.441e-16`)
- $\theta_2 = 1.27412667908544935641\ldots$ (`float64` diff `4.441e-16`)
- $\theta_3 = -11.59179388647954474914\ldots$ (`float64` diff `1.776e-15`)
- 120-digit Vieta errors: `|sum - (-7)| = 2.300e-118`, `|e2 - (-49)| = 1.100e-117`, `|prod - (-49)| = 1.300e-117`.

### 4. What Is NOT Proved / Scope Limit

- **Not a $\Theta(C_7)$ upper-bound improvement:** This proves $\alpha(C_7^{\boxtimes d}) \le \lfloor \vartheta(C_7)^d \rfloor < \vartheta(C_7)^d$ strictly at every finite $d \ge 1$, but does **not** prove $\Theta(C_7) < \vartheta(C_7)$, because $\lfloor \vartheta(C_7)^d \rfloor^{1/d} \to \vartheta(C_7)$ as $d \to \infty$.
- **Not formalized in Lean in this seat:** This directory contains the Python exact-arithmetic verification and written proof only (no `.lean` file).
