# r2_p1g4_w1 — Odd-Cycle Hyperbolic Power-Sum Conjecture (`proved (written proof)`)

**Pod:** `pod1_transplant` / **Subteam:** `g4_hyperbolic_and_torus`  
**Status:** `proved (written proof)` (`is_candidate = false`, `gate_passed = false`)  
**Closest obstruction bucket:** **Bucket 33** (closes the open odd-cycle hyperbolic power-sum conjecture from `p2_w12` Family 5 for **all** integers $k \ge 1$, including all $k \ge 3$).

---

## Theorem (Odd-Cycle Hyperbolic Power-Sum Bound — All $k \ge 1$)

Let $k \ge 1$ be any integer and set $n := 2k + 1$. For every $u = (u_1, \dots, u_n) \in [-1, \infty)^n$ satisfying
$$p_{2m-1}(u) := \sum_{i=1}^n u_i^{2m-1} = 0 \qquad (1 \le m \le k),$$
we have
$$\max_{1 \le i \le n} u_i \le \sec\!\left(\frac{\pi}{n}\right),$$
with equality **if and only if**, up to permutation,
$$u_j = \frac{\cos(2\pi j / n)}{\cos(\pi / n)} \qquad (j = 0, 1, \dots, n - 1).$$

### Corollary (Non-Hermitian Hyperbolic Odd-Cycle Lock, Bucket 33)

Let $M \in \mathbb{C}^{n \times n}$ ($n = 2k+1 \ge 3$) be **any** matrix (possibly non-Hermitian, non-symmetrizable, or with negative/complex entries) satisfying $M_{vv} = 1$ and $M_{uv} = 0$ on non-edges of $C_n$. If $\det(tI_n - M)$ has all $n$ roots real and nonnegative ($\lambda_1, \dots, \lambda_n \in \mathbb{R}_{\ge 0}$), then $\lambda_{\max}(M) \le 1 + \sec(\pi/n) = \vartheta(\overline{C_n})$, equivalently $n / \lambda_{\max}(M) \ge \vartheta(C_n)$.

*Proof of Corollary:* Set $A := M - I_n$ and $u_i := \lambda_i - 1 \in [-1, \infty)$. Since $\operatorname{girth}(C_n) = n$, $C_n$ contains no closed odd walk of length $2m-1 \le 2k-1$, so $p_{2m-1}(u) = \operatorname{Tr}(A^{2m-1}) = 0$ for all $1 \le m \le k$. Apply the Theorem. $\square$

*(Scope note: this locks single odd cycles $C_{2k+1}$ unconditionally, including $C_7$. It does **not** by itself bound $C_7^{\boxtimes d}$ for $d \ge 2$, because $C_7^{\boxtimes d}$ has girth $3$ and admits closed odd walks of length $3$.)*

---

## Complete Written Proof

Relabel so $-1 \le u_1 \le u_2 \le \dots \le u_n$. Set $s^* := \sec(\pi/n) > 1$. If $u_n \le 1$, then $u_n < s^*$ strictly and we are done. Assume henceforth that
$$u_n \ge s^* > 1.$$

### Step 1: Newton / Schur reduction to a shifted monic odd polynomial

Let $f(x) := \prod_{i=1}^n (x - u_i) = \sum_{r=0}^n (-1)^r e_r x^{n-r}$ ($e_0 = 1$). By Newton's identities,
$$r e_r = \sum_{j=1}^r (-1)^{j-1} e_{r-j} p_j(u) \qquad (1 \le r \le n).$$
**Claim 1:** $e_{2m-1} = 0$ for all $1 \le m \le k$.  
*Proof:* Strong induction on odd $r \in \{1, 3, \dots, 2k-1\}$. For $r = 1$, $e_1 = p_1(u) = 0$. For odd $r \ge 3$, assume $e_s = 0$ for all odd $s < r$. In each term $(-1)^{j-1} e_{r-j} p_j(u)$: if $j$ is odd (so $1 \le j \le 2k-1$), $p_j(u) = 0$ by hypothesis; if $j$ is even, $r - j$ is odd with $1 \le r - j < r$, so $e_{r-j} = 0$ by the inductive hypothesis. Thus $r e_r = 0$, hence $e_r = 0$. *(Identically, $r h_r = \sum_{j=1}^r h_{r-j} p_j$ forces all odd complete homogeneous symmetric polynomials $h_1 = h_3 = \dots = h_{2k-1} = 0$, and $p_n = n e_n$.)*

Setting $c := e_n = \prod_{i=1}^n u_i$ (as $(-1)^n = -1$) and $g(x) := x^n + \sum_{m=1}^k e_{2m} x^{n-2m}$, we obtain
$$f(x) = g(x) - c, \qquad g \text{ monic and odd of degree } n = 2k+1.$$

### Step 2: Critical-point localization and weak interlacing

Let $v_1 < \dots < v_d$ be the distinct roots of $f$ with multiplicities $m_1, \dots, m_d$ ($\sum_{s=1}^d m_s = n$). Since $f' = g'$, each $v_s$ is a root of $g'$ of multiplicity at least $m_s - 1$, and by Rolle's theorem each open interval $(v_s, v_{s+1})$ contains at least one root of $g'$. These account for $\sum_{s=1}^d (m_s - 1) + (d - 1) = n - 1 = 2k = \deg(g')$ roots, so $g'$ has no other roots. Listing the $2k$ real roots of $g'$ (with multiplicity) as $y_1 \le y_2 \le \dots \le y_{2k}$ yields the exact weak interlacing
$$u_1 \le y_1 \le u_2 \le y_2 \le \dots \le u_{2k} \le y_{2k} \le u_{2k+1}.$$
In particular, $y_1 \ge u_1 \ge -1$. Because $g$ is odd, $g'$ is even, so $y_{2k+1-r} = -y_r$ for all $1 \le r \le 2k$. Thus $y_{2k} = -y_1 \le 1$, and all $2k$ critical points of $g$ lie in $[-1, 1]$.

### Step 3: Positivity of $c$ and endpoint bounds

- Since $u_i \ge -1$ for all $i$ and $n$ is odd, $f(-1) = \prod_{i=1}^n (-1 - u_i) \le 0$, so $g(-1) \le c$, i.e., $-g(1) \le c$.
- Since all roots of $g'$ lie in $[-1, 1]$ and $g$ is monic, $g'(x) > 0$ for all $x > 1$. Because $u_n > 1$, the mean value theorem gives $g(1) < g(u_n) = c$.

Adding gives $0 < 2c$, so **$c > 0$** and $-c \le g(1) < c$. Define the normalized odd degree-$n$ polynomial
$$h(x) := \frac{g(x)}{c}.$$
Then $h$ has positive leading coefficient, is strictly increasing on $(-\infty, y_1]$ and on $[y_{2k}, \infty)$, and satisfies
$$h(u_n) = 1, \qquad h(-1) \le 1, \qquad h(1) \ge -1.$$

### Step 4: Extrema bounds and strict separation of critical points

For each $r \in \{1, \dots, 2k\}$, weak interlacing makes $f(y_r) = \prod_{i=1}^r (y_r - u_i) \prod_{i=r+1}^{n} (y_r - u_i)$ a product of $r$ nonnegative and $n - r$ nonpositive factors, so $(-1)^{n-r} f(y_r) \ge 0$, i.e., $(-1)^{r-1}(h(y_r) - 1) \ge 0$.
- If $r$ is **odd**, this gives $h(y_r) \ge 1$.
- If $r$ is **even**, then $r' := 2k + 1 - r \in \{1, \dots, 2k\}$ is **odd**, so $h(y_{r'}) \ge 1$. By oddness of $h$ and symmetry $y_{r'} = -y_r$, we get $-h(y_r) = h(-y_r) = h(y_{r'}) \ge 1$, hence $h(y_r) \le -1$.

No two consecutive $y_r$ can coincide (otherwise $1 \le h(y_r) \le -1$). Therefore
$$-1 \le y_1 < y_2 < \dots < y_{2k} \le 1$$
are strictly distinct (and $y_k < 0 < y_{k+1}$).

### Step 5: Chebyshev comparison and multiplicity-aware alternation count

Define the odd degree-$n$ polynomial
$$q^*(x) := T_n\!\left(x \cos\frac{\pi}{n}\right), \qquad D(x) := h(x) - q^*(x),$$
where $T_n(\cos\theta) = \cos(n\theta)$. Note that:
1. $\deg(D) \le n = 2k + 1$, and $D$ is odd.
2. $|q^*(x)| \le 1$ for all $x \in [-1, 1]$ (as $|x\cos(\pi/n)| \le \cos(\pi/n) < 1$).
3. $q^*(1) = \cos(\pi) = -1$, $q^*(-1) = +1$, $q^*(s^*) = T_n(1) = +1$, $q^*(-s^*) = -1$.
4. $(q^*)'(1) = n\cos(\pi/n)\,U_{n-1}(\cos(\pi/n)) = n\cos(\pi/n)\frac{\sin\pi}{\sin(\pi/n)} = 0$, and by evenness $(q^*)'(-1) = 0$.
5. Because $y_{2k} \le 1 < s^* \le u_n$ and $h$ is strictly increasing on $[y_{2k}, \infty)$, we have $h(s^*) \le h(u_n) = 1$, so $D(s^*) \le 0$ (strict if $u_n > s^*$), and by oddness $D(-s^*) \ge 0$ (strict if $u_n > s^*$).

We use two elementary facts for a nonzero real polynomial $D$ (denoting the multiplicity of a root $x$ by $m(x)$ and the root count in $(a, b)$ with multiplicity by $R(a, b)$):
- **Parity Lemma:** If $D(a) \ne 0$ and $D(b) \ne 0$ ($a < b$), then $R(a, b)$ is even if $D(a)D(b) > 0$ and odd if $D(a)D(b) < 0$.
- **Double-root properties (M1, M2):**
  - **(M1)** If $y_r \in (-1, 1)$ and $D(y_r) = 0$, then $m(y_r) \ge 2$. *(For odd $r$, $h(y_r) \ge 1 \ge q^*(y_r)$ forces $q^*(y_r) = 1$, an interior local maximum of $q^*$ on $[-1, 1]$, so $(q^*)'(y_r) = 0 = h'(y_r)$ and $D'(y_r) = 0$. For even $r$, $h(y_r) \le -1 \le q^*(y_r)$ forces $q^*(y_r) = -1$, an interior local minimum of $q^*$, so again $D'(y_r) = 0$.)*
  - **(M2)** If $y_1 = -1$ (equivalently $y_{2k} = 1$), then $D(-1) = D(1) = 0$ with $m(-1) \ge 2$ and $m(1) \ge 2$. *(Here $h(-1) \le 1$ and $h(y_1) \ge 1$ force $h(-1) = 1 = q^*(-1)$; moreover $h'(-1) = h'(y_1) = 0 = (q^*)'(-1)$, so $D'(-1) = 0$, and oddness gives $m(1) \ge 2$.)*

Suppose for contradiction that $D \not\equiv 0$. We show $D$ has at least $2k + 3 = n + 2$ roots in $[-s^*, s^*]$ counted with multiplicity, contradicting $\deg(D) \le n$.

- **Case A: $y_{2k} < 1$ (equivalently $y_1 > -1$).**  
  Set $z_0 = -s^* < z_1 = -1 < z_2 = y_1 < \dots < z_{2k+1} = y_{2k} < z_{2k+2} = 1 < z_{2k+3} = s^*$. By Steps 3–5, $(-1)^i D(z_i) \ge 0$ for all $0 \le i \le 2k+3$, with $m(z_i) \ge 2$ whenever $D(z_i) = 0$ and $2 \le i \le 2k+1$ (by M1).  
  If $D(z_i) = 0$ for all $i$, then the root count is $\ge 1 + 1 + 4k + 1 + 1 = 4k + 4 > n$.  
  Otherwise let $0 \le i_1 < \dots < i_t \le 2k+3$ be all indices with $D(z_i) \ne 0$, and partition $[-s^*, s^*]$ into the disjoint sets $[-s^*, z_{i_1})$, $(z_{i_p}, z_{i_{p+1}})$ ($1 \le p < t$), and $(z_{i_t}, s^*]$:
  - *Left tail $[-s^*, z_{i_1})$:* target $i_1$. Holds trivially for $i_1 = 0$; for $i_1 = 1$, $m(z_0) \ge 1$; for $i_1 = 2$, $m(z_0) + m(z_1) \ge 2$; for $i_1 \ge 3$, $m(z_0) + m(z_1) + \sum_{i=2}^{i_1-1} m(z_i) \ge 1 + 1 + 2(i_1 - 2) = 2i_1 - 2 \ge i_1$ (if $i_1 = 2k+3$, $\ge 4k+3 > 2k+3$).
  - *Right tail $(z_{i_t}, s^*]$:* target $2k + 3 - i_t$, identical by symmetry.
  - *Interior gap $(z_a, z_b)$ of length $j = b - a \ge 1$:* target $j$. Let $s = |\{a+1, \dots, b-1\} \cap \{1, 2k+2\}| \in \{0, 1, 2\}$. Then $R(z_a, z_b) \ge s + 2(j - 1 - s) = 2j - 2 - s$, and $R(z_a, z_b) \equiv j \pmod 2$ by the Parity Lemma since $\operatorname{sgn}(D(z_a)D(z_b)) = (-1)^j$.
    - $j = 1$: odd $\implies R \ge 1 = j$.
    - $j = 2$: $s \le 1 \implies R \ge 1$ and even $\implies R \ge 2 = j$.
    - $j \ge 3$, $s \le 1$: $R \ge 2j - 3 \ge j$.
    - $s = 2$: forces $a = 0, b = 2k+3, j = 2k+3$, giving $R \ge 1 + 4k + 1 = 4k + 2 > 2k + 3 = j$ (as $k \ge 1$).

  Summing targets yields $\ge i_1 + (i_t - i_1) + (2k + 3 - i_t) = 2k + 3 = n + 2$ roots, contradiction.

- **Case B: $y_{2k} = 1$ (equivalently $y_1 = -1$).**  
  Set $w_0 = -s^* < w_1 = -1 < w_2 = y_2 < \dots < w_{2k-1} = y_{2k-1} < w_{2k} = 1 < w_{2k+1} = s^*$. By M2, $D(w_1) = D(w_{2k}) = 0$ with $m(w_1), m(w_{2k}) \ge 2$. For $2 \le i \le 2k-1$, $(-1)^{i-1} D(w_i) \ge 0$ with $m(w_i) \ge 2$ if $D(w_i) = 0$ (by M1), and $D(w_0) \ge 0$, $D(w_{2k+1}) \le 0$.  
  If $D(w_i) = 0$ for all $i$, then the root count is $\ge 4k > 2k + 1 = n$.  
  Otherwise let $0 \le i_1 < \dots < i_t \le 2k+1$ be all indices with $D(w_i) \ne 0$ (note $1, 2k \notin \{i_1, \dots, i_t\}$), and partition $[-s^*, s^*]$ as above. Assign each piece its index length ($i_1$, $b - a$, or $2k + 1 - i_t$) **plus** $1$ for each of $\{w_1, w_{2k}\}$ it contains, so targets sum to $(2k + 1) + 1 + 1 = 2k + 3 = n + 2$:
  - *Contains neither $w_1$ nor $w_{2k}$:* empty tail ($0 \ge 0$), or interior gap $(w_a, w_b)$ ($2 \le a < b \le 2k-1$, $j = b - a$): $j = 1$ gives opposite signs ($R \ge 1$); $j \ge 2$ gives $R \ge 2(j - 1) \ge j$.
  - *Contains $w_1$ only:* either left tail $[-s^*, w_b)$ ($2 \le b \le 2k-1$), target $b + 1$, with $R \ge m(w_0) + \sum_{i=1}^{b-1} m(w_i) \ge 1 + 2(b - 1) = 2b - 1 \ge b + 1$; or first interior gap $(w_0, w_b)$ ($2 \le b \le 2k-1$), target $b + 1$, with $R \ge 2(b - 1)$ (so $\ge b + 1$ for $b \ge 3$, and for $b = 2$ we have $D(w_0) > 0 > D(w_2)$ so $R$ is odd and $\ge 2$, hence $R \ge 3 = b + 1$).
  - *Contains $w_{2k}$ only:* symmetric twin (for $a = 2k - 1$, $D(w_{2k-1}) > 0 > D(w_{2k+1})$).
  - *Contains both $w_1$ and $w_{2k}$:* $R \ge \sum_{i=1}^{2k} m(w_i) \ge 4k > 2k + 1 = n$, immediate contradiction.

  Summing targets yields $\ge 2k + 3 = n + 2$ roots, contradiction.

Therefore **$D \equiv 0$**, i.e., $h(x) = T_n(x \cos(\pi/n))$. Thus $h(s^*) = 1$. Since $y_{2k} \le 1 < s^* \le u_n$ and $h$ is strictly increasing on $[y_{2k}, \infty)$ with $h(u_n) = 1$, we conclude **$u_n = s^* = \sec(\pi/n)$**. Comparing leading coefficients gives $c = 2^{-(n-1)} \cos^{-n}(\pi/n)$, so
$$f(x) = \frac{T_n(x\cos(\pi/n)) - 1}{2^{n-1}\cos^n(\pi/n)},$$
whose roots (with multiplicity) are uniquely $u_j = \cos(2\pi j / n) / \cos(\pi/n)$ for $j = 0, \dots, n - 1$ (since $T_n(t) - 1 = (t - 1) V_k(t)^2$, where $V_k(\cos\theta) = \sin((k + \tfrac{1}{2})\theta)/\sin(\theta/2)$ vanishes simply at $\theta = 2\pi j/n$, $j = 1, \dots, k$, with $j = k$ giving $t = -\cos(\pi/n)$ i.e. $x = -1$). $\square$

---

## Summary of Status Separation

### Proved (`proved (written proof)`)
- The complete Odd-Cycle Hyperbolic Power-Sum Theorem and equality characterization for **all** $k \ge 1$ (closing `p2_w12`'s open conjecture for all $k \ge 3$ and recovering $k = 1, 2$).
- The Corollary locking every non-Hermitian, real-nonnegative-spectrum matrix fitting $C_{2k+1}$ at $\lambda_{\max}(M) \le 1 + \sec(\pi/(2k+1)) = \vartheta(\overline{C_{2k+1}})$.

### Exact Arithmetic (`script.py` -> `output.json`, `fractions.Fraction`)
All 7 cases $k = 1, \dots, 7$ verified with zero rounding:

| $k$ | $n=2k+1$ | $T_n(t)-1 = (t-1)V_k(t)^2$ | Exact $e_{2m-1}=p_{2m-1}=h_{2m-1}=0$ | $p_n(t)$ | $e_n(t)$ |
|---:|---:|:---:|:---:|:---:|:---:|
| 1 | 3 | Exact | Exact | $3/4$ | $1/4$ |
| 2 | 5 | Exact | Exact | $5/16$ | $1/16$ |
| 3 | 7 | Exact | Exact | $7/64$ | $1/64$ |
| 4 | 9 | Exact | Exact | $9/256$ | $1/256$ |
| 5 | 11 | Exact | Exact | $11/1024$ | $1/1024$ |
| 6 | 13 | Exact | Exact | $13/4096$ | $1/4096$ |
| 7 | 15 | Exact | Exact | $15/16384$ | $1/16384$ |

### Numerical Verification (`script.py` -> `output.json`, Python 3.15 `-W error`)
Extremal sign patterns, KKT polynomial $P(x) = -c \prod_{j=1}^{k-1}(x^2 - x_j^2)$ (normalized by $P(s^*)= -1$), and continuous Chebyshev-LP gap $T_{2k-1}(s) \le 2k$:

| $k$ | $n$ | $\sec(\pi/n)$ | $\vartheta(C_n)$ | `#pos / #neg` | $P(-1)=-\frac{1}{2}\sec(\frac{\pi}{n})$ | $T_{2k-1}(s^*)$ vs $2k$ | Cont. LP excess ratio | Fuzz valid `(A, B, u_1=-1)` |
|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|
| 1 | 3 | `2.0000000000` | `1.0000000000` | `1 / 2` | `-1.000000` | `2.0000` vs `2` | `1.000x` | `(69, 0, 9)` |
| 2 | 5 | `1.2360679775` | `2.2360679775` | `3 / 2` | `-0.618034` | `3.8460` vs `4` | `1.042x` | `(42, 31, 14)` |
| 3 | 7 | `1.1099162642` | `3.3176672074` | `3 / 4` | `-0.554958` | `5.1539` vs `6` | `1.140x` | `(32, 25, 11)` |
| 4 | 9 | `1.0641777725` | `4.3600895814` | `5 / 4` | `-0.532089` | `6.1000` vs `8` | `1.235x` | `(35, 16, 6)` |
| 5 | 11 | `1.0422171162` | `5.3863029120` | `5 / 6` | `-0.521109` | `6.8097` vs `10` | `1.322x` | `(35, 19, 12)` |
| 6 | 13 | `1.0299278309` | `6.4041685629` | `7 / 6` | `-0.514964` | `7.3598` vs `12` | `1.403x` | `(26, 12, 4)` |
| 7 | 15 | `1.0223405949` | `7.4171482480` | `7 / 8` | `-0.511170` | `7.7977` vs `14` | `1.477x` | `(29, 11, 4)` |

Across all valid fuzzed polynomials ($k=1..7$), `max(u_n - s*) = 0.00e+00`, `min(c/|g(1)|) = 1.0000`, `min((-1)^i D(z_i)) >= -9.59e-12`, and all matrix-corollary samples obey `lambda_max <= 1 + sec(pi/n)`.

### Killed / Insufficient Approaches
- **Continuous Markov–Krein / Chebyshev odd-polynomial LP** ($T_{2k-1}(s) \le 2k$): strictly weaker than $\sec(\pi/(2k+1))$ for all $k \ge 2$ (continuous excess $(s_{\mathrm{cont}}-1)/(s^*-1)$ grows from `1.042x` at $k=2$ to `1.477x` at $k=7$, and diverges as $\sim (\log(4k)/\pi)^2$ as $k \to \infty$), because it ignores atom quantization ($2k+1$ unit masses).
- **Naive KKT dual polynomial $P(x) = -c\prod(x^2-x_j^2)$:** satisfies local second-order optimality (`P(-1) = -s*/2 < 0`, all `P'(x_j) < 0`) but its antiderivative $F_{\mathrm{odd}}$ takes unequal values at $-1$ and $x_j$ (not a global linear separator).
- **Odd-cycle power-sum relaxation as a $\Theta(C_7)$ upper-bound candidate:** **killed / locked at $\vartheta$** for all $C_{2k+1}$ ($k \ge 1$) by the Theorem above.

---

## Reproducing

```bash
OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
