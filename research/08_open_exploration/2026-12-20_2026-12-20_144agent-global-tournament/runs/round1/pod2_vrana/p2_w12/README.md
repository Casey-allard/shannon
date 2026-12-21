# p2_w12 — Non-Hermitian Matrix-Pencil & Determinant-Capacity Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (`is_candidate = false`, `gate_passed = false`)  
**Closest obstruction buckets:** Buckets 3, 6, 15, 16 (breaks Hermitian/PSD symmetrization of Bucket 3 and avoids cubic Gårding Hessian concavity of Bucket 6; tests all variants directly).

> **Note on `gate_result.json`:** `checks/verify_candidate.py` exits `0` with `passed: true` on `evaluate.py` **strictly due to floating-point rounding** (`gate3.C7_below_vartheta` margin `8.881784197001252e-16`; `gate3.Cbar7_above_vartheta` CLARABEL residual `2.692005729443281e-09`). Mathematically, the Family 5 optimum equals $\vartheta(C_7) = 3.3176672073940954$ with **zero margin**. We therefore honestly record `is_candidate = false` and `gate_passed = false`.

## Summary of 6 Families Audited (`script.py` -> `output.json`)

| Family | Construction | Exact Key Numbers | Verdict & Status |
|---|---|---|---|
| **1. Accretive Matrix Determinant Lemma** | Non-Hermitian fitting $M$ ($M_{vv}=1$, $M_{uv}=0$ on $\overline{E}$, $M+M^H \succ 0$), $\mathbf{1}^\top M^{-1}\mathbf{1}$ | $K_2$ skew $a=2$: $\mathbf{1}^\top M^{-1}\mathbf{1} = 0.4 < 1$, $e_1^\top M^{-1} e_1 = 0.2 < 1$; $C_5$ skew $a=2$: $e_{\{0,2\}}^\top M^{-1} e_{\{0,2\}} = 0.970297 < 2$. | **killed** — `proved (written proof)`: $\operatorname{Re}(M^{-1}) \preceq (\operatorname{Re} M)^{-1}$ goes the wrong direction for Schur-complement validity. |
| **2. Non-Hermitian $B$ ($\Delta \cup \overline{E} = 1$)** | $\rho(B)$, $\operatorname{Re}_{\max}(B)$, $\|B\|_{\mathrm{op}}$, $w(B)$ | $P_3$ ($\alpha=2$) with $B(t) = \bigl(\begin{smallmatrix}1&-t&1\\t&1&t\\1&-t&1\end{smallmatrix}\bigr)$ at $t = 1/\sqrt{8}$: $\rho(B) = \operatorname{Re}_{\max}(B) = 1.5 < 2$. General $C_5$: $\rho = 1.297496 < 2$; $C_7$: $\rho = 2.246763 < 3$. Circulants collapse to $\vartheta$. | **killed** — `proved (written proof)` on $P_3$; `numerical` on $C_5, C_7$; $\|B\|_{\mathrm{op}}, w(B)$ collapse to $\vartheta$ (Bucket 3). |
| **3. Oblique-Idempotent Pencil** | $P_G(x) = I_r + \sum_v x_v E_v$, $E_v = u_v w_v^\top$, $E_v^2 = E_v$, $E_u E_v = 0$ on $\overline{E}$, handle ratio | $\overline{K}_2$: $E_1=\bigl(\begin{smallmatrix}1&s\\0&0\end{smallmatrix}\bigr), E_2=\bigl(\begin{smallmatrix}0&-s\\0&1\end{smallmatrix}\bigr)$, $E_1+E_2=I_2$. Distinct unit $c \ne d$: `0.1106 < 2` even at $\kappa=1$. Same $c=d$: `0.50002 < 2` at $\kappa=5$. | **killed** — `proved (written proof)` (breaks $\overline{K}_2 \ge 2$ for $\kappa > 1$ / $c \ne d$; locks to $\vartheta$ at $c=d,\kappa=1$, Bucket 15). |
| **4. Gurvits Operator Capacity** | $\operatorname{cap}(\Phi_G) = \inf_{X \succ 0} \det(\sum_v E_v X E_v^H)/\det X$ | $\overline{K}_2, \overline{K}_3$: `cap = 1.0 < m`; $\mathrm{GL}_r(\mathbb{C})$ similarity diff $= 0.0$ across all 6 graphs ($C_5$: `3.939247`, $C_7$: `2.181427`, $\overline{C_7}$: `9.956517`). | **killed** — `proved (written proof)` ($\mathrm{GL}$-invariance makes non-Hermitian similarity invisible; detects only `ncrank`, Buckets 2 & 16 / Cycle 28 Thm A28.1). |
| **5. Real-Spectrum Hyperbolic Fitting $M$** | Arbitrary non-Hermitian $M$ fitting $G$ with $\det(tI-M)$ hyperbolic and $\operatorname{spec}(M) \subset \mathbb{R}_{\ge 0}$, $\psi_{\mathrm{RS}}(G) = \inf \|V\|/\lambda_{\max}(M)$ | Odd-power-sum relaxation matches $\vartheta(\overline{C_n}) = 1 + \sec(\pi/n)$: $C_5$: `2.236067977500` (`+2.19e-13`), $C_7$: `2.109916264175` (`+3.55e-15`), $C_9$: `2.064177772476` (`+1.82e-14`), $C_{11}$: `2.042217116226` (`+1.78e-14`). Non-symmetrizable search on $C_5, C_7$ never beats $\vartheta(\overline{C_n})$. | **locked at $\vartheta$** — `proved (written proof)` for $C_5$; `numerical` for $C_7, C_9, C_{11}$ (new non-Hermitian hyperbolic odd-cycle barrier). |
| **6. Acyclic DAG Pencil $\det(M - \lambda c d^\top)=0$** | Lower-triangular + $I$ (all eigenvalues $1 \in \mathbb{R}_{\ge 0}$) | $K_2$ with $M=\bigl(\begin{smallmatrix}1&0\\10&1\end{smallmatrix}\bigr)$: $\mathbf{1}^\top M^{-1}\mathbf{1} = -8 < 1$. SDP anchors verified: $C_5 = 2.236067978908$, $C_7 = 3.317667206889$, $\overline{C_7} = 2.109916266867$, $G_{27} = 9.0000000266$. | **killed** — `proved (written proof)` on $K_2$. |

## What Is Proved (`proved (written proof)`)

**Theorem (Non-Hermitian Hyperbolic $C_5$ Lock):** Let $M \in \mathbb{C}^{5 \times 5}$ be *any* matrix (possibly non-Hermitian, non-symmetrizable, or with negative entries) satisfying $M_{vv} = 1$ and $M_{uv} = 0$ on non-edges of $C_5$. If $\det(t I_5 - M)$ is hyperbolic with all five roots real and nonnegative ($\lambda_1, \dots, \lambda_5 \in \mathbb{R}_{\ge 0}$), then $\lambda_{\max}(M) \le \sqrt{5}$ (equivalently $5/\lambda_{\max}(M) \ge \sqrt{5} = \vartheta(C_5)$).

*Proof:* Set $u_i = \lambda_i - 1 \in [-1, \infty)$. Because $\operatorname{girth}(C_5) = 5$, $(M - I_5)$ has no closed walks of length 1 or 3, so $\sum_{i=1}^5 u_i = 0$ and $\sum_{i=1}^5 u_i^3 = 0$. Suppose for contradiction that $s := u_5 > U_5 := \sqrt{5} - 1$. Then $u_1, u_2, u_3, u_4 \in [-1, \infty)$ satisfy $\sum_{i=1}^4 u_i = -s$ and $\sum_{i=1}^4 u_i^3 = -s^3$, so $s \le 4$. Let $m_4(s) := \min\{\sum_{i=1}^4 u_i^3 : u_i \ge -1, \sum_{i=1}^4 u_i = -s\}$.

For any pair $(a, b)$ with $a > 0$ and $b \in (-1, 0)$, the sum-preserving perturbation $h(t) = (a+t)^3 + (b-t)^3$ has $h''(t) = 6(a+b)$. If $a + b \le 0$, $h$ is concave/linear and attains its minimum at a boundary ($b - t = -1$ or $a + t = 0$). If $a + b > 0$, $h$ is strictly convex with minimum at $a + t^* = b - t^* = (a+b)/2 > 0$ (moving $b$ into $(0, \infty)$). Thus, together with strict convexity of $u^3$ on $[0, \infty)$ and strict concavity on $[-1, 0]$, a global minimizer consists of $k$ copies of $-1$, $z$ copies of $0$, and either (i) $m \ge 1$ copies of $a = (k-s)/m > 0$, or (ii) $m = 0$ and at most one $b \in (-1, 0)$ (so $s \in [k, k+1]$). Since $s > U_5 > 1$, we have $k \ge 2$ in case (i) and $k \ge 1$ in case (ii):

- Case (i), $(k, m) = (2, 2)$ ($s \in (U_5, 2]$): $-2 + 2\bigl(\frac{2-s}{2}\bigr)^3 + s^3 = \frac{3}{4}s(s^2 + 2s - 4) > 0$.
- Case (i), $(k, m) = (2, 1), z = 1$ ($s \in (U_5, 2]$): $-2 + (2-s)^3 + s^3 = 6(s-1)^2 > 0$.
- Case (i), $(k, m) = (3, 1)$ ($s \in (U_5, 3]$): $-3 + (3-s)^3 + s^3 = 9(s - \frac{3}{2})^2 + \frac{15}{4} > 0$.
- Case (ii), $k \in \{1, 2, 3\}$ ($s \in (U_5, 4] \cap [k, k+1]$): $-k - (s-k)^3 + s^3$ equals $3s(s-1) > 0$ ($k=1$), $6(s-1)^2 > 0$ ($k=2$), and $9(s-\frac{3}{2})^2 + \frac{15}{4} > 0$ ($k=3$), with endpoint $s = 4$ giving $-4 + 64 = 60 > 0$.

Hence $m_4(s) + s^3 > 0$ for all $s \in (\sqrt{5}-1, 4]$, contradicting $\sum_{i=1}^4 u_i^3 + s^3 = 0$. $\square$

## What Is Only Numerical (`numerical`)

- For $C_7, C_9, C_{11}$, the pure odd-power-sum real-root relaxation $\max \{ 1 + u_{\max} : u \in [-1, \infty)^{2k+1},\ \sum u_i^{2m-1} = 0\ (1 \le m \le k) \}$ matches $\vartheta(\overline{C_{2k+1}}) = 1 + \sec(\pi/(2k+1))$ to $\le 2\times 10^{-14}$ under multi-start SLSQP, with no feasible point exceeding $\vartheta(\overline{C_n})$ found across boundary-pinning checks $k = 0..5$ on $C_7$. A general elementary proof for all odd $n = 2k+1 \ge 7$ remains open (conjectured true).
- General non-symmetrizable real-spectrum matrix searches on $C_5$ (`2.190046 < 2.236068`) and $C_7$ (`2.092529 < 2.109916`) found no point beating $\vartheta(\overline{C_n})$.

## Reproducing

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error ../../../../../checks/verify_candidate.py --manifest manifest.json --json-out gate_result.json
```
