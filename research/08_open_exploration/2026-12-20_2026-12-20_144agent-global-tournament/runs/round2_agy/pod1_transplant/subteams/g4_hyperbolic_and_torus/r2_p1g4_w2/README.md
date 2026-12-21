# r2_p1g4_w2 — Odd-Cycle Hyperbolic Power-Sum Adversarial Counterexample Search

**Pod:** `pod1_transplant`  
**Subteam:** `g4_hyperbolic_and_torus`  
**Status:** `numerical` (`is_candidate = false`, `gate_passed = false`)  
**Closest obstruction buckets:** Buckets 3, 6, 33 (`p2_w12` odd-cycle hyperbolic fitting matrix relaxation)

## Target Conjecture (`p2_w12`, Bucket 33)

> For every integer $k \ge 2$ ($n = 2k+1$) and every $u \in [-1, \infty)^n$ satisfying
> $\sum_{i=1}^n u_i^{2m-1} = 0$ ($1 \le m \le k$), we have $u_{\max} \le \sec(\pi / (2k+1))$.

Because $\operatorname{span}\{t, t^3, \dots, t^{2k-1}\} = \operatorname{span}\{T_1(t), T_3(t), \dots, T_{2k-1}(t)\}$, all numerical searches were formulated in the well-conditioned Chebyshev basis $\sum_{i=1}^n T_{2m-1}(u_i) = 0$ ($1 \le m \le k$) and cross-checked directly on raw odd power sums.

## Summary of Results (`script.py` -> `output.json`, 151.56 s)

**Zero counterexamples found (0 certified in 80-digit `Decimal`)** for $k = 3, 4, 5, 6, 7, 8, 9$.

| $k$ | $n$ | $\sec(\pi/n)$ | 80-d power err | $\mu_{-1} = P(-1)$ | $\mu_{-1}/\sec$ | $H_{\mathrm{red}}$ $\lambda_{\max}$ | SLSQP diff (free) | $p=3$ max $s$ | $p=4$ max $s$ | DE+NM+TRF min err | NM err (`sec+5e-4`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 7 | `1.109916264174742` | `5.000e-79` | `0.5549581321` | `0.5000000000` | `-0.234113` | `+2.292e-13` | `1.00000001` | none | `4.87e-03` | `2.03e-02` |
| 4 | 9 | `1.064177772475912` | `2.700e-78` | `0.5320888862` | `0.5000000000` | `-0.132894` | `+4.818e-14` | `1.00000001` | none | `1.06e-01` | `1.96e-01` |
| 5 | 11 | `1.042217116226405` | `8.000e-79` | `0.5211085581` | `0.5000000000` | `-0.086334` | `+1.465e-14` | `1.00000000` | `1.00000079` | `1.55e+00` | `2.82e-01` |
| 6 | 13 | `1.029927830949728` | `9.000e-79` | `0.5149639155` | `0.5000000000` | `-0.060793` | `+2.844e-12` | `1.00000003` | `1.00000149` | `3.37e+00` | `7.00e-01` |
| 7 | 15 | `1.022340594865029` | `2.600e-78` | `0.5111702974` | `0.5000000000` | `-0.045197` | `+2.220e-16` | `1.00000002` | `1.00000044` | `3.36e+00` | `9.81e-01` |
| 8 | 17 | `1.017321837516788` | `5.000e-78` | `0.5086609188` | `0.5000000000` | `-0.034952` | `+3.997e-15` | `1.00000009` | `1.00000016` | `3.34e+00` | `2.24e+00` |
| 9 | 19 | `1.013827282710937` | `5.100e-78` | `0.5069136414` | `0.5000000000` | `-0.027850` | `+1.332e-15` | `1.00000000` | `1.00000038` | `2.10e+00` | `3.19e+00` |

*Note:* Tiny positive `SLSQP diff` values (`<= 2.844e-12`) reflect solver feasibility tolerance near the Lovász point, not counterexamples (none triggered the `> sec + 1e-7` certification threshold).

## Separation of Claims

### Proved (`proved (written proof)`)
1. **Continuous Chebyshev upper bound (all $k \ge 1$):** Since $T_{2k-1}(t) + 1 \ge 0$ for all $t \in [-1, \infty)$ and is a constant plus odd polynomial of degree $2k-1$, any feasible $u$ obeys $T_{2k-1}(u_{\max}) + 1 \le \sum_{i=1}^{2k+1}(T_{2k-1}(u_i)+1) = 2k+1$, hence
   $$u_{\max} \le s_{\mathrm{cont}}(k) := \cosh\!\left(\frac{\operatorname{arccosh}(2k)}{2k-1}\right).$$
   Moreover, this bound is sharp for the continuous-weight relaxation (realized by a nonnegative measure on the $k$ nodes $\cos((2j+1)\pi/(2k-1))$ where $T_{2k-1}=-1$), and its excess ratio $(s_{\mathrm{cont}}(k)-1)/(\sec(\pi/(2k+1))-1)$ grows monotonically (`1.1403` at $k=3$, `1.6120` at $k=9$, `2.1471` at $k=20$, `2.9599` at $k=50$, `3.7106` at $k=100$, asymptotically $\sim (\log 4k)^2/\pi^2 \to \infty$). Thus no single-polynomial lower-bound relaxation $c_0 + \sum c_m t^{2m-1} \ge 0$ can prove `p2_w12`'s conjecture.
2. **Sign-alternation / cancellation reduction for KKT points:** Canceling any $(+r, -r)$ pair to $(0,0)$ preserves all odd power sums and never changes $u_{\max} > 1$. For any regular local maximizer with even KKT polynomial $P(t) = Q(t^2) = c \prod_{j=1}^{k-1}(t^2 - r_j^2)$ ($0 \le r_1 < \dots < r_{k-1} \le s$, $c > 0$), the interior split direction $(1, -1)$ on any repeated interior value $x$ has second variation $-2 P'(x) = -4 x Q'(x^2) \le 0$, forcing alternating signs on repeated interior magnitudes.

### Exact / 80-digit Arithmetic (`computer-assisted (exact arithmetic)`)
- For all $k = 3..9$, the Lovász spectrum $u_j^* = \cos(2\pi j/(2k+1))/\cos(\pi/(2k+1))$ satisfies $\max_m |\sum (u_j^*)^{2m-1}| \le 5.1\times 10^{-78}$, exact interior stationarity ($P(u_j^*) = 0$), strictly positive active-bound multiplier $\mu_{-1} = P(-1) = \frac{1}{2}\sec(\pi/(2k+1)) > 0$, strictly negative interior curvatures $-P'(u_j^*) < 0$, and strictly negative definite reduced Hessian on the $(k-1)$-dimensional tangent space (`H_max` from `-0.234113` to `-0.027850`). Thus `u*` is a **certified strict local maximizer** for all $k = 3..9$.

### Numerical (`numerical`)
- **Multi-start SLSQP** (80 free starts per $k$ across uniform, pinned-$p$, Lovász-perturbed, bimodal, tied-$q$, and Chebyshev-CDF-rounded initializations, plus pinned $p = 0..5$ sweeps): **0** hits above $\sec(\pi/(2k+1))$. For every $k = 3..9$, pinning $p \ge 3$ copies of $-1$ collapses $u_{\max}$ to $\le 1.00000149$ (or infeasible for $p \ge 5$).
- **Global Differential Evolution + Nelder-Mead + TRF least squares** at fixed $s = \sec(\pi/n) + \varepsilon$ ($\varepsilon \in \{10^{-4}, 10^{-3}, 5\times 10^{-3}\}$) plus direct multi-start Nelder-Mead at $\sec + 5\times 10^{-4}$: **0** feasible points above $\sec$.
- **Exhaustive $k = 3$ ($C_7$) KKT pattern enumeration:** Across all `106` reduced patterns $(p, z, a, b, q)$ with $p+z+a+b+q=7, q\ge 1, (z=0 \text{ or } b=0)$, the unique feasible critical point with $s > 1.001$ is the Lovász pattern `[2, 0, 2, 2, 1]` ($s = 1.1099162641747424$, `err = 2.22e-16`).
- **Diagnostic on $k = 20$ ($n = 41$) $p = 3$ near-miss:** At $s = \sec(\pi/41) + 2\times 10^{-4} = 1.0031428336753463$, a hole-in-the-middle $p=3$ configuration stalls at `cheb_err = 1.213e-06` (`cos(r, U[:,-1]) = 0.999919`, bound gradient `+3.572e-07 > 0` at $-1$; separate 60-digit `Decimal` Newton probe stalls around `9.232e-07`, confirming a non-zero rank-19 KKT barrier of the residual norm, not a counterexample).

### Killed / Open
- **Conjecture status:** **Unrefuted** for $k = 3..9$ (and no counterexample found in auxiliary $k = 10..50$ probes); a general elementary proof for all $k \ge 3$ remains open. Notice the key empirical obstruction to proving it for all $k$ is showing why $p \ge 3$ copies of $-1$ force $u_{\max} \le 1$, since the continuous relaxation allows $w_{-1} > 3$ for all $k \ge 4$ (`5.09` at $k = 9$).

## Reproducing

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
