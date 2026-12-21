# r2_p6_w13 — Exact 100-Digit Verifier for `p2_w12` Odd-Cycle Hyperbolic Power-Sum Conjecture

**Pod:** `pod6_redteam`  
**Status:** `computer-assisted (exact arithmetic)` (`is_candidate = false`, `gate_passed = false`)  
**Closest obstruction buckets:** `33` (`p2_w12` odd-cycle hyperbolic power-sum lock), `3`, `6`, `15`, `16`.

## Problem Audited

For each $k \in \{2, \dots, 12\}$ ($n = 2k+1 \in \{5, 7, \dots, 25\}$):
$$u \in [-1, \infty)^{2k+1},\quad \sum_{i=1}^{2k+1} u_i^{2m-1} = 0\ (1 \le m \le k) \implies u_{\max} \le \sec\left(\frac{\pi}{2k+1}\right).$$

## Verifier Architecture (`script.py`)

- **Directed-rounding `DecimalInterval` (`WORK_PREC = 140`, `REPORT_DIGITS = 100`):** explicit `ROUND_FLOOR` / `ROUND_CEILING` for `+`, `-`, `*`, `/`, integer powers (`pow_int` uses non-negative magnitude + `.copy_negate()` for exact outward rounding on negative bases), Machin `pi_interval`, Taylor `cos_interval` with Lagrange remainder, `sec_pi_over_n_interval`, and `chebyshev_u_interval`. No unary `-` on `Decimal` is ever executed in the default 28-digit context.
- **Counterexample verifier (`--verify-counterexample <file.json>`):** checks length `2k+1`, domain `u_min >= -1`, exact odd power-sum enclosures (`m=1..k`, raw and normalized), `u_max - sec(pi/n)` margin, and 120-digit `Decimal` Gauss-Newton polishing to separate real counterexamples from float64 rounding artifacts.
- **Proof-certificate verifier (`--verify-proof-cert <file.json>`):** supports `markov_krein_odd_poly` (rigorous branch-and-bound lower bound on `f(s) + 2k * min_{[-1,s]} f(x)`), `kkt_local_optimality` (strict KKT + strict complementarity + interior `f'' > 0`), and `p2_w12_c5_algebraic_cases` (exact `Fraction` polynomial identities + exhaustive profile enumeration).

## Key Results (`output.json`, 14.34s, Python 3.15 `-B -W error`)

### 1. Proved (`proved (written proof)`)
- **Strict local maximality (KKT + strict complementarity + strict SOSC) for all odd $n = 2k+1 \ge 5$:** At $u_j^* = \cos(2\pi j/n)/\cos(\pi/n)$, the unique odd dual polynomial satisfying $f'(s^*) = 1$ and $f'(u_j^*) = 0$ ($j=1,\dots,k-1$) is
  $$f'(x) = \frac{\tan^2(\pi/n)}{n} \cdot \frac{U_{n-1}(x\cos(\pi/n))}{x^2 - 1}.$$
  By L'Hôpital's rule, $f'(-1) = \frac{1}{2}\sec(\pi/n) > 0$, forcing any feasible first-order cone direction to have $v_0 = v_k = v_{k+1} = 0$. The alternating sign pattern $u_r^* = (-1)^r \cos(r\pi/n)/\cos(\pi/n)$ ($r=2,\dots,k$) yields $f''(u_r^*) > 0$ for every interior coordinate, so the reduced Lagrangian Hessian $-\sum_{\text{int}} f''(u_i^*) v_i^2$ is strictly negative definite.
- **`p2_w12` global proof for $k=2$ ($C_5$):** audited `VALID_C5_PROOF` (exact `Fraction` identities for all 6 algebraic cases, `sec(pi/5) = sqrt(5)-1` residual width `5.000e-139`, endpoint `s=4` gives `60`, all 9 non-excluded extremal profiles covered).

### 2. Computer-Assisted Exact Arithmetic (`computer-assisted (exact arithmetic)`)
- **All 11 extremals $k=2..12$ certified at $>100$ digits:** `sec_interval_width = 1.000e-139`, `all_power_sums_contain_zero = true` (`max|p| <= 4.080e-138`), `kkt_fp_m1_minus_half_sec <= 1.329e-134`, `kkt_chebyshev_formula_err_at_0p25 <= 2.027e-138`, `kkt_interior_fp_max_err <= 5.210e-134`, `kkt_interior_fpp_min >= 1.595987e-2`, `SOSC = true` for all $k=2..12$.
- **Verifier red-team self-tests:** `12/12 PASS`, including rejection of float64 `+1e-14` bump (`FLOAT_ROUNDING_ARTIFACT`), domain violation (`INVALID_DOMAIN`), `p_3` violation (`INVALID_POWER_SUM`), `C_5 + (-1, +1)` failing `p_5 = 9.017e-1` at `k=3` while keeping `p_1 = p_3 = 0`, fake Markov-Krein cert (`INVALID_PROOF_NEGATIVE_MARGIN`), and acceptance of exact `u*(2), u*(3), u*(12)`, trivial `s=5` Markov-Krein cert, `k=3` KKT cert, and `p2_w12` `C_5` proof.

| $k$ | $n$ | `max\|p\|` (140d) | `kkt_fp_m1` err | `min f''(u_j*)` | `MK_ratio = max f(s*)/(2k)` | `adv_diff` (SLSQP) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | `5.510e-139` | `1.300e-139` | `5.528e-01` | `0.961493` | `+2.442e-15` |
| 3 | 7 | `1.000e-138` | `7.000e-140` | `2.341e-01` | `0.858988` | `+2.220e-16` |
| 4 | 9 | `1.000e-138` | `2.500e-139` | `1.329e-01` | `0.762510` | `+4.403e-11` (`INVALID_POWER_SUM`, `p_7=1.133e-10`) |
| 5 | 11 | `2.300e-138` | `2.500e-139` | `8.633e-02` | `0.680995` | `+1.776e-15` |
| 6 | 13 | `2.610e-138` | `4.300e-138` | `6.079e-02` | `0.613420` | `+2.220e-16` |
| 7 | 15 | `2.160e-138` | `4.050e-138` | `4.520e-02` | `0.557161` | `-2.220e-15` |
| 8 | 17 | `2.590e-138` | `3.040e-137` | `3.495e-02` | `0.510295` | `+1.998e-15` |
| 9 | 19 | `3.590e-138` | `1.484e-136` | `2.785e-02` | `0.469718` | `+4.707e-14` |
| 10 | 21 | `3.530e-138` | `3.234e-136` | `2.272e-02` | `0.435183` | `-4.263e-14` |
| 11 | 23 | `4.080e-138` | `2.836e-135` | `1.889e-02` | `0.405468` | `-3.699e-13` |
| 12 | 25 | `3.850e-138` | `1.329e-134` | `1.596e-02` | `0.378850` | `-1.388e-12` |

### 3. Numerical & Open Status
- **Continuous Markov-Krein LP obstruction (`numerical`):** relaxing the $2k$ equal-weight points to any mass-$2k$ measure on $[-1, s^*]$ gives `max f(s*)/(2k)` strictly below `1` for every $k = 2..12$ (`0.961493` down to `0.378850`), proving a naive single odd-polynomial Farkas dual cannot prove even $k=2$. Any global proof for $k \ge 3$ must exploit the **equal-weight integer multiplicity** of the $2k$ points.
- **Adversarial counterexample search (`numerical`):** `0` verified counterexamples across `k = 2..12` (12 SLSQP boundary-pinned / `C_5+(-1,1)` starts per `k`). The single float64 overshoot above `1e-12` (`k=4`, `+4.403e-11`) failed exact `DecimalInterval` verification (`INVALID_POWER_SUM`, `max_abs_power_sum_res = 1.133e-10`). Global optimality for `k = 3..12` remains **open**.

## Reproducing

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w13/script.py --trials 12
```
