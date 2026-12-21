# `r2_p1g1_w5` — Coupled `x >= 0` + Clique–Complement Duality on `P_d`

## Verdict
- **Status:** `killed` (`is_candidate: false`, `gate_passed: false`)
- **Summary:** The global-in-$d$ primal-dual system coupling physical positivity ($x \ge 0 \Rightarrow s \ge 0, \hat{s} \ge 0$), complement-edge support ($s|_{E_d} = 0$), Lovász optimal-face orthogonality ($\hat{s}|_{B_0(d)} = 0$), **all** signed $2^d$-clique packing inequalities $(g_\tau * s)(t) \le 1$ (dual packing $z_{t,\tau} \ge 0$), **all** clique$\times$clique RLT bounds $4 - n^d/M \le (\mu * s)(t) \le 2^d$, **all** 1D/2D/3D subcube fiber-$\alpha$ cuts (`3,10,33` on $C_7$; `2,5,10` on $C_5$), and even vanishing complement-edge Lovász projection $\hat{s}|_{H_d \setminus \{0\}} = 0$ (`xp = 0`) is strictly infeasible on $C_7^{\boxtimes d}$ at $\rho = \vartheta(C_7)$ only for $d \in \{1, 2, 3\}$. At $d \ge 4$ it collapses to $M = \vartheta(C_7)^d$ with identically zero clique-packing dual ($z_{\text{dual}} \equiv 0$).

This avoids Bucket 1 (nonnegative clique cover $\bar{\chi}_f = 3.5$) and `T4-SHEARER-TC-1118` (finite-order $k$-body Shearer). It directly sharpens Buckets 21, 25, 26, and 35 by establishing the exact signed-clique + `xp = 0` Frobenius base `{4, 5, 6, 7}` collapse across all $d \ge 4$.

---

## Proved (Written Proof, Conditional on Base Feasibility `s_4..s_7`)
1. **All-$d$ ($d \ge 4$) Tensor-Product Collapse:** Every integer $d \ge 4$ decomposes as $d = 4a + 5b + 6c + 7e$ ($a,b,c,e \in \mathbb{Z}_{\ge 0}$). Given feasible base vectors $s_4, s_5, s_6, s_7$ on $C_7^{\boxtimes j}$ ($j \in \{4,5,6,7\}$), the tensor product $s_d := s_4^{\otimes a} \otimes s_5^{\otimes b} \otimes s_6^{\otimes c} \otimes s_7^{\otimes e}$ preserves:
   - $s_d(0) = 1$, $s_d \ge 0$, $s_d|_{E_d} = 0$, $\sum_t s_d(t) = \vartheta(C_7)^d$;
   - $\hat{s}_d \ge 0$, $\hat{s}_d|_{B_0(d)} = 0$, and (using the `xp0` base) $\hat{s}_d|_{H_d \setminus \{0\}} = 0$ where $H_d = \{0, \pm 3\}^d$;
   - $(g_\tau * s_d)(t) = \prod_r (g_{\tau^{(r)}} * s_{d_r})(t^{(r)}) \le 1$ for all $t, \tau$, and strictly $\le \max_{j \in \{4..7\}} \max_{K \not\ni 0} (g_{\tau} * s_j) < 1$ whenever the clique $K_{t,\tau}$ avoids $0$;
   - $4 - (7/\vartheta(C_7))^d < 0 \le (\mu_d * s_d)(t) \le 2^d$ for all $d \ge 2$;
   - all 1D/2D/3D subcube fiber-$\alpha$ cuts (`3, 10, 33`), since $\alpha(G \boxtimes H) \ge \alpha(G)\alpha(H)$ ($3^2 = 9 \le 10$, $3^3 = 27 \le 33$, $10 \cdot 3 = 30 \le 33$).
2. **Exact algebraic rank check:** `rank(A_eq) = 19` vs `20` rows at $C_7^{\boxtimes 4}$ (`b0`), reflecting the exact Lovász identity linking $s(0)=1$, $s|_{E_d}=0$, $\sum s = \vartheta^d$, and $\hat{s}|_{B_0}=0$.

---

## Exact / Dual-Solver Numerical Verification (`script.py` → `output.json`)

### 1. Phase Transition on $C_7^{\boxtimes d}$ at $\rho = \vartheta(C_7) = 3.3176672074$ (HiGHS)
*(Note: cliques hitting $0$ always evaluate to $s(0)=1$ since $s|_{E_d}=0$; the metric below is $\min \max_{K \not\ni 0} (g_\tau * s)(t)$, feasible iff $\le 1.0$.)*

| $d$ | Orbs / Comp Cliques | `min max (g_tau*s)` (`b0`) | Ratio to $(2\vartheta/7)^d$ | `min max (g_tau*s)` (`xp0`) | `max M` (`b0`) | `sum(z_dual)` (`nnz`) |
|---|---|---|---|---|---|---|
| 1 | — | INFEASIBLE | — | INFEASIBLE | — | — |
| 2 | 10 / 25 | `1.077499` | `1.1992` | `1.144833` | infeasible | — |
| 3 | 20 / 80 | `1.007768` | `1.1832` | `1.007768` | infeasible | — |
| 4 | 35 / 205 | **`0.944538`** | `1.1699` | **`0.948726`** | `121.152193` | `0.00e+00` (`0`) |
| 5 | 56 / 456 | **`0.887424`** | `1.1596` | **`0.888873`** | `401.942659` | `0.00e+00` (`0`) |
| 6 | 84 / 917 | **`0.835542`** | `1.1518` | **`0.836673`** | `1333.511977` | `0.00e+00` (`0`) |
| 7 | 120 / 1708 | **`0.785318`** | `1.1421` | **`0.786056`** | `4424.148958` | `1.31e-10` (`0`) |

- All HiGHS residuals across `d = 4..7`: `max_eq_res <= 1.82e-12`, `min_s >= 0`, `min_shat >= -6.51e-13`, `max_fiber_excess = -2.0`, `mu_max <= 2^d`, and `|hd_non0_mass_frac| <= 2.51e-16` for `xp0`.
- **Dual-solver cross-check (`CLARABEL`, `status=optimal`, zero warnings under `-W error`):**
  - `C7_d4_b0`: `0.9445378081` (`abs_diff = 9.07e-10`)
  - `C7_d4_xp0`: `0.9487262578` (`abs_diff = 6.55e-10`)
  - `C7_d5_b0`: `0.8874235394` (`abs_diff = 1.10e-09`)
  - `C7_d5_xp0`: `0.8888730932` (`abs_diff = 3.61e-11`)
- **Controls:**
  - $C_7^{\boxtimes d}$ at $\rho = 3.30$ (no $B_0$): drops below `1` at **$d = 3$** (`1.059625, 0.983501, 0.913938, 0.851352, 0.795074, 0.741107` for $d=2..7$).
  - Tight $C_5^{\boxtimes d}$ at $\rho = \sqrt{5}$ ($B_0 = 0$): tight at $d=2$ (`1.000000`), drops exponentially (`0.904769, 0.787827, 0.692280, 0.603145` for $d=3..6$), with `nnz_z_dual = 0` for all $d = 2..6$.

### 2. Direct Coordinate-Space Diagnostics (Read-Only Witnesses, 0 Conflicts Verified)
Let $z_d = n^d (X_{\text{th}}(C_n)^{\otimes d})_{0,\cdot} \ge 0$ (supported on $\{0\} \cup \overline{E}_d$, Fourier support $H_d$), $p = z_d * x$, $h = 1 - y$, and $\text{xp} = \frac{\langle x, p \rangle}{M \cdot \bar{p}} - 1$:

| Case | $d$ | $M$ | `xp_ratio` | `p_cv2` | `hzh_ratio` | `xzh_ratio` | `hole_frac` |
|---|---|---|---|---|---|---|---|
| `C5_d2_I5` | 2 | 5 | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.200000` |
| `C5_d4_I25` | 4 | 25 | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.360000` |
| `unif_C7_d4..d6` | 4..6 | $\vartheta^d$ | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.1927..0.2746` |
| `C7_d4_108` | 4 | 108 | `+0.032774` | `0.008106` | `+0.000887` | `-0.000869` | `0.280300` |
| `C7_d5_367` | 5 | 367 | `+0.041650` | `0.005819` | `+0.001102` | `-0.000505` | `0.301244` |
| `C7_d6_1109` | 6 | 1109 | `+0.308754` | `0.136254` | `+0.026382` | `-0.017506` | `0.396714` |
| `C7_d6_1118` | 6 | 1118 | `+0.089479` | `0.025302` | `+0.003342` | `-0.001865` | `0.391818` |
| `C7_d7_3670` | 7 | 3670 | `+0.244289` | `0.093880` | `+0.010396` | `-0.006483` | `0.429587` |
| `C7_d7_3686` | 7 | 3686 | `+0.216126` | `0.082543` | `+0.009319` | `-0.005860` | `0.427100` |

## What Was Killed (and What Is Still Missing)
- **Killed:** Every 2-point / autocorrelation primal-dual inequality coupling $x \ge 0$, $y \le 1$, dual packing $z \ge 0$ on signed $2^d$-cliques, complement-edge support $s|_{E_d} = 0$, $B_0 = 0$, clique$\times$clique RLT, 1D/2D/3D subcube fiber-$\alpha$ cuts, and the $H_d$-projection functional `xp` collapses to $M = \vartheta(C_7)^d$ with $z_{\text{dual}} = 0$ for **all** $d \ge 4$.
- **Why `xp > 0` on records does not help:** While `C5^2 I_5` and `C5^4 I_25` have `xp = 0` and all 6 staged $C_7$ records have `xp > 0`, both uniform $P_d(\vartheta)$ and the `xp0` tensor-base solutions $s_4..s_7$ achieve `xp = 0` identically.
- **Note on rigor:** The tensor-base certificates $s_4..s_7$ are floating-point (HiGHS residuals $\le 1.82\times 10^{-12}$, `CLARABEL` cross-checks $\le 1.10\times 10^{-9}$), not yet exact rational `Fraction` arithmetic or Lean 4.
- **What remains open:** Breaking $d \ge 4$ requires constraints not representable by tensor-product-closed 2-point/autocorrelation primal-dual systems (e.g., genuine high-degree non-factorizing moments or non-quadratic global coupling beyond `s_4..s_7`).

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
