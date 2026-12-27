# Move 90 Proof Note — Zero-Float Exact $\mathbb{Q}(c)$ Global Copositivity Proof $\rho_{1,1}(C_7) \le \frac{319}{100} < \vartheta_7$, Exact Fiber-Count Perron-Frobenius Law Through $C_7^{10}$ (`I_{134705}`), & Zero-Product-Matrix `d = 3` Parrilo $\mathcal{K}_1$ Collapse Audit

_100% Wiles proof-by-contradiction program attacking $\Theta(C_7) < \vartheta(C_7)$ via Seam `S6` (`Track M`)._

## Ground-Truth Corridor (Unchanged)

$$3.258840066218353 \le 3.2588407547461085 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$$

---

## Theorem 90-1a — First Zero-Float Exact $\mathbb{Q}(c)$ Global Copositivity Proof on $C_7$ (`\rho_{1,1}(C_7) \le 319/100 < \vartheta_7`)

Let $c = 2\cos(\pi/7)$ ($c^3 - c^2 - 2c + 1 = 0$), $u_1 = 1/c = 2 + c - c^2$, $\vartheta_7 = 7/(1 + 2u_1) = -1 + 6c - 2c^2$, and $\lambda_0 = \frac{319}{100} = 3.19$. Define
$$M_1(\lambda_0) := K(u_1) \otimes \left(K(1) - \lambda_0^{-1} J_7\right) \in \mathbb{Q}(c)^{49 \times 49}.$$

Using the $\mathbb{Z}_7^2 \rtimes D_2^2$-symmetric Parrilo $\mathcal{K}_1$ certificate `data/cert_S_d2_lam319.json` (`337` unique $D_2^2$-orbit rational values with denominator $10^6$, rounding shift `0`), we prove with **zero floating-point arithmetic**:

1. **Exact cyclic 3-sum nonnegativity:** For all $\binom{49+1}{2} = 1,225$ pairs $0 \le i \le j < 49$,
   $$S_{i,j} + S_{j-i,\,-i} + S_{-j,\,i-j} \ge \frac{1}{10^6} > 0$$
   in exact `Fraction` arithmetic (hence $\sum_{k \in \mathbb{Z}_7^2} x_k^2 \sum_{i,j} S_{i-k, j-k} x_i^2 x_j^2 \ge 0$ for all $x \in \mathbb{R}^{49}$).
2. **Exact $D_2^2$ block-diagonalization and strict PD of $R = M_1(\lambda_0) - S$:** Under the exact integer $D_2^2$ basis (`e_0`, `e_r + e_{7-r}`, `e_r - e_{7-r}`, no $\sqrt{2}$), all `888` cross-block entries of $B^\top R B$ equal `Qc(0)` identically. Exact pivoted $\mathbb{Q}(c)$ `LDL^T` on the four blocks (`dims = [16, 12, 12, 9]`) certifies **`49/49` strictly positive pivots** (`min_piv_lo = 1.450391e-4` on `[1.801937735804838, 1.801937735804839]`, `0` negative, `0` exact reconstruction residual). Hence $M_1(\lambda_0) - S \succ 0$.
3. **Exact global copositivity & separation from $\mathrm{PSD}_{49} + \mathrm{NN}_{49}$ (`Bucket 10` escaped):**
   - For every $p \in \mathbb{R}_+^{49}$, $(\sum_k p_k) \cdot p^\top M_1(\lambda_0) p = \sum_k p_k p^\top (M_1(\lambda_0) - S^{(k)}) p + \sum_{k,i,j} S_{i-k,j-k} p_k p_i p_j \ge 0$, so **$M_1(\frac{319}{100}) \in \mathcal{K}_1 \subset \mathcal{COP}_{49}$**!
   - Exact separation witness: $\langle M_1(\frac{319}{100}), H_\vartheta \otimes H_\vartheta \rangle = \frac{1}{\vartheta_7}(\frac{1}{\vartheta_7} - \frac{100}{319}) = -0.003636 < 0$ (certified `hi < 0` in exact $\mathbb{Q}(c)$), proving $M_1(\frac{319}{100}) \notin \mathrm{PSD}_{49} + \mathrm{NN}_{49}$.
4. **Immediate zero-float corollaries:**
   $$\rho_{1,1}(C_7) \le \frac{319}{100} = 3.19 < 3.31766721 = \vartheta_7, \qquad \Psi_{2,1}(C_7) \le \frac{319}{100}\vartheta_7 = 10.583358 < 11.006917 = \vartheta_7^2,$$
   and **$H_\vartheta(C_7) \notin \mathcal{K}_1(C_7)$** (contrasting with $C_5$, where $H_\vartheta(C_5) \in \mathcal{K}_1(C_5)$ already at $d = 2$!).

*Independently re-verified from scratch inside `checks/verify_move90.py` Check 02 (`OVERALL: PASS 5/5`).*

---

## Theorem 90-1b — Exact Fiber-Count Perron-Frobenius Law Through $C_7^{10}$ (`I_{134705}`)

For any independent set $I \subset \mathbb{Z}_7^{m+k}$ with fiber counts $c_a = |\{b \in \mathbb{Z}_7^k : (a,b) \in I\}|$ ($a \in \mathbb{Z}_7^m$),
$$\max_{p \in \Delta(I)} \frac{\langle J_{7^k}, P^\top K(u_1)^{\otimes m} P \rangle}{\langle K(1)^{\otimes k}, P^\top K(u_1)^{\otimes m} P \rangle} = \lambda_{\max}\!\left(D_c^{1/2} K(u_1)^{\otimes m} D_c^{1/2}\right) \ge \frac{|I|}{\vartheta_7^m}.$$

Verified across all record independent sets `I_{10}..I_{134705}` (`max quotient_err = 7.1e-16`, `C_5 I_5 = sqrt(5)` exact):

| Set | $(m, k)$ | Active Fibers | $\max c_a$ | $\lambda_{\mathrm{PF}}$ | $\lambda_{\mathrm{PF}}^{1/k}$ | Naive $|I|/\vartheta_7^m$ | PF Gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| `I_{10}` | `(1, 1)` | 7 / 7 | 2 | 3.0725 | 3.072540 | 3.0142 | +1.94% |
| `I_{33}` | `(1, 2)` | 7 / 7 | 6 | 10.0191 | 3.165293 | 9.9467 | +0.73% |
| `I_{108}` | `(2, 2)` | 49 / 49 | 4 | 9.8844 | 3.143945 | 9.8120 | +0.74% |
| `I_{367}` | `(2, 3)` | 49 / 49 | 9 | 33.4080 | 3.220699 | 33.3427 | +0.20% |
| `I_{1120}` | `(3, 3)` | 334 / 343 | 8 | 31.3502 | 3.153165 | 30.6704 | +2.22% |
| `I_{3686}` | `(3, 4)` | 341 / 343 | 21 | 101.2873 | 3.172406 | 100.9385 | +0.35% |
| **`I_{12143}`** | **`(4, 4)`** | **401 / 2,401** | **55** | **110.7040** | **3.243701** | **100.2293** | **+10.45%** |
| **`I_{134705}`** | **`(5, 5)`** | **738 / 16,807** | **363** | **366.6232** | **3.257197** | **335.1349** | **+9.40%** |

**Critical diagnostic:** `I_{12143}`'s exact in-IS fiber-count PF (`110.7040`) accounts for **99.87%** of Move 89's unconstrained `rho_{4,4} = 110.8522` (only `+0.148` comes from off-support wave leakage!). And `I_{134705}` (`d = 10`) packs `363` words (nearly a full `I_{367}`!) into a single 5-coordinate fiber, pushing $\lambda_{\mathrm{PF}}^{1/5} = 3.257197$ (implied $\sqrt{\vartheta_7 \lambda_{\mathrm{PF}}^{1/5}} = 3.2873$).

---

## Theorem 90-2a & 90-2b — Zero-Product-Matrix C99 OpenMP $D_2^d$-Butterfly Parrilo $\mathcal{K}_1$ Certificates (`d = 2, 3`) & Collapse Audit

Executed on `wick` 32c CPU (`88.82s`, `WICK_CLEAN`, zero `cvxpy`, zero product-matrix, using ALM + non-monotone BB on block-diagonal $D_2^d$ factors with independent `LDL^T` + `min_3sum >= 0` self-certification):

| Target | $d$ | Move 89 Primal LB | Zero-MM $\mathcal{K}_1$ UB | Root UB ($\lambda^{1/k}$) | Gap to $\vartheta_7$ | `min_piv` | `min_3sum` | Wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_(1,1)` | 2 | 3.109916 | **3.185000** | 3.185000 | **0.132667** | `5.51e-6` | `1.83e-7` | `1.32s` |
| `C7_(0,2)` | 2 | 10.000000 | **10.269906** | 3.204669 | **0.112998** | `5.10e-6` | `2.54e-8` | `1.21s` |
| `C7_(2,1)` | 3 | 3.158779 | **3.289750** | 3.289750 | **0.027917** | `2.28e-6` | `2.57e-8` | `40.79s` |
| `C7_(1,2)` | 3 | 10.101570 | **10.796250** | 3.285765 | **0.031902** | `2.03e-6` | `5.22e-8` | `43.16s` |

*(Exact `C_5` compass on both `d = 2` and `d = 3`: infeasible at `sqrt(5) - 0.01 = 2.2261`, certified feasible at `sqrt(5) + 0.002 = 2.2381`.)*

### Collapse-Rate Verdict (`Thm 90-2b`)
- `r_k1(1 -> 2) = 0.027917 / 0.132667 =` **`0.2104`** (`4.75×` collapse in 1 step!)
- `r_k2(0 -> 1) = 0.031902 / 0.112998 =` **`0.2823`** (`3.54×` collapse in 1 step!)
- Reference: `core_NPA2` root-gap decay `r_{2->3} = 0.274` (`r_{3->4} <= 0.00195`).

**Honest Wiles implication:** Fixed-level 3-point Parrilo $\mathcal{K}_1$ rigorously separates $H_\vartheta(C_7) \notin \mathcal{K}_1(C_7)$ (`Thm 90-1a`, zero floats!) and gives strict global upper bounds on `d = 2, 3`, **but decays geometrically with $d$ just like `Las_{1.5}` / `core_NPA2`**. Any all-$n$ Wiles proof along `Track M` MUST either (a) prove a **tensor-inductive / recursive** barrier $\mathcal{K}_m \to \mathcal{K}_{m+1}$ preventing $H_\vartheta$ from entering $\overline{\bigcup_m \mathcal{K}_m}$, or (b) exploit the **exact fiber-count structure** (`Thm 90-1b`: `max c_a = 363` on `I_{134705}`!) to upper-bound $\lambda_{\mathrm{PF}}(I; m, m)^{1/m} < \vartheta_7$ uniformly over all independent sets $I \subset C_7^{\boxtimes 2m}$!
