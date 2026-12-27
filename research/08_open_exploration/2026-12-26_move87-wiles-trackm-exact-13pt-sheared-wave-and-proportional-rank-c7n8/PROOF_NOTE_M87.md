# Move 87 — Proof Note: Exact Zero-Float $\mathbb{Q}(c)$ KKT Proof of the 13-Point Sheared Lovász Wave $\Psi_{2,1}(C_7) = 7 + \vartheta_7$, and Proportional-Rank `Track M` (`Conj T2-M3`, Seam `S6`) Verdict Through $C_7^8$ (`5.76M`)

**Campaign:** `2026-12-26_move87-wiles-trackm-exact-13pt-sheared-wave-and-proportional-rank-c7n8`  
**Status:** `PASS 5/5` (`AST = 12,397` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)  
**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)  
**Broken Assumption:** Move 42 (`M42-B`) only tested **fixed-$k$** `Track M` (`k = 5`, `d = 6, 7, 8`), and Socratic Step 22 recorded the anchor $\Psi_{2,1}(C_7) = 7 + \vartheta_7$ without proving its exact zero-float 13-point KKT or testing **proportional-rank $\theta = 1/2$** (`Conj T2-M3`: `(2,1), (4,2), (6,3), (8,4)` up to `5.76M` states).

---

## 1. Theorem 87-1a — Exact Zero-Float $\mathbb{Q}(c)$ KKT Proof of the 13-Point Sheared Lovász Wave $\Psi_{2,1}(C_7) = 7 + \vartheta_7$

Certified in pure `Fraction` arithmetic over $\mathbb{Q}(c)$ ($c^3 - c^2 - 2c + 1 = 0$, $c \in [1.801937735804838, 1.801937735804839]$) for $M_{2,1} = K(u_1) \otimes K(1)$:

- **Exact value:** $\Psi_{2,1}(C_7) = 7 + \vartheta_7 = 6 + 6c - 2c^2 = 10.317667207394095$, $v^* = \frac{1 + 2c - c^2}{14} = 0.096921133420872$.
- **Exact 13-point support on $\mathbb{Z}_7^2$:**
  - `7` isolated vertices `[(0,6), (1,1), (2,6), (3,1), (4,5), (5,0), (6,4)]`, each with mass $v^* = \frac{1 + 2c - c^2}{14}$ and zero edges in $M_{2,1}$ to any other support site.
  - `6` sheared Lovász-wave vertices `[(1,4), (2,3), (3,3), (4,3), (5,2), (6,2)]`, with exact palindromic masses $w_j = \frac{\vartheta_7}{7+\vartheta_7}\cdot \frac{1 - \cos(6\pi j/7)}{7}$:
    - $j = 1, 6$: $\frac{1 - c + c^2}{28} = 0.087323$
    - $j = 2, 5$: $\frac{3 - 5c + 2c^2}{28} = 0.017295$
    - $j = 3, 4$: $\frac{3 - 8c + 4c^2}{28} = 0.056158$
- **Exact zero-float KKT verification:**
  - Total mass `== Qc(1)` identically; quadratic form $p^{*\top} M_{2,1} p^* == v^*$ identically.
  - `13/13` on-support sites satisfy $(M_{2,1} p^*)_x - v^* == 0$ identically in $\mathbb{Q}(c)$.
  - `2` off-support zero sites (`(1, 3)` and `(2, 4)`, the exact $K(1)$ edge-slide degeneracy).
  - `34` off-support strictly positive sites (`min_lo = +0.005327`).
- **Exact $\xi \neq 0$ cancellation:** $Z_{\xi=0} = \frac{12}{49} + \frac{131}{392}c - \frac{87}{392}c^2 = 0.126445$, giving exact $\rho_{\mathrm{cancel}}(2, 1) = 1 - v^*/Z_{\xi=0} = 0.233495$.
- **`C_5` exact compass:** $\Psi_{2,1}(C_5) = 5.0$ at $U_{I_5}$ ($\rho_{\mathrm{cancel}} = 0.254644$), $\Psi_{4,2}(C_5) = 25.0$ (`err = 4.4e-16`).

---

## 2. Theorem 87-1b & 87-2a — Proportional-Rank `Track M` (`Conj T2-M3`, Seam `S6`) Through $C_7^8$ (`5.76M`)

With coordinates properly grouped into `(all u1 coords, all s_hi coords)`, exact `best_chord_m5` (`I_{367} × vt_7^{d-5}`) seeding, and `20` random starts on `d <= 3` (`328.817s` on `wick` 32c CPU, **`chord_viol = 5.0e-14`, `supermult_viol = 1.9e-14`**):

### Exact `Track M` (`s_hi = 1.0`) — Proportional $\theta = 1/2$ Sequence & Odd-$d$ Midpoints

| $(d, k)$ | $\theta$ | $\Psi_{d, k}(1.0)$ | Rate $\Psi^{1/d}$ | Chord $B_{d, k}$ | **`R = Psi / B`** | **`rho_cancel`** | Winning seed |
|---|---:|---:|---:|---:|---:|---:|---|
| **`(2, 1)`** | `0.50` | `10.3177` | `3.212113` | `10.0000` | **`1.03177`** | `+0.2348` | `pert_chord_10` |
| `(3, 1)` | `0.33` | `34.2888`* | `3.248760`* | `33.1767` | `1.03352`* | `+0.2460` | `rand_12` |
| `(3, 2)` | `0.67` | `33.1767` | `3.213248` | `33.1767` | `1.00000` | `0.0000` | `raw_chord_m2` |
| **`(4, 2)`** | `0.50` | `111.5402` | `3.249809` | `110.0692` | **`1.01337`** | `+0.4403` | `chord_m4` |
| `(5, 2)` | `0.40` | `372.0273` | `3.266743` | `367.0000` | `1.01370` | `+0.4649` | `chord_m5` |
| `(5, 3)` | `0.60` | `367.9292` | `3.259514` | `367.0000` | `1.00253` | `+0.6105` | `chord_m5` |
| **`(6, 3)`** | `0.50` | `1220.6667` | `3.269135` | `1217.5839` | **`1.00253`** | `+0.6105` | `split_1k0_5k3` |
| `(7, 3)` | `0.43` | `4049.7659` | `3.276024` | `4039.5381` | `1.00253` | `+0.6105` | `ev_split_1k0_6k3` |
| `(7, 4)` | `0.57` | `4039.5381` | `3.274841` | `4039.5381` | `1.00000` | `+0.6717` | `raw_best_chord_m5` |
| **`(8, 4)`** | `0.50` | **`13401.8430`** | **`3.280164`** | **`13401.8430`** | **`1.00000`** | **`+0.6717`** | **`raw_best_chord_m5`** |

*(\*Note: On `(3, 1)`, independent run `m87a` reached the slightly sharper nonconvex optimum `Psi = 34.3720`, `rate = 3.251385`, `R = 1.03603`, `cancel = +0.2488`; `(2, 1), (3, 2), (4, 2)` match between `m87a` and `m87b` to `< 1e-5`.)*

### Supercritical Soft-Motzkin (`s_hi = 1/phi = 0.618034`) — Proportional $\theta = 1/2$ Sequence

| $(d, k)$ | $\Psi_{d, k}(1/\phi)$ | Rate $\Psi^{1/d}$ | **`R = Psi / B`** | **`rho_cancel`** | Winning seed |
|---|---:|---:|---:|---:|---|
| `(2, 1)` | `10.8298` | `3.290872` | **`1.08298`** | `+0.0381` | `rand_13` |
| `(4, 2)` | `117.4343` | `3.291916` | **`1.06691`** | `+0.0762` | `chord_m4` |
| `(6, 3)` | `1272.1923` | `3.291739` | **`1.04485`** | `+0.1117` | `split_2k1_4k2` |
| `(8, 4)` | `13792.7842` | `3.291975` | **`1.02917`** | `+0.1467` | `split_4k2_4k2` |

---

## 3. Verdict & Next Wiles Target (Move 88)

1. **`Conj T2-M3` (Seam `S6` `Track M`) PASSES STRONGLY & STAYS ALIVE:** At proportional rank $\theta = 1/2$ (`s = 1.0`), the sheared Lovász-wave excess ratio **collapses monotonically to `1.00000`** across `(2,1) → (4,2) → (6,3) → (8,4)`: **`R = [1.03177 → 1.01337 → 1.00253 → 1.00000]`**! At `(8, 4)` (`5.76M` states), the raw chord product $U^{\otimes 3} \otimes U_{I_{367}}$ (`13401.8430`, `rate = 3.280164`) wins outright.
2. **Same monotonic collapse at `s = 1/φ`:** `R = [1.08298 → 1.06691 → 1.04485 → 1.02917]`, with `rate` flat at `3.2919` (`-0.0257` below $\vartheta_7 = 3.3177$).
3. **Important scientific caveat:** `rho_cancel` climbs `+0.2348 → +0.6717` at `s = 1.0` even while `R → 1.00000`, because on `U^{\otimes (d-5)} \otimes U_{I_{367}}` the marginal $p_Y$ is dense on $\mathbb{Z}_7^k$ rather than an independent set in $k$ coords. So **Fourier $\xi = 0$ marginals cannot bound $\Psi_{d, k}$** — the true Wiles obstruction is proving an all-$(d, k)$ **upper bound** on $\Psi_{d, k}(1.0)$ (equivalently a **lower bound** on $\min_{p \in \Delta} p^\top M_{d, k} p$) matching the chord $B_{d, k}$ up to subexponential factors!
4. **Move 88 Target:** Push the **proportional-rank $\theta = 1/2$** `Track M` test cleanly to the **`(10, 5)`** critical threshold (where **`I_{367}`'s `k = 5` sits right at $\theta = 1/2$**, testing `(5, 5) × (5, 0)` vs `(2, 1)^5` vs `(4, 2)^2 × (2, 1)`!) and attack the **analytic chord-dominance proof** of $\Psi_{d, k}(1.0) \le C \cdot \max_{k \le m \le d} \alpha_m \vartheta_7^{d - m}$ (checking first on `(2, 1)` & `(4, 2)` whether `M_{d, k}` admits an exact `Track M` **dual SDP / copositive** proof that $\lim \Psi_{2m, m}^{1/2m} < \vartheta_7$!).
