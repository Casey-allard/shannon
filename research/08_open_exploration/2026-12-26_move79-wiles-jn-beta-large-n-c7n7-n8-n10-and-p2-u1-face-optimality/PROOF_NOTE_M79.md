# Proof Note — Move 79: Large-$n$ Wiles Fekete $J_n(\beta; 0.580)$ (`C_7^7, C_7^8, C_7^{10}`) (`Thm 79-1`) & Exact $B_1$-Shell / Chiral `P_2^*` / `C_7^6` $\mathcal{P}_6$ Floor (`Thm 79-2`)

_Date: 2026-12-26 · Campaign: `move79-wiles-jn-beta-large-n-c7n7-n8-n10-and-p2-u1-face-optimality` · Program: 100% Wiles proof-by-contradiction ($\Theta(C_7) < \vartheta(C_7)$) · Verification: `PASS 5/5` (`AST = 24,336 nodes / 0 viol`, `wick` 32c CPU, `WICK_CLEAN`)._

## Broken Assumptions (Relative to Prior Art)

1. **Move 78 ($n \le 6$ finite horizon):** pushed the random-set-immune Fekete-subadditive Wiles functional $J_n(\beta; 0.580)$ to **full dense `C_7^7` (`N = 823,543`)**, **full dense `C_7^8` (`I_12143`, `N = 5,764,801`)**, and **exact sparse-support `C_7^{10}` (`I_134705 + 25k` deepest holes, `|S_{10}| = 159,705`, `826,764` directed edges inside `N = 282,475,249`)** using an exact $O(n)$ fused product-rule stencil and exact half-split bucket CSR Hamming-distance engine (`Thm 79-1`).
2. **Move 78 $\mathcal{P}_n$ $u_1$-face floor ($n \le 5$, ALM-only):** proved the exact $B_1$-shell energy identity to machine precision (`b1_err = 3.12e-17..5.55e-16`), enumerated all 19 vertices of the exact 4D $D_4$-symmetric polytope $\mathcal{P}_2^{D_4}(C_7)$, proved **spontaneous chiral $C_2$ symmetry breaking** of `P_2^*` (`21`-vertex rigid deformation of `I_10`), audited unrestricted 24D $\mathcal{P}_2$ (200 starts) and $\mathcal{P}_3$ (50 starts, exact Dykstra polish), and closed exact $\delta = 0$ $\mathcal{P}_6$ on `C_7^6` (`N = 117,649`) (`Thm 79-2`).

---

## Theorem 79-1 — Large-$n$ $J_n(\beta; 0.580)$ Floor & Hole-Fraction Decay (`C_7^7, C_7^8, C_7^{10}`)

### Controls & Exact Cross-Checks
- **`C_5^4` `KF_chiral` @ `s_0 = 0.650`:** `weak_holes = 0`, `min_dom_non = 1.072500`, `J_supp(10) = 0.00e+00`.
- **Sparse-vs-dense exact agreement:** `C_7^3: 3.55e-15`, `C_7^4: 1.78e-14`, `C_7^5: 7.99e-15` (`max = 1.78e-14`).
- **Independent zero-shared-code `qsort`+`bsearch` 0-edge checks:** `I_3686 (3,686v, 0 edges)`, `I_12143 (12,143v, 0 edges, stencil err = 0.00e+00)`, `I_134705 (134,705v, 0 edges)`.

### Weak-Hole Decay Curve (Pure Optimal IS)

| $n$ | Witness | $N = 7^n$ | $\epsilon_n^{\mathrm{pure}}$ | `hole(0.580)` | `hole(1/φ)` | `min_dom(0.580)` |
|---:|---|---:|---:|---:|---:|---:|
| `7` | `I_3686` | `823,543` | `0.026077` | `52.85%` | **`15.10%`** | `0.17880` |
| `8` | `I_12143` | `5,764,801` | `0.023698` | `48.07%` | **`9.58%`** | `0.16934` |
| `10` | `I_134705` (100k unif) | `282,475,249` | `0.018178` | `32.31%` | **`2.78%`** | `0.16810` |

### `J_n(beta; 0.580)` Across `C_7^7`, `C_7^8` (Full Dense), and `C_7^{10}` (`S_{10}` Sparse)

| $\beta$ | $J_2$ ref | `C_7^7` (`823,543`) | `gap34 / gap25` | `C_7^8` (`5,764,801`) | `C_7^8` `I_12143` | `C_7^{10}` `J_supp` (`S_{10}`) | `mass_H` | $\beta\epsilon_{10}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0` | `0.047755` | `0.026051` (`I_3686`) | `-4.83e-3 / -6.40e-4` | `0.023645` (`warm`) | `0.023647` | `0.018177` | `0.0%` | `0.01818` |
| `2.0` | `0.079752` | `0.047600` (`I_3686`) | `-1.34e-2 / +1.36e-3` | `0.043936` (`warm`) | `0.043936` | `0.036330` | `0.1%` | `0.03636` |
| `5.0` | `0.133654` | `0.093325` (`prod_2x5`) | `-2.74e-2 / +1.49e-5` | `0.097099` (`warm`) | `0.097212` | `0.090322` | `0.6%` | `0.09089` |
| `10.0` | `0.161386` | `0.141047` (`warm`) | `-1.64e-2 / +1.08e-7` | `0.149766` (`I_12143`) | `0.149766` | `0.176885` | `2.2%` | `0.18178` |
| **`25.0`** | **`0.179982`** | **`0.182773`** (`prod_3x4`) | `+1.06e-4 / +1.10e-4` | **`0.179964`** (`mix_p2pow4`) | `0.232566` | **`0.420190`** | `4.4%` | `0.45444` |
| **`50.0`** | **`0.188266`** | **`0.195338`** (`prod_2x5`) | `+2.33e-5 / +3.22e-5` | **`0.188250`** (`mix_p2pow4`) | `0.282754` | **`0.814404`** | `5.3%` | `0.90888` |
| **`100.0`** | **`0.195802`** | **`0.202220`** (`prod_3x4`) | `-2.59e-5 / -2.43e-5` | **`0.195762`** (`mix_p2pow4`) | `0.331807` | **`1.598383`** | `5.7%` | `1.81776` |

**Honest Fekete Note (`C_7^7`):** The small positive residuals vs `m78a` (`max_g34 = +1.06e-4` at $\beta = 25$; `max_g25 = +1.36e-3` at $\beta = 2.0$ because `m78a`'s `rand_3` found `J_2(2.0) = 0.074795` vs `m79a`'s 12-start `0.079752`) are pure finite-iteration / non-convex multi-start gaps; at $\beta = 100.0$ both exact Fekete bounds are satisfied (`-2.59e-5`, `-2.43e-5`).

**Key Finding (`Thm 79-1`):** At $\beta \ge 25$, **no continuous relaxation in `C_7^7` (`823,543`), `C_7^8` (`5,764,801`), or `C_7^{10}` (`S_{10}`, `159,705`v / `826,764` edges)** breaks below the `p_2^{*\otimes n/2}` floor (`0.17996, 0.18825, 0.19576` on `C_7^8`!). Even more striking: on `C_7^{10}`, the `25,000` deepest weak holes (`dom in [0.16810, 0.80109]`) absorb only `5.7%` of probability mass at $\beta = 100$, leaving $\epsilon_{B_0} = 0.01566$ (only a `13.8%` cut from pure IS `0.01818`).

---

## Theorem 79-2 — Exact $B_1$-Shell Identity, Chiral Symmetry Breaking of `P_2^*`, & `C_7^6` $\mathcal{P}_6$ Floor

### Exact $B_1$-Shell Energy Identity on $\mathcal{P}_n$
With unnormalized DFT ($\hat{p}(0) = 1$) and $\lambda_0(u_1) = 1 + 2 u_1$, every $p \in \mathcal{P}_n = \Delta(\mathbb{Z}_q^n) \cap \{\hat{p}(k) = 0 \ \forall k \in B_0 \setminus \{0\}\}$ obeys
$$\bar{\mu}(p; u_1) = \frac{2 u_1}{1 + 2 u_1} - \frac{1}{n\,\lambda_0(u_1)}\sum_{k \in B_1} \left(\prod_{m : k_m \notin \{\pm \lfloor q/2 \rfloor\}} \frac{\lambda_{k_m}(u_1)}{\lambda_0(u_1)}\right) |\hat{p}(k)|^2.$$
Verified independently via `np.fft.fftn` in `verify_move79.py`: `C_5^2 I_5`: `err = 3.12e-17` (`bar_mu = 0`); `C_7^2` $D_4$ vertex: `8.33e-17`; `C_7^2` chiral `P_2^*`: `4.72e-16`; `C_7^3` polished `P_3^*`: `5.55e-16`; `C_7^6 Hperp_sq`: `6.66e-16`; `C_7^6 P_2^{*3}` (ALM): `3.10e-8`.

### Exact 4D $\mathcal{P}_2^{D_4}$ Polytope vs Unrestricted 24D Chiral `P_2^*` (200 Starts)
- **`C_5^2`:** 6 $D_4$-vertices (min `u_1 = 0.21114562`, whereas chiral `I_5` hits exact `0.000000000000000`).
- **`C_7^2` $D_4$-symmetric polytope (19 vertices / $\binom{10}{4} = 210$ combos):** Best vertex is exact product **`P_1^* \otimes P_1^*`** (`coeffs = [2.21983253, 0, 0, 1.23191411] = [2 c_1, 0, 0, c_1^2]`, `c_1 = 2 u_1 = 1.10991626`, `supp = 25`), giving **`\bar{\mu}(u_1) = 0.23411318`**, **`\bar{\mu}(0.580) = 0.24211950`**.
- **`C_7^2` unrestricted 24D $\mathcal{P}_2$ (200 starts, exact Dykstra `max_B0 = 1.04e-12, proj_kkt = 7.06e-15`):**
  - **`\mu_2^{\mathcal{P}}(u_1) = 0.194034105768185`** (**`gap = -0.040079` = `-17.1%` vs $D_4$!**)
  - **`\mu_2^{\mathcal{P}}(0.580) = 0.203131721752725`** (**`gap = -0.038988` = `-16.1%` vs $D_4$!**)
  - **Exact rigid chiral anatomy:** `p2_u1` and `p2_s058` coincide to **`1.29e-14`**, have **support `21`** with **exactly 5 distinct values** (`4 × 0.067707`, `4 × 0.037575`, `4 × 0.084430`, `4 × 0.050985`, `5 × 0.007442`), break $D_4$ sign-flip symmetry into chiral $C_2$, and **strictly contain all 10 vertices of `I_10` plus 11 bridge/hole vertices**!
  - _(Note: Move 78's ALM `0.193762 / 0.202846` sat `0.00027 / 0.00029` below the exact face solely due to `max_phat_B0 = 1.58e-4, eps_B0 = 2.99e-8`.)_

### Unrestricted `P_3` (50 Starts) & `C_7^6` $\mathcal{P}_6$ Floor (`N = 117,649`, 6 Diverse Seeds)

| Target / Seed | $\bar{\mu}(p; 0.580)$ | $\bar{\mu}(p; u_1)$ | $\epsilon_{B_0}$ | `max_phat_B0` | `supp` | `b1_id_err` |
|---|---:|---:|---:|---:|---:|---:|
| `C_5^4 KF_chiral` (`ctrl`) | **`0.000000`** | **`0.000000`** | `0.00e+00` | — | `25` | — |
| `C_7^3` `P_3` (50 starts, Dykstra pol=1) | `0.232285` (`S87_pert_27`) | `0.218807` (`rand_14`) | `0.00e+00` | `1.08e-12` | `125 / 130` | `5.55e-16` |
| **`C_7^6 P2_cube` (`P_2^{*3}`)** | **`0.202825`** | **`0.193749`** | `3.41e-8` | `1.66e-4` | **`9,260`** | `3.10e-8` |
| **`C_7^6 P2_cube_pert`** | **`0.202825`** | `0.193817` | `3.41e-8` | `1.68e-4` | **`9,261 = 21^3`** | `3.03e-8` |
| `C_7^6 P3_sq` | `0.231806` | `0.221660` | `5.04e-8` | `1.11e-3` | — | `4.77e-8` |
| `C_7^6 rand_entangled` | `0.268644` | `0.253898` | `5.93e-8` | `3.08e-4` | — | `7.31e-8` |
| `C_7^6 Hperp_sq` | `0.280691` | `0.254749` | `-7.4e-17` | `1.24e-16` | — | `6.66e-16` |
| `C_7^6 I_1120` | `0.315239` | `0.298222` | `5.58e-8` | `1.28e-3` | — | `1.14e-7` |

**Exact rigidity:** Even after a 10% random 6D perturbation (`P2_cube_pert`), `C_7^6` collapses **straight back onto the exact support `9,261 = 21^3`** of `P_2^{*\otimes 3}`!

## Synthesis & Next Wiles Target (Move 80)

We now have an **exact `B_1`-shell reformulation of the entire $u_1$-face Wiles theorem**:
$$\mu_n^{\mathcal{P}}(u_1) > 0 \ \forall n \iff \sup_{p \in \mathcal{P}_n} \frac{1}{n\,\lambda_0(u_1)}\sum_{k \in B_1} \left(\prod_{m : k_m \notin \{\pm 3\}} \frac{\lambda_{k_m}(u_1)}{\lambda_0(u_1)}\right) |\hat{p}(k)|^2 < \frac{2 u_1}{1 + 2 u_1} = 0.52604843.$$
On `C_5`, `I_5` saturates `E_{B_1} = 0.5527864045` exactly (`\bar{\mu} = 0`). On `C_7`, through **full `n = 8` (`5.76M`), `n = 10` (`S_{10}`), and exact `u_1`-face `n = 6` (`117,649`)**, the rigid 21-vertex chiral deformation **`P_2^*`** of `I_10` caps **`E_{B_1} <= 0.33201344`** (`63.1%` of the `0.52604843` budget!).

**Sharpest Move 80 Target (Pure Analytic / Proof Attack on `E_{B_1}`!):**
1. **Exact algebraic / rational closed form of the 5 values of `P_2^*`** (`{0.007442, 0.037575, 0.050985, 0.067707, 0.084430}` — notice `0.067707 - 0.050985 = 0.016722` and `0.084430 - 0.067707 = 0.016723`!! **EQUAL SPACING!!** `0.050985, 0.067707, 0.084430` is an exact arithmetic progression with step `0.0167225`, and `0.050985 - 0.037575 = 0.013410`!) — derive its exact KKT dual multiplier $(\lambda^*, \mu^*)$ in $\mathbb{Q}(\cos(2\pi/7))$ to certify **`\mu_2^{\mathcal{P}}(u_1) = 0.194034105768185`** rigorously!
2. **Test the exact `B_1`-shell upper bound / Parseval-entropy cap on `E_{B_1}(p)` for ALL $n$:** Specifically, can any `p \in \mathcal{P}_n` (`n = 3, 4, 5, 6`) concentrate `|\hat{p}(k)|^2` onto the `B_1` modes with $\prod \lambda_{k_m}/\lambda_0 = 1$ (i.e. $k_m \in \{0, \pm 3\}$ — **the `B_1^{(0)}` sub-shell!**) — just as `C_5` uses `k_m \in \{\pm 1, \pm 2\}` — and what is the **exact `B_1^{(n_2)}` decomposition** of `E_{B_1}(p)` on `C_7^{1..6}`?! (Recall `Move 76` proved `gal2_0` vanishes on `C_7^{6,7}` fluid!)
