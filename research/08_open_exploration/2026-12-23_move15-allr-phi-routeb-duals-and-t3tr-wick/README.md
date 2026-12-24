# Move 15 — Unconditional All-$r$ $\Phi(U,j) \le \beta_0$ Identity, Route B Dual Anatomy & Multi-Orbit $T_3^{\mathrm{tr}}$ on $\overline{C_7}^{\boxtimes 2}, C_7^{\boxtimes 2}$

**Date:** 2026-12-23 · **Phase:** `08_open_exploration`  
**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.

**Prior-Art & Broken Assumptions:**
- `atlas_query.py --search "B-antiflat Phi_3 linear code"`: `0` prior buckets/seams.
- `archive_search.py "Y6_neg Y8_neg S41-11 B-antiflat"`: `8` hits (`Move 13` Door 3, `socratic_step12–14`).
- **Broken assumption (Part 1):** Move 14 treated $\Phi_r(U, j) < \beta_0$ as a dimension-by-dimension open question needing separate B&B at $r = 3, 4, \dots$. Theorem 15-1 proves **unconditionally for ALL $n, r$, edge-free or not** that $\Phi(U, j) \le \beta_0$ via exact Poisson summation and identifies the exact nonnegative slack term $\frac{\bar\vartheta_7}{2}\Pr_{\mu_W}(x_j = \pm 1)$.
- **Broken assumption (Part 2):** Tested whether closed-form single-shot tilts on $s(\xi) = -\widehat{\mu_{\mathrm{unif}(Z)}}(\xi)$ or the $\phi$-convolution dual LP match `Thm 13.1` (`K = inf`) across `r = 2..6`. **Refuted:** single-shot `s`-tilts collapse to `rt >= 1.000` for `r >= 4`, and `phi*` has a strict cone gap below `q*`.
- **Broken assumption (Part 3):** Move 12 only tested single-orbit degree-3 additions (where `pal`/`3IS`/`loop` looked nearly silent). Multi-orbit `T_3^tr` on `wick` proves **`3IS` words carry `26.8%` trace energy and cut `36%` of the gap on $\overline{C_7}^{\boxtimes 2}$**, while commutative `Las3` collapses $\overline{C_7}^{\boxtimes 2}$ to **`4.0007 = alpha` (`98.7%`)**!

**Independent Verification:** [`checks/verify_move15.py`](checks/verify_move15.py) (`-B -W error`, zero shared code, 60-digit `Decimal` + full Hermitian PSD dual SOS cert replay): **`32/32 PASS | failed=[]`**.

---

## 1. Part 1 — Theorem 15-1: Unconditional All-$r$ $\Phi(U, j) \le \beta_0$ Identity & `wick` 32c Search

For **every** $n \ge 1$, **every** subspace $U \le \mathbb{F}_7^n$ of **every** dimension $r$ (edge-free or not), $W = U^\perp$, and **every** coordinate $j \in [n]$ with $v_j \not\equiv 0$ on $U$:
$$\Phi(U, j) = \frac{1}{\vartheta_7}\cdot\frac{\sum_{x \in W,\, x_{-j} \in \{-1,0,1\}^{n-1}} \cos\!\left(\frac{6\pi x_j}{7}\right)\beta_0^{\|x_{-j}\|_0}}{\sum_{x \in W \cap \{-1,0,1\}^n} \beta_0^{\|x\|_0}} = \beta_0 - \frac{a_1}{2}\pi_1(j) - \frac{a_2}{2}\pi_2(j) - \frac{\bar\vartheta_7}{2}\Pr_{\mu_W}(x_j = \pm 1) \;\le\; \beta_0.$$
- Verified across **`13/13`** cases (`C_5` Gate `G1`, `H=[[3,1]]`, `H_5`, `dup_H5`, Move 14 3D `n=8`, `S41-11`, and random `r=1..4`) in **60-digit `Decimal`** with max error **`<= 1.6e-58`** ([`thm15_1_phi_identity_out.json`](thm15_1_phi_identity_out.json)).
- **`wick` 32-core C++ LUT search** ([`phi_r_search_wick.cpp`](phi_r_search_wick.cpp) -> [`phi_r_search_wick_out.json`](phi_r_search_wick_out.json), **`0.46 s`**):
  - **Unconstrained dual:** `r=3, n=8` and `r=4, n=8` both peak at **`0.544578403711`** (margin **`0.010379728376`** to $\beta_0 = 0.554958132087$, verified in 60-digit `Decimal`).
  - **Primal edge-free (`k=3, n=5..7` & `k=4, n=7..10`, `r=2..6`):** **zero** edge-free code beat `H_5`'s **`0.527267931990`** (`margin = 0.027690200097`).

---

## 2. Part 2 — Route B Exact Dual Anatomy (`route_b_dual_anatomy.py`)

Verified repaired `Lemma B1` (`mu in P_sym(Z(S))`, exact RHS `1 + (F_0^r - 1) gamma^r`, excess `1 - gamma^r`), `Thm 13.1` (`K=inf`) minimax duality, `Step 15` lower bound `bar_vartheta_7^{m_3} <= thp*(G_S)`, and the new **$\phi$-convolution dual theorem** $\vartheta'_{\mathrm{Core}, K=\infty}(G_S) \le 1 + \frac{1 - \langle f_0, \phi\rangle}{\min_{z \in Z}(f_0 * \phi)(z)}$ ([`route_b_dual_anatomy_out.json`](route_b_dual_anatomy_out.json), `0.81 s`):

| Benchmark | `r` | `Thm 13.1 q*` (`rt`) | `phi*` LP (`rt`) | `exp(beta*s)` | `max(s,0)^p` | `top_tau` | `MWU(T<=20)` |
|---|---:|---|---|---|---|---|---|
| `M_H5` (`m_3=1`) | 2 | `0.85336` (`0.92377`) | `0.88538` (`0.94095`) | `0.92377` | `0.92460` | `0.92377` | `0.92377` (`T=10`) |
| `S41-11 ORIG` (`m_3=2`) | 4 | `0.92287` (`0.98013`) | `0.97576` (`0.99389`) | `1.00000` | none | `1.04229` | `1.04307` (`T=1`) |
| `S41-11 Edm` (`m_3=2`) | 4 | `0.72822` (`0.92377`) | `0.89580` (`0.97287`) | `1.00000` | `1.27570` | `0.99418` | `1.02042` (`T=1`) |
| `Y6_neg` (2r cut) | 6 | `0.53599` (`0.90128`) | skipped | `1.00000` | `1.29851` | `1.01324` | **`0.96425`** (`T=20`) |
| `th_219 Edm` (`m_3=3`) | 6 | skipped | skipped | `1.00000` | none | `1.14344` | `1.05639` (`T=1`) |

- **Gate `G1` ($C_5$):** `F_0 = 1.0`, `Z = empty`, `thp = 1.0`.
- **Key finding:** Single-shot `s(xi)`-tilts fail at `r >= 4`; `phi*` convolution beats `1.0` on all 3 tested benchmarks (`0.941`, `0.994`, `0.973`) yet loses a strict cone gap vs general `q*`. Adaptive multi-step duals (`MWU` `T=20` hits `0.96425` on `Y6_neg`) or direct non-tilt combinatorial proofs of `q*` are required.

---

## 3. Part 3 — Multi-Orbit $T_3^{\mathrm{tr}}$ vs Commutative $\mathrm{Las}_3$ on `wick` (`t3tr_multiorbit_wick.py`, 14 cores parallel, `594.46 s`)

All `14/14` SDPs solved cleanly on `wick` CPU (`CUDA_VISIBLE_DEVICES=""`, `1` BLAS thread/core; scratch removed and verified clean). Five exported Hermitian PSD dual SOS certificates were independently replayed in [`checks/verify_move15.py`](checks/verify_move15.py):

| Graph | Mode | `comm` | `m` | `n_vars` | Value | `d_err` | `min_eig` (replay) | `3IS` / `pal` trace share |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `C_5^2` (`alpha=5`) | `T2` | 0 | 17 | 84 | `5.000000` | `3.79e-10` | — | — |
| `C_5^2` | `T2_all_pal` | 0 | 33 | 506 | `4.999906` | `1.09e-4` | — | `pal: 11.73%` |
| `C_5^2` | `T2_all_pal_3IS_4` *(cert)* | 0 | 65 | 1,857 | `4.999992` | `3.06e-5` | `-6.71e-13` | `3IS: 10.46%`, `pal: 11.26%` |
| `Cbar_7^2` (`alpha=4`) | `T2` | 0 | 25 | 190 | `4.055347` | `6.48e-4` | — | — |
| `Cbar_7^2` | `T2_all_pal` | 0 | 49 | 1,454 | `4.053676` | `7.13e-4` | — | `pal: 16.43%` (only `-3%` drop) |
| `Cbar_7^2` | `T2_3IS_4` | 0 | 57 | 1,780 | **`4.042961`** | `8.45e-4` | — | `3IS: 9.83%` (`-22.4%` drop) |
| `Cbar_7^2` | `T2_3IS_8` *(cert)* | 0 | 89 | 4,277 | **`4.035626`** | `5.25e-4` | `-6.44e-12` | **`3IS: 26.81%`** (`-35.6%` drop) |
| `Cbar_7^2` | `T2_all_pal_3IS_6` *(cert)* | 0 | 97 | 5,218 | **`4.035366`** | `7.36e-4` | `-6.98e-12` | `3IS: 13.28%`, `pal: 14.11%` (`-36.1%`) |
| `Cbar_7^2` | `T2_3IS_6_las` | **1** | 73 | 20 | **`4.000823`** | `3.61e-3` | — | **`3IS: 36.99%`** (**`-98.5%`** -> `alpha`!) |
| `Cbar_7^2` | `T2_3IS_8_las` | **1** | 89 | 20 | **`4.000713`** | `2.26e-3` | — | **`3IS: 34.34%`** (**`-98.7%`** -> `alpha`!) |
| `C_7^2` (`alpha=10`) | `T2` | 0 | 41 | 1,043 | `10.063303` | `2.89e-4` | — | — |
| `C_7^2` | `T2_all_pal` *(cert)* | 0 | 81 | 8,336 | `10.062155` | `3.79e-4` | `-4.25e-12` | `pal: 6.38%` (only `-1.8%` drop) |
| `C_7^2` | `T2_all_pal_3IS_6` *(cert)* | 0 | 105 | 12,680 | **`10.061063`** | `4.46e-4` | `-4.53e-12` | `3IS: 1.08%`, `pal: 7.29%` (`-3.5%`) |
| `C_7^2` | `T2_3IS_6_las` | **1** | 65 | 383 | `10.012295` | `1.55e-4` | — | `3IS: 5.08%` |

**Takeaway:** Palindromes are nearly inert on both graphs (`1.8%–3.0%` drop despite carrying `6%–16%` trace energy). **`3IS` words drive the entire degree-3 contraction**: on $\overline{C_7}^{\boxtimes 2}$, `8` `3IS` orbits cut `35.6%` of the non-commutative gap (while commutative `Las3` collapses `98.7%` to `4.0007 = alpha`), isolating a crisp `0.0347` pure quantum-commutator gap!

---

## 4. Files & Reproduction

- `thm15_1_phi_identity.py` / `thm15_1_phi_identity_out.json` — Theorem 15-1 exact 60-digit `Decimal` verification.
- `phi_r_search_wick.cpp` / `phi_r_search_wick_out.json` — `wick` 32-core LUT search (`r=3, 4` dual + `k=3, 4` edge-free primal).
- `route_b_dual_anatomy.py` / `route_b_dual_anatomy_out.json` — Route B `q*`, `phi*`, `s`-tilts, and `MWU`.
- `t3tr_multiorbit_wick.py` / `t3tr_multiorbit_wick_out.json` (`11.6 MB`, 5 dual SOS certs) — `wick` 14-core parallel SDP suite.
- `checks/verify_move15.py` — zero-shared-code independent verifier (`32/32 PASS`).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-23_move15-allr-phi-routeb-duals-and-t3tr-wick/checks/verify_move15.py
```
