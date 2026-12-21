# `r2_p3_w06` — Exact $d=4$ $C_5^{\boxtimes 4}$ Calibration of 3-Point Terwilliger SDP

**Pod:** `pod3_globald`  
**Status:** `numerical` (exact finite-$d=4$ calibration control; `is_candidate: false`, `gate_passed: false` — not a $\Theta(C_7)$ upper-bound candidate).  
**Closest obstruction buckets:** Buckets **25, 27** (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`).

---

## 1. Exact Symmetry Reduction ($B_4 \times S_3$ on $\mathbb{Z}_5^4$)

Under $\mathrm{Aut}(C_5^{\boxtimes 4}) = D_{10}^4 \rtimes S_4$ (stabilizer $H_0 = B_4 = \{\pm 1\}^4 \rtimes S_4$ of order `384`) combined with $S_3$-invariance of 3-point moments $m(0, v, w)$:
- **2-point orbits:** `15` (`4` edge orbits; `4` nonzero $B_0 = \{0, \pm 1\}^4$ Fourier orbits).
- **3-point orbits:** `1,820` under $H_0$ $\to$ **`375`** under $H_0 \times S_3$ (`214` independent non-edge triples, `15` diagonal/Boolean orbits).
- **Schur–Weyl block-diagonalization of $\mathbb{R}^{625} = (E^3 \oplus O^2)^{\otimes 4}$:** `16` irreducible blocks (Young symmetrizers $c_{T_e} \otimes c_{T_o}$), max block size **`20 x 20`**, sum of block sizes **`140`**, sum of squares **`1,820`**.
- **Independent full-$625 \times 625$ eigenvalue check** (both 25-codes): max mismatch `2.22e-15` ($M_2$), `3.33e-16` ($M^{(0)}$), `1.11e-15` ($M^{(\bar{0})}$).

---

## 2. Optimal 25-Code Witnesses (Distinct Moments, Exact Face Feasibility)

| Code | Size | Conflicts | Active FFT modes | Max $B_0\setminus\{0\}$ `|FFT|` | Max 16-clique | $\Phi_4$ | Full $625^2$ min eig ($M_2, M^{(0)}, M^{(\bar{0})}$) |
|---|---:|---:|---:|---:|---:|---:|---|
| `c5_linear_4d` `{(u,2u,v,2v)}` | 25 | 0 | 24 | `1.62e-15` | `1.0` | **`1.0`** | `-1.82e-16, -4.31e-17, -2.12e-16` |
| `c5_nonlinear_keyed_flat_4d` `{(u,2u,v+u^2,2v)}` | 25 | 0 | 104 | `1.62e-15` | `1.0` | **`1.0`** | `-1.77e-16, -1.21e-17, -6.21e-17` |

Both codes lie in $P_4(C_5, \sqrt{5})$ with `max_eq_residual <= 3.55e-15` and `max_ub_violation <= 8.88e-16` against all unpruned constraints, while having **strictly distinct** orbit-averaged moments:
- `max |m2_lin - m2_nl| = 0.004` (`3` vs `7` nonzero $m_2$ orbits),
- `max |m3_lin - m3_nl| = 0.006667`.

---

## 3. CLARABEL 3-Point Terwilliger SDP Results & Dual-Eig Receipts

Solved directly in standard conic form via `clarabel 0.11.1` (Python `3.15`, `-B -W error`, total runtime `28.35s`) in normalized coordinates $y = m / c$ ($c = 25/625 = 0.04$), with column-pivoted QR full-rank equality pruning and SVD active-subspace PSD block compression. Residuals below are checked against the **full unpruned** constraint matrices and reconstructed $625 \times 625$ primal matrices.

| Problem | Status (raw) | Vars (full/red) | PSD blocks (max/sum) | Primal | Dual | Duality gap | Max eq res | Min dual eig | `P_box` post-hoc | Runtime |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **(A) `boolean_phi4`** ($M^{(0)}\!\succeq\!0, M_2\!\succeq\!0$ Fourier, $B_0\!=\!0$, `edge=0`, Booleanity, sum/box/clique-2) | `optimal` (`Solved`) | `390 / 214` | `16 (16 / 119)` | **`1.000000000003`** | `1.000000050721` | `5.07e-8` | `2.29e-10` | **`+7.67e-11`** | **`0.0`** | `4.07s` |
| **(B) `fractional_phi4`** ($M^{(0)}\!\succeq\!0, M_2\!\succeq\!0$ Fourier, $B_0\!=\!0$, no `edge=0`, no Booleanity) | `optimal` (`Solved`) | `390 / 390` | `16 (20 / 140)` | **`1.000000000067`** | `1.000000004789` | `4.72e-9` | `4.05e-10` | **`+7.72e-12`** | `1.13e-7` | `15.27s` |
| **(C) `vartheta3_size`** (unpinned $\sigma$, no $B_0\!=\!0$, `edge=0`, Booleanity, box+clique-2) | `optimal` (`Solved`) | `390 / 214` | `16 (16 / 119)` | **`25.000000002370`** | `25.000000007914` | `5.54e-9` | `2.58e-12` | **`+1.15e-11`** | **`0.0`** | `2.63s` |
| **(D) `super_theta_infeasible_control`** ($\rho = \sqrt{5}+0.05$, $\sigma = 27.312192$) | `infeasible` (`PrimalInfeasible`) | `390 / 214` | `16 (16 / 119)` | — | — | — | — | — | — | `0.94s` |
| **(E) `boolean_phi4_with_M0bar_diagnostic`** (explicit $M^{(\bar{0})}\!\succeq\!0$ + `P_box`) | `almostsolved` (`AlmostSolved`) | `390 / 214` | `32 (20 / 258)` | `0.999999999535` | `1.000006506698` | `6.51e-6` | `1.14e-8` | `+6.54e-10` | `0.0` | `3.15s` |

All three primary SDPs **(A)–(C)** clear every Gate v8 CLARABEL receipt threshold (`status='optimal'`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`) with positive dual eigenvalues. Full $625 \times 625$ reconstructed primal minimum eigenvalues for **(A)** are `-9.18e-11` ($M_2$), `-8.08e-10` ($M^{(0)}$), `-1.52e-9` ($M^{(\bar{0})}$), and for **(C)** are `-1.47e-10` ($M_2$), `-6.08e-11` ($M^{(0)}$), `-3.12e-10` ($M^{(\bar{0})}$).

---

## 4. Conditioning Diagnostic & Epistemic Separation

- **Proved / exact (algebraic):** $C_5^{\boxtimes 4}$ has 25-vertex optimal codes (`c5_linear_4d`, `c5_nonlinear_keyed_flat_4d`) with exact zero conflicts and exact $B_0\setminus\{0\}$ Lovász zeros, so $\Phi_4(C_5, \sqrt{5}) = 1$ and $\vartheta_3(C_5^{\boxtimes 4}) = 25$ identically.
- **Numerical (verified by `CLARABEL`):** All three primary SDPs **(A)–(C)** solve to `Solved` with positive dual eigenvalues, `max_eq_residual <= 4.05e-10`, and `duality_gap <= 5.07e-8`; **(D)** is `PrimalInfeasible` (note: removing `edge=0` makes uniform $x \equiv \sigma/625$ feasible up to $\sigma = 625/16 = 39.0625$).
- **Solver-conditioning note for Pod 3 $C_7^{\boxtimes 4}$ runs:** Encoding $M_2 \succeq 0$ via its exact Fourier eigenvalue inequalities rather than coupling a second PSD cone $M^{(\bar{0})} = M_2 - M^{(0)} \succeq 0$ (and normalizing $y = m/c$ and row norms) eliminates the `AlmostSolved` dual-stationarity stagnation (`7.68e-6` in **(E)** vs `8.62e-9` in **(A)** and `2.05e-9` in **(B)**) while cutting conic nonzeros by `2.4x`.
- **Not claimed:** No $\Theta(C_7)$ upper bound or asymptotic $d \to \infty$ claim is made here.

---

## 5. Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w06/script.py
```
