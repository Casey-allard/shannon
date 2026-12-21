# `r2_p1g3_w4` — Growing-Degree Polynomial-Method Duals on $P_d(\rho)$

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`).  
**Closest closed buckets:** `11, 25, 30` (and closely related to `10, 20, 21, 26`).  
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` (`27.665 s`, writes `output.json`).

## Exact (`computer-assisted` / `Z[rho]` arithmetic)

In $\mathbb{Z}[\rho]$ with $\rho = 2\cos(\pi/7)$ ($\rho^3 - \rho^2 - 2\rho + 1 = 0$), verified with exact `Fraction` triples $(a,b,c) = a + b\rho + c\rho^2$:
- $\vartheta(C_7) = -1 + 6\rho - 2\rho^2 = 3.317667207394096\ldots$, $\vartheta(\overline{C_7}) = 5 + 2\rho - 2\rho^2$, product $= 7$; $e_{\text{Lov}} = 2 + \rho - \rho^2 = \rho^{-1}$.
- $w_K(j) = 4\cos^2(\pi j/7) \in \{4,\; \rho^2,\; 3+\rho-\rho^2,\; 2-\rho\} \subset \mathbb{Z}[\rho]$.
- The 1D optimal Lovász matrix row is $X_{\text{th},1\text{D}} = (1,\; 0,\; -1+\rho,\; 2\rho-\rho^2) \in \mathbb{Z}[\rho]^4$, with exact eigenvalues $(\vartheta(C_7),\; 0,\; 0,\; 4-3\rho+\rho^2)$.
- Its $d=1$ clique sum violates $b_w \le 1$ exactly: $b_2(X_{\text{th}}) = x_2 + x_3 = -1 + 3\rho - \rho^2 = 1.158833603697048 > 1$ (excess $-2 + 3\rho - \rho^2 = 0.1588336036970479$). Hence $X_{\text{th}}^{\otimes d}$ violates $b_w \le 1$ by $1.1588336^d$ across all $d \ge 1$ (up to `2.806387` at $d=7$, with `min r_gg = -8.167944`).
- Exact $\mathbb{Z}[\rho]$ Lee-scheme character matrices $P_t(u)$ agree with float64 across $d=1..4$ to `<= 4.263e-14`; orthogonality holds across $d=1..7$ to `<= 8.658e-15`.

## Numerical Findings (HiGHS LP on $\binom{d+3}{3}$-class Lee Scheme)

### 1. Clique-augmented Delsarte & Univariate Polynomial Families (`alpha(C_7^d)` upper bounds)

| $d$ | Orbits | $\vartheta(C_7)^d$ | Ham. Krawtchouk | Lee Chebyshev | Ham.+Cliques | Full Lee Delsarte | Full Lee + Cliques |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 3.318 | 5.000 | 3.318 | 3.000 | 3.318 | 3.000 |
| 2 | 10 | 11.007 | 35.000 | 19.953 | 11.000 | 11.007 | 10.500 |
| 3 | 20 | 36.517 | 245.000 | 133.863 | 40.500 | 36.517 | 36.332 |
| 4 | 35 | 121.152 | 1715.000 | 880.383 | 145.880 | 121.152 | **121.152** |
| 5 | 56 | 401.943 | 12005.000 | 5983.052 | 517.914 | 401.943 | **401.943** |
| 6 | 84 | 1333.512 | 84035.000 | 40705.673 | 1825.146 | 1333.512 | **1333.512** |
| 7 | 120 | 4424.149 | 588245.000 | 277244.409 | 6410.814 | 4424.149 | **4424.149** |

Rates at $d=7$: Hamming `6.6715`, Lee `5.9917`, Hamming+Cliques `3.4982`, Full Lee+Cliques `3.3176672073941216` (= $\vartheta(C_7)$).

### 2. Degree-Growing Families on $\Phi_d(\vartheta(C_7))$ (with $r\ge 0$, $B_0=0$, $2^d$-cliques, $C\times C$)
- $d=1$: `full_hamming` `D=1`: `0.506041`; `full_lee` `D=1..3`: `0.509879 -> 0.506041`.
- $d=2$: `full_hamming` `D=1,2`: `0.833486, 0.671096`; `full_lee` `D=1,2,3,4,6`: `0.838810, 0.727109, 0.680558, 0.671096, 0.671096`; `univariate_krawtchouk` / `univariate_lee`: `0.671096`.
- $d=3$: `full_hamming` `D=1,2,3`: `1.000000, 0.991507, 0.939356`; `full_lee` `D=1,2,3,6,9`: `1.000000, 1.000000, 0.994005, 0.950261, 0.939356`; `univariate_krawtchouk` / `univariate_lee`: `0.950261`.
- $d=4$: **every** tested basis and degree (`full_hamming` `1..4`, `full_lee` `1..12`, `univariate_krawtchouk` `1..4`, `univariate_lee` `1..12`) equals **`1.000000`**.
- $\rho$-slice saturation (`max Phi_d` / `min E_edge` / `max Psi_d`):
  - $\rho = \vartheta(C_7)$: `< 1` for $d=1,2,3$ (`0.506041, 0.671096, 0.939356`), **`1.0 / 0.0 / 1.0` for all $d=4..7$**.
  - $\rho = 3.30$: `< 1` for $d=1,2$ (`0.535217, 0.798963`), **`1.0 / 0.0 / 1.0` for all $d=3..7$**.
  - $\rho = 3.26$: `< 1` for $d=1,2$ (`0.580311, 0.908211`), **`1.0 / 0.0 / 1.0` for all $d=3..7$**.
- $C_5 @ \sqrt{5}$ control: `d=1: 0.52786405`, `d=2..5: 1.00000000`.

### 3. Complete Joint $(x, y, g, h)$ + 1D/2D/3D Subcube-$\alpha$ Feasibility & Strict Interiority ($d=4..9$)

Enforcing simultaneously $r_t \ge 0$, $r_0=1$, $r_{\text{edge}}=0$, $\sum N_t r_t = \vartheta(C_7)^d$, $\hat{r}|_{B_0\setminus 0}=0$, $\hat{r}\ge 0$, $b_w(r)\le 1$, $r_{gg}(w)\ge 0$ (plus exact $r_{gg}(0)$), $r_{yy}(w)\le 2^d$, $r_{hh}(w)\ge 0$, $r_{gh}(w)\ge 0$, and all 1D/2D/3D subcube cuts ($\alpha=3,10,33$):
- $d=1,2,3$: **infeasible** (kills $\vartheta(C_7)^d$).
- $d=4..7$: **feasible** (`max_eq_residual <= 4.093e-12`, `r_gg0_err <= 1.101e-13`, `min_subcube_slack >= 1.4284`):

| $d$ | Feasible? | `min max_{w!=0} b_w(r*)` | $(2\vartheta/7)^d$ | Ratio | `min r_gg` (at slack opt) | `min_sub_slack` | Active $\hat{r}(u)$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 4 | Yes | `0.951311` | `0.807345` | `1.1783` | `+1.599e-14` | `1.4284` | 10 |
| 5 | Yes | `0.887424` | `0.765286` | `1.1596` | `+0.4169` | `1.7731` | 16 |
| 6 | Yes | `0.835542` | `0.725419` | `1.1518` | `+2.7555` | `1.6989` | 22 |
| 7 | Yes | `0.785318` | `0.687628` | `1.1421` | `+9.8902` | `1.6418` | 28 |
| 8\* | Yes | `0.739648` | `0.651806` | `1.1348` | `+31.3626` | — | — |
| 9\* | Yes | `0.697465` | `0.617850` | `1.1289` | `+87.4404` | — | — |

*\*$d=8,9$ slack scaling omits subcube enumeration for speed.*

## Why Killed (LP Duality Closure)
- Although $2^d$-clique RLT strictly kills the tensor-product Lovász matrix $X_{\text{th}}^{\otimes d}$ for every $d \ge 1$ and improves on $\vartheta(C_7)^d$ for $d=1,2,3$, it does **not** survive $d \ge 4$.
- By LP duality, **no** symmetric 2-point polynomial dual of **any** degree $D$ (growing linearly with $d$ or full $D=d$ Hamming / $D=3d$ Lee, including exact $\mathbb{Z}[\rho]$-aware Krawtchouk, Hahn, or Chebyshev combinations) coupled with physical-space nonnegativity $x \ge 0$, joint $(x,y,g,h)$ nonnegativity, and 1D/2D/3D subcube-$\alpha$ cuts can certify $\Phi_d(\vartheta) < 1$ or beat $\vartheta(C_7)^d$ at $d=4..7$.
- The obstruction is the **2-point order**, not the **polynomial degree** $D$: the nontrivial clique maximum decays steadily as $(2\vartheta/7)^d = 0.947905^d$, leaving exponentially growing slack on $r_{gg}$ as well. Breaking $d=4$ requires genuinely $\ge 3$-point constraints (or non-2-point structure).

## Status Breakdown
- **Proved (written/exact $\mathbb{Z}[\rho]$):** `x_th_1d` clique violation $b_2 = -1+3\rho-\rho^2 > 1$; LP-duality domination of any degree-$D$ symmetric 2-point Lee-scheme dual by the full $\binom{d+3}{3}$-class LP.
- **Numerical (HiGHS double precision, residuals $\le 4.1\times 10^{-12}$):** `d=1..9` LP values, degree sweeps, $\rho$-slices, and joint $(x,y,g,h)$+subcube feasibility witnesses.
- **Killed:** All growing-degree symmetric 2-point polynomial-method duals on the Lee scheme of $P_d(\rho)$ for $d \ge 4$.
- **Not claimed:** Any bound on $\Theta(C_7)$, any proof for all $d \ge 10$ (though the $(2\vartheta/7)^d$ scaling strongly suggests persistent feasibility), or any Gate v8 candidate.
