# `r2_p3_w18` — Exact `d=4` `C_7^4` Optimal-Face `Psi_4`, `Phi_4`, and `E_edge` Lower Bound (3-Point Terwilliger SDP)

## Status & Scope
- **Finite-$d$ SDP certificates (`numerical`, dual-audited `CLARABEL` receipts; NOT an all-$d$ $\Theta(C_7)$ proof, `is_candidate: false`, `gate_passed: false`):**
  Every `P_4(vartheta)` optimum and the `P_4(3.30)` `min E_edge` optimum returned `Solved` (`status='optimal'`) from `clarabel` `0.11.1` with strictly positive dual eigenvalues (`min_dual_eig >= +1.62e-14`), primal/dual equality residuals `<= 8.66e-12`, and duality gaps `<= 2.95e-10` — exceeding every Gate v8 SDP receipt threshold by 2–4 orders of magnitude.
- **Bucket relation (25, 26, 27):** Breaks the Bucket 25/26 degree-2 saturation wall (`Phi_4 = 1.0`, `E_edge = 0.0`) on the exact optimal face `P_4(vartheta)`. Does **not** bypass Bucket 27's asymptotic fixed-level kill for $d \to \infty$, and makes no all-$d$ claim.

## Exact Formulation & Key Structural Observation
For $V = \mathbb{Z}_q^d$, $N = q^d$, $\sigma = \rho^d$, $c = \sigma / N$:
$$P_d(\rho) = \left\{x \in \mathbb{R}_{\ge 0}^V : \sum_v x_v = \sigma,\; y_a := \sum_{s \in \{0,1\}^d} x_{a+s} \le 1,\; x^T K_{\mathrm{Lov}}^{\otimes d} x \le \sigma\right\}.$$
At $\rho = \vartheta(C_q)$, $Q(x) \le \sigma \iff \hat{x}(\chi) = 0$ for all $\chi \in B_0 \setminus \{0\}$, so the 3-point Fourier moment tensor $\hat{T}(\xi_1, \xi_2, \xi_3)$ ($\xi_1+\xi_2+\xi_3=0$) restricts **exactly** to $V_{\mathrm{eff}} = \{0\} \cup B_{\ge 1}$ (`1,315` real $S_3 \times B_4$-invariant variables at $d=4$ vs. `3,668` on full $V$).
$$\Phi_d(x) = \frac{\sum_v x_v^2}{\sigma}, \qquad \Psi_d(x) = \frac{\sum_a y_a^2}{(2\rho)^d} = \Phi_d(x) + E_{\text{edge}}(x) \le 1.$$

**Proved algebraic strengthening (`cl=True`, zero extra variables or matrix size):**
Because $x_s \ge 0$ implies $1 - x_0 = (1 - y_0) + \sum_{s \in \{0,1\}^d \setminus \{0\}} x_s$, $\mathbb{Z}_q^d$-translation invariance makes $L(x_0) \succeq 0 \land L(1 - y_0) \succeq 0 \implies L(1 - x_0) \succeq 0$. Shifting the cube center by $\tfrac{1}{2}$ turns the cube-filter Fourier multiplier into the real $B_d$-invariant kernel $\psi_{\mathrm{cube}}(\xi_1,\xi_2) = \prod_{j=1}^d 2\cos\!\bigl(\pi(\mathrm{bal}(\xi_{1,j})+\mathrm{bal}(\xi_{2,j}))/q\bigr)$, so $L(1 - y_0)$ shares the **exact same 19 $B_4$ Schur-Weyl blocks** as $L(x_0)$:
- `P_4(vartheta)` (`eff=True`): `1,315` vars (`20` 2-pt + `1,295` 3-pt), `19` blocks max `44×44`, `sum_svec = 5,367`, `10,839` rows, `162,272` nnz.
- `P_4(3.30)` (`eff=False`): `3,668` vars (`34` 2-pt + `3,634` 3-pt), `19` blocks max `60×60`, `sum_svec = 10,491`, `21,088` rows, `373,678` nnz.

**Correctness checks passed:**
1. Exact $B_d$ Schur-Weyl block solver matches brute-force physical-space CVXPY SDP to `< 1e-8` on `C_7^1` (`cl=False` and `cl=True`) and `C_5^1`.
2. Direct `clarabel.DefaultSolver` matches CVXPY `CLARABEL` to `< 4e-10` on `C_5^2(sqrt(5))`, `C_7^1(vartheta)`, `C_7^2(vartheta)`, and `C_7^2(3.30)`.
3. Zero-sum Fourier $S_3 \times B_d$ canonicalizer verified by `eff=True` vs. `eff=False` equality at $\rho = \vartheta$: `C_7^1` (`0.44790492` vs `0.44790490`), `C_7^2` (`0.33625211` vs `0.33624148`), `C_5^2` (`0.00000000` vs `0.00000000`).
4. `C_5` calibration: `C_5^1(sqrt(5))` `cl=True` gives `minE=0.39442719 <= 0.40688837` (exact polygon), `maxPhi=0.51246118 >= 0.49705831`; `C_5^2(sqrt(5))` gives `minE=0.00000000`, `maxPhi=1.00000000`, `maxPsi=1.00000000`.
5. `C_7^1(vartheta)` exact 2D polygon enumeration reproduces `min E_edge = 0.457908291016`, `max Phi_1 = 0.491760140301`, `max Psi_1 = 0.949668431317`.

## Main Results Table (`C_7^d`, Direct `CLARABEL`)

*(Compare SDP lower bounds on `min E_edge` to the known exact/FW primal upper bounds across `d=1,2,3`: **`0.4579 -> 0.4761 -> 0.5008`**.)*

| $d$ | Regime | Variant | Vars | Max block | `min E_edge` (LB) | `max Phi_d` (UB) | `max Psi_d` (UB) | `duality_gap` (`minE`) | `min_dual_eig` (`minE`) | `max_eq_res` (`minE`) | Status |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | $P_1(\vartheta)$ | `cl=False` | 1 | 4 | 0.35689587 | 0.60387547 | 0.96077134 | 7.34e-11 | +2.74e-12 | 5.93e-12 | optimal |
| 1 | $P_1(\vartheta)$ | **`cl=True`** | 1 | 4 | **0.44790492** | **0.50286305** | **0.95076796** | 9.73e-10 | +7.98e-11 | 7.40e-11 | optimal |
| 1 | $P_1(3.30)$ | `cl=False` | 7 | 4 | 0.33704694 | 0.62590612 | 0.96295306 | 2.97e-11 | +6.54e-13 | 3.07e-12 | optimal |
| 1 | $P_1(3.30)$ | **`cl=True`** | 7 | 4 | **0.41827550** | **0.53574922** | **0.95402472** | 1.31e-10 | +2.00e-11 | 1.52e-11 | optimal |
| 2 | $P_2(\vartheta)$ | `cl=False` | 11 | 12 | 0.20056764 | 0.75404672 | 0.95740851 | 4.22e-10 | +5.64e-12 | 1.13e-11 | optimal |
| 2 | $P_2(\vartheta)$ | **`cl=True`** | 11 | 12 | **0.33625211** | **0.59505480** | **0.93451206** | 6.66e-10 | +9.36e-12 | 8.22e-12 | optimal |
| 2 | $P_2(3.30)$ | `cl=False` | 72 | 12 | 0.14664949 | 0.81934043 | 0.96723186 | 6.30e-10 | +7.08e-12 | 1.20e-10 | optimal |
| 2 | $P_2(3.30)$ | **`cl=True`** | 72 | 12 | **0.26041995** | **0.68955775** | **0.95200834** | 2.91e-10 | +4.03e-12 | 1.64e-11 | optimal |
| 3 | $P_3(\vartheta)$ | `cl=False` | 136 | 18 | 0.04362257 | 0.94389352 | 0.98905299 | 6.42e-10 | +3.14e-12 | 1.81e-11 | optimal |
| 3 | $P_3(\vartheta)$ | **`cl=True`** | 136 | 18 | **0.15918950** | **0.79483228** | **0.95615164** | 4.62e-10 | +2.11e-12 | 3.67e-12 | optimal |
| 3 | $P_3(3.30)$ | `cl=False` | 563 | 30 | 0.00453678 | 0.99421730 | 0.99909723 | 1.21e-10 | +4.83e-13 | 1.10e-11 | optimal |
| 3 | $P_3(3.30)$ | **`cl=True`** | 563 | 30 | **0.06881512** | **0.91043431** | **0.98049812** | 1.12e-10 | +4.99e-13 | 1.18e-11 | optimal |
| **4** | **$P_4(\vartheta)$** | `cl=False` | **1,315** | **44** | **0.0083390057** | **0.9896307535** | 0.9979255030\* | 2.44e-10 | +3.66e-13 | 2.66e-12 | optimal |
| **4** | **$P_4(\vartheta)$** | **`cl=True`** | **1,315** | **44** | **0.0422701089** | **0.9418443019** | **0.9848608633** | 1.93e-10 | +2.74e-13 | 2.78e-12 | optimal |
| **4** | **$P_4(3.30)$** | **`cl=True`** | **3,668** | **60** | **0.0000000000** | **0.9999999999**† | 0.9990304733\* | 3.18e-11 | +1.62e-14 | 4.04e-12 | optimal (`minE`) / AlmostSolved (`maxPhi`†) |

*\*Value of `Psi` evaluated at the `min_E_edge` optimum (`max_Psi` was not solved separately for `P_4(vartheta) cl=False` or `P_4(3.30) cl=True`).*
*†`P_4(3.30) cl=True max_Phi` terminated `AlmostSolved` (`gap=1.14e-07`, `min_dual_eig=+1.14e-10`, `max_eq_res=1.43e-08`, `610.3s`).*

## Exact Findings vs. Limitations / Killed Directions
1. **Verified (`d=4` optimal face breaks deg-2 wall):** On $P_4(\vartheta)$, the 3-point Terwilliger SDP strictly separates all three quantities from Booleanity: **`min E_edge >= 0.0422701089`**, **`max Phi_4 <= 0.9418443019`**, **`max Psi_4 <= 0.9848608633`** (`cl=True`, **5.07×** stronger than `cl=False`'s `0.0083390057`).
2. **Killed/saturated (`P_4(3.30)` without 3-pt physical RLT):** On $P_4(3.30)$, even `cl=True` saturates at **`min E_edge = 0.0000000000`** (`Phi_4 = 0.9999999999`).
3. **Not included at `d=3,4` (open tightening):** Adding exact physical 3-point RLT ($T_{0,u,v} \ge 0$, $T_{0,u,v} \le X_{uv}$, `(1-x_0)(1-x_u)x_v >= 0`, `(1-x_0)(1-x_u)(1-x_v) >= 0`) tightens `d=2` `cl=True` from `0.336252` → `0.361698` (`P_2(vartheta)`) and `0.260420` → `0.274246` (`P_2(3.30)`). Cutting-plane physical 3-pt RLT (and clique × 2-pt RLT) on `d=4` was not run here.
4. **Asymptotic gap:** Even on $P_d(\vartheta)$ with `cl=True`, the SDP lower bound on `min E_edge` shrinks rapidly (`0.4479 -> 0.3363 -> 0.1592 -> 0.0423`), opposite to the growing primal sequence (`0.4579 -> 0.4761 -> 0.5008`). Breaking all $d$ requires a growing-level or non-fixed-level argument (Bucket 27).

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
# Add --include-d4 to recompute all d=4 CLARABEL SDPs fresh (~45 min total).
```
