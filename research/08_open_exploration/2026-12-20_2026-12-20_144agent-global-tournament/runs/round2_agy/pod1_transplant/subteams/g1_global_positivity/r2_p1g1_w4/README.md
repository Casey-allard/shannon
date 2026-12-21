# `r2_p1g1_w4` — Global Signed 3-Point Bispectrum $S_3$ + $B_0$ Positivity

**Pod:** `pod1_transplant` / **Subteam:** `g1_global_positivity`  
**Status:** `refuted` (`is_candidate: false`, `gate_passed: false`)  
**Script:** [`script.py`](script.py) | **Data:** [`output.json`](output.json) | **Submission:** [`submission.json`](submission.json)

## Question Tested
Can coupling the signed 3-point bispectrum $S_3(x) = \sum_{\chi_1+\chi_2+\chi_3=0,\;\chi_i \in B_{\ge 1}} \hat{x}(\chi_1)\hat{x}(\chi_2)\hat{x}(\chi_3) = N^2 \sum_v (x(v)-\mu)^3$ with exact $x \ge 0$, $y = \mathbf{1}_{\{0,1\}^d}*x \le 1$, and $B_0 = 0$ constraints across all $7^d$ coordinates break Bucket 22's naive $S_3$-efficiency barrier and Bucket 35's pure-autocorrelation collapse on integer $M = \lceil \vartheta(C_7)^d \rceil$ vs. the $C_5 @ \sqrt{5}$ control for $d = 4..7$?

## Proved (Written Proof)
1. **Exact shell-wise signed bispectrum identity.** For any Boolean independent set $x \in \{0,1\}^{\mathbb{Z}_n^d}$ of size $M$ with $B_0 = 0$, the localizing matrix $G_x[b_1, b_2] = \sum_v h_{b_1}(v) h_{b_2}(v) x(v) = \mu p_{b_1} \delta_{b_1,b_2} + N^{-2} S_3(b_1, b_2, B_{\ge 1})$ satisfies $G_x u_x = 0$ for $u_x = (-(1-\mu), 1, \dots, 1)^T$, yielding
   $$\frac{S_3(b, B_{\ge 1}, B_{\ge 1})}{S_3^{\text{bool}}} = \frac{p_b}{M(1-\mu)} \quad \forall b \in \{1, \dots, d\}, \qquad S_3^{\text{bool}} = M(N-M)(N-2M).$$
   Likewise $G_{1-y} u_{1-y} = 0$ ($u_{1-y} = (\mu, 1, \dots, 1)^T$) and $G_{y-x} u_{y-x} = 0$ ($u_{y-x} = (\mu, 1, \dots, 1)^T$) hold exactly on the three disjoint vertex classes $(1,1)$, $(0,0)$, and $(0,1)$ of $(x, y)$.
2. **Exact integer-$M$ Lovász reduction warning.** For $M = \lceil \vartheta(C_7)^d \rceil > \vartheta(C_7)^d$, imposing `r(edge) = 0`, `rhat >= 0`, and `B_0 = 0` already forces $M \le \vartheta(C_7)^d$ by Lovász's theorem ($\sum_{B_0 \setminus \{0\}} \hat{N}(\chi)|\hat{x}(\chi)|^2 = N M(1 - M/\vartheta^d) < 0$), so ruling out $\lceil \vartheta^d \rceil$ using edge-zero 2-point positivity does not use $S_3$.
3. **Exact polytope equality characterization.** On $P_d(M) = \{x \ge 0,\; \sum x = M,\; y = \mathbf{1}_{\{0,1\}^d}*x \le 1,\; \hat{x}|_{B_0 \setminus \{0\}} = 0\}$, since $\mu < 1/3$ for $d \ge 2$, $S_3(x) \le S_3^{\text{bool}}$ holds with equality iff $x \in \{0,1\}^{\mathbb{Z}_n^d}$ is an independent set with $B_0 = 0$.

## Exact / Computer-Assisted Verification (`output.json`, 37.44s under Python 3.15 `-B -W error`)
- **Signed shell-bispectrum identity check:**
  - `C5_d4_OPT` ($n=5, d=4, M=25$): `b0_share = 0.000000`, `s3_b1p/bool = 1.000000`, `eff = 1.000000`, max identity residual `3.331e-16`.
  - Staged $C_7$ records (`d=4..7`, `M=108, 367, 1118, 3686`): `b0_share = 0.072497 -> 0.060585 -> 0.045896 -> 0.020461`, `s3_b1p/bool = 0.791682 -> 0.826631 -> 0.868511 -> 0.939841`, `s3_abs/bool = 1.9489, 3.2359, 10.1249, 9.3728`, `naive_efficiency = 0.406211, 0.255458, 0.085780, 0.100273` (confirming Bucket 22). All top 8 signed cross-shell triples `mult*S_3(b_1,b_2,b_3)/bool` are strictly positive across all 4 records.
- **Exact $D_2^d \rtimes S_d$ orbit-reduced 2-point LP** (`z >= 0, z(0)=1, z(edge)=0, B_0=0, zhat >= 0, box <= 1`, HiGHS):
  - $C_7$: `d=1, 2, 3` infeasible; `d=4, 5, 6, 7` (`35, 56, 84, 120` orbits) all saturate at `max_M / vartheta(C_7)^d = 1.00000000` (with `max_single_z = 0.518042, 0.597392, 0.630949` on orbit `(d-1, 0, 1, 0)` at `d=4, 5, 6`), reproducing Bucket 25.
  - $C_5$: `d=1` infeasible; `d=2..7` all saturate at `max_M / 5^(d/2) = 1.00000000`.
- **Bucket 21 $g$-Parseval + $L^{3/2}$ Hausdorff–Young $S_3$ water-filling** (`d=4..7`, no $x \ge 0$):
  - `C7_ceil` ($M = 122, 402, 1334, 4425$): `phi2_ub = 25.3654, 77.4941, 244.5104, 709.4755`; `s3_hy_ub = 796.27, 7057.18, 64040.34, 550690.20`.
  - `C5_sqrt5`: `phi2_ub = 9.1765, 20.2816, 44.0290, 94.0156`; `s3_hy_ub = 103.18, 472.76, 2107.84, 9440.01`.

## Numerical / Killed Results
- **Rescaled $(2d+1)\times(2d+1)$ signed shell-bispectrum localizing SDP (`CLARABEL`, `d=2..7`):**
  Couples $S_3(b_1, b_2, b_3)$ and $S_3^{(1,1,\hat{q})}$ via $G_x \succeq 0$, $G_{1-y} \succeq 0$, $G_{y-x} \succeq 0$ with exact Boolean nullspaces, exact $B_0 = 0$, exact shell $w(\chi)$ bounds, and $|\hat{x}(\chi)| \le M$ caps. While it breaks Bucket 22's triangle-inequality loss and Bucket 35's constant-$r$ collapse, it is **strictly feasible for every tested $(G, d, M)$**:
  - `C7_ceil` (`d=2..7`): `optimal` for `d=2..6`, `optimal_inaccurate` at `d=7` (`min_primal_eig = -1.51e-14`, `max_eq_res = 3.62e-10`). Even at `d=2, M=12 > vartheta(C_7)^2`, it is strictly feasible!
  - `C7_vart` (`d=2..7`): all `optimal` (`min_primal_eig = -1.72e-13`, `max_eq_res = 1.02e-10`).
  - `C7_3p30` (`d=2..7`): all `optimal` (`min_primal_eig = -2.95e-15`, `max_eq_res = 1.26e-10`).
  - `C5_sqrt5` (`d=2..7`): all `optimal` (`min_primal_eig = -2.12e-14`, `max_eq_res = 9.80e-11`).
- **Global $P_d(M)$ feasible witnesses across all $n^d$ coordinates (`d=4..7`):**
  Strictly feasible vectors ($x \ge 0$, $y \le 1$, $\hat{x}|_{B_0 \setminus \{0\}} = 0$ with `b0_max <= 1.3e-16`) exist for all `d=4..7` on both `C7_ceil` (e.g., `exp_b1_2.0` gives `s3_x/bool = 0.00792, 0.00286, 0.00095, 0.00043`) and `C5_sqrt5` (`EXACT_I2` hits `1.00000` at `d=4, 6`). These are lower bounds on $\max_{P_d(M)} S_3/S_3^{\text{bool}}$, not upper-bound certificates.

## Verdict
**Refuted as a Species-1 global obstruction candidate (`is_candidate: false`, `gate_passed: false`).**
Shell-level coupling of signed $S_3$ with $x \ge 0$, $y \le 1$, $x(y-x)=0$, and $B_0 = 0$ satisfies all localizer PSD and nullspace conditions even at $M = \lceil \vartheta(C_7)^d \rceil$ across $d = 2..7$, giving zero separation from $C_5 @ \sqrt{5}$. Conversely, adding 2-point `r(edge) = 0` with `B_0 = 0` and `rhat >= 0` collapses back to Lovász $\vartheta(C_7)^d$ (trivial on integer $M = \lceil \vartheta^d \rceil$ and saturated at `ratio = 1.000000` for $d = 4..7$, Bucket 25). Closing the gap requires coupling signed 3-point bispectrum phases to non-shell physical coordinates (full $d=4$ 3-point moment SDP, Bucket 27 territory) without relying on $B_0 = 0$ shell averages alone.
