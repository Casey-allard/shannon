# `r2_p3_w17` — Exact Independent $\vartheta_3(C_7^{\boxtimes 4})$ Primal-Dual Check

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — finite-$d=4$ benchmark check, not an asymptotic $\Theta(C_7)$ candidate)  
**Solver:** `CLARABEL` `0.11.1` (`direct / faer`, 8 threads, float64, Python `3.15`)

## Headline Result

For the full two-sided 3-point Terwilliger SDP $\vartheta_3(C_7^{\boxtimes 4})$ (without Booleanity normalization; all $19$ $B_4$-isotypic blocks of $M_0$, all $19$ of $M_{\overline{0}}$, $M_{\mathrm{glob}}$, $y \ge 0$, $y_p \le y_0$, and $y_t \le y_p$ for all $T=3{,}130$ independent-triple orbits):

| Quantity | Value |
|---|---:|
| Primal objective $N y_0$ | **`119.536682314635`** |
| Dual objective $N (b^T z)$ | **`119.536682926537`** |
| Duality gap (unscaled / scaled) | `6.119e-07` / `2.549e-10` |
| $\ell_1$-residual-padded dual UB ($N(b^T z + \|A^T z + c\|_1)$) | **`119.538928497980`** |
| $\vartheta(C_7)^4$ | `121.152193205292` |
| $\vartheta_3(C_7^{\boxtimes 4}) - \vartheta(C_7)^4$ | **`-1.615510890657`** |
| Ratio $\vartheta_3(C_7^{\boxtimes 4}) / \vartheta(C_7)^4$ | **`0.986665442466`** |
| 4th root $\vartheta_3(C_7^{\boxtimes 4})^{1/4}$ | **`3.306551562553`** (vs. `3.317667207394`) |
| Bucket 27 floor $(1 - (3/7)^4)\vartheta(C_7)^4$ | `117.065009677750` |
| $\vartheta_3(C_7^{\boxtimes 4}) - \text{floor}$ | **`+2.471672636885`** (`1.021114×`) |
| Deficit share of Bucket 27 margin $(\vartheta^4 - \vartheta_3) / ((3/7)^4 \vartheta^4)$ | **`0.395263` (`39.53%`)** |

**Correction to Bucket 27's informal summary ratio:** Bucket 27's table prints `0.9043 -> 0.9321 -> 0.9620 -> 1.0000`, which suggests saturation already at $d=4$. In fact, $\vartheta_3(C_7^{\boxtimes 4}) \approx 119.536682$ is still strictly below $\vartheta(C_7)^4$ by `1.615511` (`0.986665×`). It sits `+2.471673` above the $(1-(3/7)^4)\vartheta(C_7)^4$ floor and remains consistent with Bucket 27's asymptotic fixed-level kill ($\lim_{d\to\infty} \vartheta_3(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$).

## Formulation & Exact Symmetry Reduction

- Built from scratch in [theta3_terwilliger.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/theta3_terwilliger.py) with no shared repo SDP code.
- $G = C_7^{\boxtimes 4}$, $N = 2{,}401$, $P = 30$ non-edge pair orbits, $T = 3{,}130$ full $(B_4 \ltimes \mathbb{Z}_7^4)$ independent-triple orbits (`17,647` $B_4$-orbits of ordered pairs, `5,198,640` ordered independent pairs in $\overline{N}(0)^2$), `n_vars = 3,161`.
- $B_4$-isotypic decomposition via exact row-major Young symmetrizers on $E^{\otimes(4-b)} \otimes O^{\otimes b}$ ($\dim E = 4, \dim O = 3$): **19 irreps**, $\sum m = 507$, $\max m = 60$, $\sum m^2 = 20{,}475$.
- Diagonal projector bases (`diag_Nbar` and `diag_Vnz` are diagonal to `<= 9.2e-16` in every block) cut `triple_mats` nonzeros by `53.4×` (`31,978,856` → `598,626`, `0.9%` dense).
- Scaling the objective from `c[0] = -2401` to `c[0] = -1.0` reduced primal feasibility residual by `7,375×` (`1.77e-5` → `2.40e-9`) and scaled dual residual by `44×` (`1.78e-6` → `4.02e-8`).
- Full lazy-block optimality check: solving with all `19` $M_0$ blocks + trivial $M_{\overline{0}}$ block (`Mb_b0_4_`) + $M_{\mathrm{glob}}$ + nonnegativity + subpair cuts (`A=(22189, 3161)`, `nnz=359,430`, `407.76s`) yields `min_eig >= +9.1428e-06` on **all 18 omitted non-trivial $M_{\overline{0}}$ blocks** and `min_ie >= +0.851738` on all `3,130` 3-vertex inclusion-exclusion cuts. Thus the solution is primal-feasible and dual-feasible for the full 38-PSD-block SDP.

## Numerical vs. Proved / Exact Separation

- **Numerical (`CLARABEL` float64, `status=AlmostSolved`):**
  - `C_7^4` full solve: `primal_obj = 119.536682314635`, `dual_obj = 119.536682926537`, `duality_gap = 6.119e-07`, `eq_residual_primal_max = 2.398e-09`, `eq_residual_dual_max_scaled = 4.025e-08`, `eq_residual_dual_l1_scaled = 9.353e-07`, `min_primal_eig = +8.799e-14`, `min_dual_eig = +3.373e-14`, `min_nn_primal = +1.763e-13`, `min_nn_dual = +2.585e-13`.
  - Earlier unscaled run (`c[0] = -2401`, `task-120`): `119.537131759861` (`eq_p=1.77e-05`, `eq_d=1.78e-06`, `viol_mb=[]`).
  - `SCS` `QDLDL` (1500 iters, `task-99`) had **not** converged (`pobj=121.1428`, `res_dual=2.17e-02`), illustrating why interior-point `CLARABEL` verification was essential.
  - Note: `CLARABEL` reported `AlmostSolved` (not `Solved`) because `tol_feas = 1e-8` hit float64 conditioning around `eq_d_sc = 4.025e-08`.
- **Verification checks (exact up to float64 roundoff):**
  - `C_7^2` full unreduced vs. $B_2$-block eigenvalues: `M0_max_eig_diff = 4.619e-14`, `Mb_max_eig_diff = 4.619e-14`.
  - Real zero-conflict `C_7^2` `M=10`: `min_M0 = -1.24e-16`, `min_Mb = +2.50e-16`, `dc_schur = -4.44e-16`, `min_ie = 0.428571`.
  - Real zero-conflict `C_7^4` `M=100` ($I_{10} \times I_{10}$): `min_M0 = -3.86e-17`, `min_Mb = -2.44e-18`, `dc_schur = +8.88e-16`, `min_ie = 0.875052`.
  - Note: exact pure Kronecker Lovász matrix $(Y^{(1)})^{\otimes 4}$ fails to lift into $\vartheta_3(C_7^{\boxtimes 4})$ (`SCS` `max min_eig = -4.960e-02`) because $y_1^{(1)} = 0$ zeros 16 of 30 pair orbits.
- **Block-subset ablations on $C_7^{\boxtimes 4}$:**
  - `b=0 + Mb_triv` (`8.29s`): `121.152194323770` (tight at $\vartheta^4$; `11` violated $M_0$, `13` violated $M_{\overline{0}}$).
  - `b=0,3,4 + Mb_triv` (`25.08s`): `121.152195937101` (tight at $\vartheta^4$; `7` violated $M_0$, `14` violated $M_{\overline{0}}$).
  - Dual trace concentrates heavily in `b=1` (`M0_b1_3_1 = 10,691.7`, `M0_b1_21_1 = 7,102.5`), `b=0` (`M0_b0_31_ = 9,057.0`, `M0_b0_4_ = 4,249.4`), and `b=2` (`M0_b2_2_2 = 4,635.7`, `M0_b2_2_11 = 2,533.1`).
- **Killed / Not claimed:** No all-$d$ $\Theta(C_7)$ upper bound is claimed. No Lean proof is claimed.

## Calibration Table ($d=1..4$)

| Graph | $N$ | $P$ | $T$ | $\vartheta^d$ | Floor $(1-(3/7)^d)\vartheta^d$ | $\vartheta_3$ (`CLARABEL`) | $\vartheta_3 / \vartheta^d$ | $\vartheta_3^{1/d}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5^1$ | 5 | 1 | 0 | `2.236068` | — | **`2.000000000005`** | `0.894427` | `2.000000` |
| $C_5^2$ | 25 | 3 | 5 | `5.000000` | — | **`5.000000003352`** | `1.000000` | `2.236068` |
| $C_7^1$ | 7 | 2 | 1 | `3.317667` | `1.895810` | **`3.000000000006`** | `0.904250` | `3.000000` |
| $C_7^2$ | 49 | 7 | 35 | `11.006916` | `8.985237` | **`10.259282828098`** | `0.932076` | `3.203012` |
| $C_7^3$ | 343 | 16 | 406 | `36.517283` | `33.642745` | **`35.127306209505`** | `0.961936` | `3.275027` |
| $C_7^4$ | 2,401 | 30 | 3,130 | `121.152193` | `117.065010` | **`119.536682314635`** | **`0.986665`** | **`3.306552`** |

## Files
- [theta3_terwilliger.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/theta3_terwilliger.py)
- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/script.py)
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/output.json)
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/submission.json)
- [README.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w17/README.md)
