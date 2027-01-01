# Move 128 — Asymmetric Convexity Reduction, Complete $2^n$-Clique-Ray Hierarchy $\mathrm{CLQ}_n(C_p)$, & $n=4$ Collapse of $\mathrm{LL}_n^{\mathrm{all}}(C_7)$

| Field | Value |
| :--- | :--- |
| Status | closed (succeeded by [`move129`](../2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/README.md)) |
| Started | 2027-01-01 |
| Question | Can asymmetric or complete product Legendre-Lovasz / 2^n-clique-ray hierarchies beat Lovasz theta asymptotically on C_7, C_9, C_11, C_13? |
| Builds on | [`move127`](../2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/README.md), [`move126`](../2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/README.md), Move 109 `Q3-B` ([`TRACK1_CONSERVATION_REALIZABILITY.md`](../2026-12-31_move109-direct-breakthrough-strike/phase1_moves/TRACK1_CONSERVATION_REALIZABILITY.md)) |
| Assumption it breaks | Drops Move 126's restricted symmetric weight pool (adding the missing star ray $R_0 = (1, \frac{1}{2}, 0, \dots, 0)$ and testing the **entire** infinite-dimensional product cone $\mathrm{TH}(\overline{C_p})^n$ via exact alternating-SDP separation) |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 128 results ([`REPORT_M128_CLIQUE_RAY_HIERARCHY_AND_LL_COLLAPSE.md`](REPORT_M128_CLIQUE_RAY_HIERARCHY_AND_LL_COLLAPSE.md)):**
  - **Theorem 128.1 (`proved (written)` + `computer-assisted`):** Asymmetric product weights **never** beat symmetric ones on $S_n \ltimes \{\pm 1\}^n$-symmetric autocorrelations ($\vartheta(C_p, w_{\mathrm{even}}) \le \vartheta(C_p, w)$, `100/100` PASS on `C_5..C_11`, `max_viol = 1.29e-10`). Move 127's $e_{\{0,1\}}^{\otimes 2} \otimes w^{(1/2)}$ cut worked solely because Move 126 omitted the symmetric star ray $R_0$.
  - **Theorem 128.2 (`proved (written)` + `computer-assisted`):** Complete $2^n$-clique-ray hierarchy $\mathrm{CLQ}_n(C_p)$ (`R_0..R_h` + Delsarte PSD) gives exact `C_5^{1..4} = 2, 5, 5^{3/2}, 25`, Baumert values `h(p/2)^{n-1}` on `C_7^2 (10.5)`, `C_9^{2,3} (18, 81)`, `C_{11}^{2,3} (27.5, 151.25)`, `C_{13}^{2,3} (39, 253.5)` (honestly crediting Baumert et al. 1971; `Pure-CLQ` without PSD is strictly weaker!), and **strictly beats both $\vartheta_7^3$ and Baumert at $C_7^{\boxtimes 3}$: `36.3315404719 < min(36.5172832692, 36.75)`** (`root = 3.31203261`, only 2 active clique cuts `(0,0,2)` and `(0,3,3)`, dual gap `7.8e-14`), before snapping back to $\vartheta_7^4$ at $n = 4$. Exact `Fraction` Baumert vertex-cover certificate `C_9^3 <= 81/1` matches Move 127's $H_3$ witness (`alpha(C_9^3) = 81`).
  - **Theorem 128.3 (`computer-assisted` + `numerical`):** Exact alternating-SDP separation over ALL of $\mathrm{TH}(\overline{C_p})^n$ proves `CLQ_3(C_7) = 36.33154047` is already optimal (`verify_viol = 0.99999998`, `25` restarts), **collapses $\mathrm{LL}_4^{\mathrm{all}}(C_7) = \vartheta_7^4 = 121.15219321$** (`4` rounds, `38` cuts, `verify_viol = 1.00000000019`, `40` restarts, `max|1st-order| = 1.78e-15`, $\widehat{B_4}(0,0,3,3) = 2.1658 \ll 50.3579$) and **collapses $\mathrm{LL}_4^{\mathrm{all}}(C_9) = \vartheta_9^4 = 361.39459178$** (`1` round, `70` cuts). Move 117 $H_2^{\mathrm{LP}}$ lifts to `INFEASIBLE` at `n = 2` (`g_crit = 0.023574 > g_Ocean`) and gives `gap = 0` at `n = 3` (`g_crit = 0.001700`) and `n = 4` (`g_crit = 0`). `C_7^2` has `0` induced `C_5` subgraphs.
- **Next step (`Move 129`):** All 1-coordinate product Legendre–Lovász hierarchies are now **closed** asymptotically at $n = 4$. Pivot upper-bound effort strictly to **entangled non-product cuts** on $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})$ / $\mathrm{TH}(\overline{C_7^{\boxtimes 3}})$ (beyond product rays) and **nonlinear $\{0,1\}$-integrality cuts** on $\Psi_I$ (self-spike & negative-pocket constraints), alongside the `S4` `d = 6` gap-reality probe (`target ~1,210`).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M128_CLIQUE_RAY_HIERARCHY_AND_LL_COLLAPSE.md` | Full proofs of Thms 128.1–128.3, tables, dual certs, and strategic close | yes |
| `checks/check_track1_convexity_and_clique_ray_hierarchy.py` | Track 1 standalone verifier (`PASS`, `-W error`, `1.80s`) | yes |
| `checks/check_track2_full_ll_collapse_and_h2_lift.py` | Track 2 standalone verifier (`PASS`, `-W error`, `31.05s`) | yes |
| `data/track1_convexity_and_clique_ray_hierarchy.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_full_ll_collapse_and_h2_lift.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_convexity_and_clique_ray_hierarchy.py`, `PASS`, `1.80s`):** Thm 128.1 `100/100` (`max_viol = 1.29e-10`), `theta(C_p, R_j) = 1.0` (`max_ray_err <= 3.36e-11`); Thm 128.2 exact `CLQ_n(C_p)` table (`C_5..C_13`), `CLQ_3(C_7) = 36.33154047` (dual gap `7.8e-14`, slack `-1.8e-14`, 2 active clique cuts), `Pure-CLQ` no-PSD comparison, exact `Fraction` Baumert certificates (`C_9^3 = 81/1` matching $H_3$), `8/8` real codes `0` violations, min-peak flat Delsarte decay exact to `6.11e-16`.
2. **Track 2 (`check_track2_full_ll_collapse_and_h2_lift.py`, `PASS`, `31.05s`):** `C_7^3 LL_3^all = 36.33154047` (`1` round, `verify_viol = 0.99999998`), `C_7^4 LL_4^all = 121.15219321 == vt_7^4` (`4` rounds, `38` cuts, `verify_viol = 1.00000000019`, `max|1st| = 1.78e-15`, `a_hat(0,0,3,3) = 2.1658 <= 50.3579`), `C_9^4 LL_4^all = 361.39459178 == vt_9^4` (`1` round), `H_2^LP` (`n=2` `INFEAS`, `n=3` `gap=-1.5e-17`, `g_crit=0.001700`, `n=4` `gap=-2.2e-16`), `0` induced `C_5` in `C_7^2`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M128.1` (Asymmetric-to-symmetric convexity reduction)** | `proved (written)` + `computer-assisted` | `REPORT_M128` §1 | `checks/check_track1_convexity_and_clique_ray_hierarchy.py` | `C_5, C_7, C_9, C_{11}, C_{13}` `PASS` |
| **`M128.2` ($\mathrm{CLQ}_n(C_p)$ & strict `C_7^3 = 36.33154047` synergy beat)** | `proved (written)` + `computer-assisted` | `REPORT_M128` §2 | `checks/check_track1_convexity_and_clique_ray_hierarchy.py` | `C5_2, C5_4_lin, C5_4_kf, I_3..I_108, C9_H3` `PASS` |
| **`M128.3` ($n=4$ collapse of $\mathrm{LL}_n^{\mathrm{all}}(C_7)$ & $H_2^{\mathrm{LP}}$ lift)** | `computer-assisted` + `numerical` | `REPORT_M128` §3 | `checks/check_track2_full_ll_collapse_and_h2_lift.py` | `C_7^3, C_7^4, C_9^4` `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/checks/check_track1_convexity_and_clique_ray_hierarchy.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/checks/check_track2_full_ll_collapse_and_h2_lift.py
```

## Closing summary

Move 128 proves asymmetric product Legendre–Lovász cuts never beat symmetric ones (`Thm 128.1`), discovers the strict finite-$n$ synergy beat `CLQ_3(C_7) = 36.33154047 < min(vt_7^3, 36.75)` alongside exact `Fraction` Baumert certificates (`C_9^3 = 81`, `Thm 128.2`), and collapses the entire infinite-dimensional 1-coordinate product hierarchy $\mathrm{LL}_n^{\mathrm{all}}(C_7)$ back to $\vartheta(C_7)^{4m}$ at $n = 4$ (and on $C_9^{\boxtimes 4}$), cleanly isolating entangled non-product cuts and nonlinear $\{0,1\}$-integrality as the surviving upper-bound fronts.
