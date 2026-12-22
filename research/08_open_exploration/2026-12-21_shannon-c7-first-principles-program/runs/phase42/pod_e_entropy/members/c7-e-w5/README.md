# c7-e-w5 — Phase 42: P4/P5 audit; w1 P4 evaluator correct, w4 P4 values invalid by missing u1 factor; no drop

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-194`. **Harness PASS 5/5** (`outputs/ptc_phase42_report.json/.txt`).

## Independent setup
`A=R⊗n`, `R=W7[:5,:]`, `W7=I+u1 Adj(C7)`, rank(R)=5, RHS `θ^−n 1`; structural rank `5^n`. Verified P4 shape625×2401, nnz50625, affine dim1776; P5 shape3125×16807, nnz759375, affine dim13682; uniform feasible residual `<1e−14`; `S=W7 pinv(R)`, `S·1=1`, sum implied.

## Resolved P4 evaluator discrepancy
**Independent direct evaluation of `p1^4`** (p1 weights from w3; 625 support ×81 offsets; Wp residual `5e−18`) gives:
- `Ea=.936452722456`, `target=.551441990318`, `C_full=.253740901883`
- EC all `.709737283274`; EL all `.401823523787`; Ephi all `.465817429776`
- **R2=1.055852104831**, **R_phi=1.311827728785**, **R_J=R_full=.819999613600**.

This **confirms w1’s evaluator** (its known `p1^4` R2 1.055852, Rφ1.311828, RJ/Rfull .819999614) and **refutes w3’s `p1^4 R2 .819999614`** — w3 conflated R2 with R_J/R_full; for this non-uniform product `C_i` varies with x so `R2>R_J`.

**w4 P4 evaluator bug:** in `eval_general`, `E = Σ_sites pᵀ(Adj_site ⊗ W_others)p / m`. `Adj` entries are `1 = ∂W/∂u1`, so each term is `u1^{wt−1}`; summing gives `pᵀW′p/m = Ea/u1`, **missing factor u1**. Thus w4’s `E` and `target=E ln1/u1` are both **too large by `1/u1=1.802`**. Correct `Ea_true=u1·E_w4`, `target_true=u1·target_w4`; R2/Rφ/RJ shift by `target_w4−target_true`. w4 vertices themselves are feasible P4 vertices (6/6 success, support625, residual~1e−14), only their reported metrics are wrong.

| P4 source | vertices | R2 | R_phi | R_J |
| :--- | ---: | ---: | ---: | ---: |
| **w1 (correct)** | 30/30, support623–625 | **.906211034978 – 1.020791161593** | **1.119468084008 – 1.213622665533** | min .73258 |
| w4 reported (invalid, target too large) | 6/6, support625 | .215188752 – .237355383 | .412254433 – .439214669 | .06886 – .08460 |
| **w4 corrected (`Ea=u1E`, target scaled)** | 6/6, support625 | **.978326663361 – .999912352314** | **1.181012302553 – 1.201771638080** | **.831719336384 – .847154714399** |

Corrected w4 agrees in magnitude with w1. **w4’s claimed `R_phi .412254 < n9 .42968` is FALSE** — artifact of the missing u1 factor; corrected min is **1.181012 > .429683**. No P4 vertex below n9 minima `.006290758767/.429682791149` or n3 H `.081251211/.152490662`; no R2/Rφ≤0.

## Member audit
- **w1 `p4_lp_search.json`:** 30/30 HiGHS success, status0, support623–625, residual~3e−15, sum≈1; **evaluator correct**, values above; known p1^4 & H×p1 values correct; no P4 drop.
- **w4 `P4P5_lp.json`:** P4 6/6 success/status0/support625/residual~1e−14; metrics invalid as above; P5 two samples hit time-limit status1/timeout, no vertices. No P5 values audited.
- **w2 `01_p5_lp_probe.json`:** P5 single Gaussian probe timeout 180s, **0 vertices**, no R2/Rφ; known crystal feasible residual `2.6e−18`; solver-time failure not infeasibility.
- **w3 `01_P4P5_theory.json`:** P4/P5 dims/ranks/nnz/BFS bounds correct; `p1` weights/support correct; **p1^4 R2 `.819999614` wrong** (correct R2 1.055852104831, Rφ1.311827728785, RJ/Rfull .8199996136); theory only, no LP.
- **No P5 vertices** from any member; P5 setup only. No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase42_harness.py`.
