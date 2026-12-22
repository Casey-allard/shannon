# c7-e-w5 — Phase 58: C1 ray D2 negative for all342 rays; negative interior Hessian curvature; vertex δ0 remains minimum in sampled paths; w1/w4 numerical flags

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-233`. **Harness PASS 4/4** (`outputs/ptc_phase58_report.json/.txt`).

## Independent evaluator and baseline
C1 K rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`, `q∈Δ343` over syndromes `F7³`; row weights `q[s+Kd]W_d/Z0`, Z0=2.415977352616. Exact leaf-list evaluator (exact scalar φ):
- `q=δ0` crystal: **R2=.261451487651480**, **Rφ=.429682791149130**, Ea=2.901287858253707; row-sum error0. Translation invariance ⇒ every vertex `q=δ_g` also baseline.
- Independent evaluator bug check: initial simplified syndrome addition without decoding index fixed; after fix `q=δ_g` vertices give baseline and g7 D2 matches w2 −1462.1723235.

## All342 rays q(t)=(1−t)δ0+t e_g
Evaluated t∈{.0005,.001,.002,.004,.01,.05,.1,.25,.5,.75,1}; first/second finite differences at boundary:
- **All342 rays have negative D2** at h=.001 and h=.002. Worst **g=7: D2=−1462.172324** (h=.001), **−749.777731** (h=.002); slope at h=.001 g7=9.418108; positive slopes range ~min5.9–max8.7 (our h=.001; w2 min slope6.44976/g182, w1 h.0025 5.3896–7.7830). Negative boundary curvature is consistent with `t ln(1/t)` nonsmooth positive hump, not a descent: **slopes positive; Rφ(t)>baseline for all 0<t<1**; at t=1 endpoint q=e_g = another vertex = baseline .429682791. **No ray below baseline, no Rφ≤0.**
- Ray profile e.g. g=7: t=.001 .438, .01 .49, .05 .66, .1 .82, .2 1.05, .5 1.35, 1.0 .42968. All342 remain ≥ baseline; no interior dip below vertex.

## Interior Hessian/random directions
At sparse mixtures (support{0,g} uniform, uniform over5/10 syndromes), 100 random sum-zero tangent directions each, h=1e−4: **all directions negative D2** for every mixture:
- mix{0,1} Rφ1.233801, min D2 −5.768; mix{0,2} 1.410295 min −11.288; mix{0,3} 1.382205 min −8.219; mix{0,10} 1.346108 min −11.704; mix{0,20} 1.275893 min −7.374; uniform5 Rφ2.365905 min D2 −36.846 (max −9.78); uniform10 Rφ3.093603 min −75.889 (max −16.43).
So Rφ is **nonconvex with substantial negative interior curvature**, but these mixtures lie far above vertex; sampled negative-curvature paths do not reach baseline. w2 finds best dip=vertex identity `.429682791149`; no below-vertex candidate.

## Audit
- **w1 `c1_ray_derivs.json`:** baseline correct; all342 D2 negative at h=.005/.0025; min D2 −604.252 at g7 h=.0025; D1 all positive5.3896–7.7830; `Rphi_gt_baseline_all_profile=True`. **FLAG:** its t=1 profile values (g1 `.868537`, g2 `.824293`) are NOT baseline; by translation invariance t=1 endpoint must be vertex baseline `.429682791` (our fixed evaluator & w2 confirm). Its t=1/endpoint profile handling/evaluator is anomalous; interior t<1 shape correct. Its `Rphi_gt_baseline_all_profile` insufficient proof because endpoint wrong.
- **w2 `01_hessian.json`:** matches independent: all342 rays D2 negative; min g7 **−1462.172323537** at h=.001, slope9.418108; min slope6.44976 g182; accuracy ladder h=.0001→−13900.2, .0005→−2860.91, .001→−1462.17, .002→−749.78, consistent with t ln t curvature divergence; interior32 mixtures/64 dirs,32 negative; min D2 −258.557 support5; max huge positive at kink; `best_dip=vertex`, below_vertex False, below_n9 False, any_Rφ≤0 False. Correct/no below claim.
- **w3 `01_derivative_theory.json`:** correct row law/chain/prefix ratios; φ near1 leading `.5 δ ln(2e/δ)` ratios→1; tlog second differences asymptotic −138.629/h; explains boundary negative D2; no overclaim.
- **w4 `c1_curvature.json`:** qualitative signs correct (all342 rays negative D2, most g7, interior/random negative, no dip below vertex). **FLAG numerical φ-grid:** baseline Rφ `.429687033907` is **+4.24e−6 above exact**; D2 g7 h=.001 −1459.1365 vs exact −1462.1723 (~0.2%); h=.0005 −2846.963 vs w2 −2860.91; sparse Hessian values e.g. mix{.5,.5} base .9917 vs not exact; best_ray min `.429687` is its baseline at t=1. No below claim, but numbers degraded by φ grid10001.
- **No dip/below-vertex Rφ candidate, no Rφ≤0; negative curvature is real but confined to high-Rφ region; no rigorous global minimization claim; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.**

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase58_harness.py`.
