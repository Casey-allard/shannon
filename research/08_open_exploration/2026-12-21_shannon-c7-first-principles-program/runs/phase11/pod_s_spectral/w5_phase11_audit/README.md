# w5_phase11_audit — Phase 11 independent Gibbs/CE audit at u1

**Worker:** `c7-s-w5` · **task-101** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase11/pod_s_spectral/w5_phase11_audit/`.

## Files
- `scripts/ce_audit.py` — Gibbs/CE identities, t-parametrization, candidate evaluations, 30 random n2 LP vertices, n3 coset samples; writes `outputs/ce_audit.json`.
- `outputs/verify_phase11_audit.json` — consolidated pass/discrepancies.
- `outputs/coset_ce_witness.json` — explicit n3 coset mixture with negative CE RHS.

## Key results
- **Identities verified** (hyperplane n3, n1 vertex, n2 candidates, n3 sparse/cosets):
  `t=p/m`, `m=θ^{-n}`, `Σt=θ^n`, `W^⊗n t=1` residual ≤4.5e-16 (hyperplane; ≤4e-13 other n3), `K(x,y)=t_y W_xy` row sums1, q marginals p; `H−L=mΣ t_x(−ln t_x)` exact (normal identity); `H(Y|X)=H−L+nΛln(1/u1)` exact; `Λ=E_q[a]/n`; CE RHS=`mΣ t_x h_bin(t_x)−nΛln(1/u1)` with binary entropy h. Hyperplane CE RHS=`0.117455862` (matches Phase6 reference .11745586); H−L=`0.294034635` exactly strong target.
- **CE positivity FALSE on P_n n≥2.** Uniform full-support p=1/7^n is in P_n; t=(θ/7)^n; Λ=2u1/(1+2u1)=0.5260475418; nΛln(1/u1)=0.3097697262 n. Independent values match lead: n=1 CE `+0.382019891`; n=2 `−0.086832451`; n=3 `−0.590250355`; n=4 `−1.039214211`; n=5 `−1.435940525`. Actual H−L=n(ln7−lnθ)=0.7466482615 n positive; `H−L≥CE RHS` still holds. So CE alone cannot prove positivity/gap; "all known candidates positive" must exclude uniform and nonuniform coset mixtures.
- **Coset counterexample:** 8 Dirichlet coset mixtures in P3 all have negative CE RHS (min `−0.555359714`, weights in witness JSON), while H−L=2.15743>0. Again CE inequality valid but bound negative.
- **Other candidates:** n1 vertex CE .24294; lead n2 CE .18842; w2 best-collision .14240; w2 min-H .26120; 30 random n2 LP vertices CE range [.150213,.239772], all positive (min just above weak target .1499078, below strong .196023); lead n3 sparse CE .001137 positive; hyperplane positive .11746. All H−L≥CE.
- **w3 Phase-11 exact t bounds:** `M1=θ^{-2}=.0908519723`; `H≥fill(θ^{-2})=2.401648939 > L2=2.398523775` but `< (17/16)L2=2.548431511`; no H−L/collision counterexample; w3 notes task text target typo `(17/16)*2lnθ=2.5484315`.
- **Pass true.** No collision/H−L counterexample found; CE RHS positivity is false at uniform n≥2 and coset mixtures. No finite-only C7 claim; collision/entropy-gap targets remain open.
