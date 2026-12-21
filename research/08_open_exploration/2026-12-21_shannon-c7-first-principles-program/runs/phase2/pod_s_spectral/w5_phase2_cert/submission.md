# w5_phase2_cert — Phase 2 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **Status:** complete, no blockers. Write scope only
`runs/phase2/pod_s_spectral/w5_phase2_cert/`; Phase-0/1 inputs read-only.

## Files

`README.md`, `submission.md`, `outputs/certification.md`, and:
scripts `anchors_check.py`, `hom_density_cert.py`, `reflexive_lp_repro.py`,
`reflexive_counterexample.py`, `vsc_cert.py`, `phi_box_cert.py`, `inertia_bound.py`,
`esh_recheck.py`, `asymmetric_corner_cert.py`, `verify_phase2.py`,
`phase2_audit_report.py` (+ copied read-only Phase-1 helpers).
Outputs: `anchors_recheck.json`, `hom_density_cert.json`, `reflexive_lp_repro.json`,
`reflexive_counterexample.json`, `vsc_recompute.json`, `phi_box_cert.json`,
`inertia_bounds.json`, `esh_recheck.json`, `asymmetric_corner_cert.json`,
`verify_phase2_selftest.json`, `phase2_audit_report.json` + logs.

## Reproduced / certified results

1. **Anchors:** all Phase-0 anchors re-verified exactly; **no discrepancies**
   (`theta(C5)=sqrt5`, `theta(C7)=3.3176672073940954…`, `alpha ladder`, G27
   `alpha=6 rank_Q(I−A)=7 theta=9`).
2. **Exact hom-density identities** (`hom_density_cert.json`):
   `t(K2,C5^refl)=3/5`, `t(K2,(C5²)^refl)=9/25`, `t(K2,C7^refl)=3/7`,
   `t(K2,(C7²)^refl)=9/49`; exact multiplicativity verified for
   `F∈{K2,K3,P3,C4}` on products.  Complement nonmultiplicativity exact:
   `t(K2,C5bar)=2/5`, `t(K2,(C5²)bar)=16/25 ≠ 4/25`.
   `f=1/t(K2,G^refl)` fails validity C5 (`5/3<2`), C7 (`7/3<3`) and has exact
   monotonicity counterexample `K2⊔K1 ≤_c P3`: `f=9/5>9/7`.
3. **Reflexive monomial LP** (`reflexive_lp_repro.json`): lead 9-F LP optimum
   `f(C7)=3.5` reproduced; tight constraints
   `{Petersen,P3,P7,C6,C8,K2,3,K2,4,K2,5}`; dual marginals y≤0 with only
   `C6=-1`, `edgeless=-0.154151=ln(6/7)` nonzero; dual objective equals primal log
   to 2e-15, stationarity `c−Aᵀy` residual 6.4e-15, complementarity 2.4e-15.
   Exponents are nonunique/ill-conditioned (lead |e|max~320, w2~587); no exact proof
   of global optimum 3.5.  w2 extended 38-F LP: `f(C7)=√10=3.1623`; with `Theta_lo`
   constraint `3.258840754747`.
4. **MAJOR FALSIFICATION — reflexive-monomial LP candidates invalid on disconnected
   graphs** (`reflexive_counterexample.json`): using exact rational `t` and exact
   component-additive alpha, the reported w2 `extended_LP` minimizer gives
   `G=K2⊔K1⊔K1` (α=3) `f≈0.187<3` and `G=P3⊔K1` (α=3) `f≈1.470<3`;
   `extended_LP_with_Theta_lo` gives `0.195` and `1.455`; lead 9-F minimizer gives
   `K3⊔K1` (α=2) `f≈0.590<2`, `P3⊔K1` `f≈2.847<3`.  Margins are huge vs float64
   noise.  w2's wider validation tested only connected graphs (+ edgeless), missing
   this; w2's own validation also reports monotonicity failures on connected pairs.
   Therefore the sub-θ LP points are not admissible bounds/spectral points.
5. **VSC** (`vsc_recompute.json`): independent perspective SDP both solvers:
   C5 `2.000000084/1.9999999998`, C7 `3.000000012/2.9999999956`,
   C5² `5` exact by sandwich, C7² `10.9367220726` (CLARABEL; tight SCS
   `10.9367220403`; Phase-1 w4 default SCS was `2.5e-4` low).  Non-submultiplicative
   finite trap.
6. **Phi_box** (`phi_box_cert.json`): exact `r_+(C5)=r_+(C7)=2`, `Phi_box=3`
   (integer rank-2 factors + rank-1 non-bipartite proof).  C7² exact integer rank-10
   Gram: all 980 nonedges negative, rank 10 mod prime → `r_+∈[9,10]`,
   `Phi_box≤11`; exact `sqrt11<theta`.  C7⁴ rank146 witness re-verified (all
   2,785,160 nonedges negative) → `Phi_box≤147`, root 3.482>θ.
7. **Inertia** (`inertia_bounds.json`): matches w3 exactly n=1..4:
   C7→3, G27→6=α, C7²→21, C7³→117, C7⁴→825; bounds far above α.
8. **ESH** (`esh_recheck.json`): all 9 w3 orbit files match independent Aut-orbit
   counts (p5d1 2/1/1, p7d1 4/4/3, p7d2 63/627/5061).  C7² probes k3/k4
   `11.006915728`/`11.006915716` exceed exact θ² `11.006915699` by `2.9e-8`/`1.7e-8`
   → solver tolerance, no strict improvement.
9. **w4 `C_lambda`** (`asymmetric_corner_cert.json`): exact rational brackets verify
   C7 below theta requires `λ>7/(3θ)=0.70330542139158…`; Kbar2/C3 exact witness
   `(λ,λ)` requires `λ≤1/2`; gap `0.2033054>0`; G27 window `[9/14,3/4]` inside
   forbidden region.  Tensor-root values θ-tight.
10. **w1**: 120 small type classes θ=α to 2e-10 recorded; named H5(U) numerical
    full vs orbital agree ~1e-5; `03c` row 1 time-limited (`alpha=67`, status 1) is
    not exact.  No independent re-solve of the 120 orbital SDPs.

## Discrepancies / tolerance issues

- **w2 sub-θ reflexive-monomial LP points are invalid on disconnected graphs**
  (above); w2's wider validation omitted disconnected graphs; w2 also finds
  connected-pair monotonicity violations for all three LP minimizers.
- **Lead `PHASE2_LEAD_NOTES.md` complement example normalization:** quoted
  `0.2`/`0.32` are `|E|/n²`; correct hom densities `t(K2,H)=2|E|/n²` are
  `2/5` and `16/25` (still nonmultiplicative: `16/25≠4/25`).
- **LP 3.5 is numerical, nonunique, ill-conditioned**; no exact dual proof reported.
- **ESH probes** raw values above exact θ² by ~2e-8 (CLARABEL tolerance);
  **w3 `03_other_bounds` C7² theta** `11.006930759` is `1.5e-5` above exact
  `θ²=11.006915699` (`optimal_inaccurate`).
- **w4 single-graph rigidity counterexample** relies on numerical SDP feasibility
  (CLARABEL/SCS); Kbar2 forcing and threshold kills are exact; no independent
  re-solve of the single corner membership claimed here.
- General rule: raw solver values below exact α(G) or below audited `Θ_lo` are noise;
  use `tol≥1e-4` or exact certificates; never promote a finite solver value to a
  proven all-n bound.
