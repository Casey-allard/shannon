# w5_h3_verify — Phase 5 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-74** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only
`runs/phase5/pod_s_spectral/w5_h3_verify/`; prior dirs read-only.

## Deliverables
`README.md`, `submission.md`;
scripts `h3_cert.py`, `phase5_audit.py`, `verify_phase5.py` (+ copied read-only
helpers `graphs.py`, `number_field.py`, `verify_candidate.py`, `rho2_eval.py`,
`verify_phase4.py`, `hom_density_cert.py`);
outputs `h3_cert.json`, `phase5_audit.json`, `verify_phase5_selftest.json` + logs.

## Certified results

1. **Phase-3 Q² 21-set valid:** own Q construction (`Q=Cay(Z7²,S_H)`); 21 distinct
   points, point-index encoding matches `indices_Q2`, all **210 pairs** checked in
   `Q boxtimes Q` with **0 conflicts**. Exact `alpha(Q²)>=21`.
2. **Phase-4 ρ₂(Q) bounds:** `4 <= rho2(Q) <= 4.006566105809835` (lower exact from
   alpha(Q)=4; upper from w1 rounded dual: objective 4.00001 + residual sum
   0.00655610581, dual blocks PSD min eig 8.24e-6; valid under |x_U|≤1).
   CLARABEL primal 3.99999998948 is 1.05e-8 below 4 (`optimal_inaccurate`) —
   tolerance noise; rho2(Q)≥4 exact.
3. **H3 lower bound on C** (`rho2(G⊠H)<=C rho2(G)rho2(H)`):
   `C >= 21/rho2(Q)^2 >= 21/r_upper^2` =
   **`280000000000000000000000000000/214034292802989145985882436363
   = 1.3082015799109814…` ≥ 1.30819**.
   If `rho2(Q)=4` exactly: **`C >= 21/16 = 1.3125`**.
   Theta-separation requires `C < theta(Q)/rho2(Q) <= theta(Q)/4 =
   1.304188688185…`. Exact incompatibility: `1.30820158 > 1.30418869`, gap
   `0.00401289 > 0`. **C=5/4 and every C<1.3041887 are dead**; H3 remains open;
   no all-n Theta bound claimed.
4. **Worker outputs:** at audit time only **w4_h3_cert** had Phase-5 outputs.
   Its `01_q21_and_C_bounds.json` agrees exactly: size 21, unique, 210 pairs, 0
   conflicts, independent; `C_lower_rational` identical to ours; conditional
   `rho2(Q)<=4 ⇒ C>=21/16=1.3125` present. w1_h3_theory had script only at audit;
   w2/w3 had no outputs; no other alpha(G²) MILP witnesses were available to
   certify (none promoted).
5. **Anchors independently reproduced:** C5 α=2, θ=√5; C5² α=5 exact B&B with
   valid witness `{(i,2i mod5)}`; C7² α=10 exact B&B; G27 α=6 exact B&B (θ=9,
   H_f≤7 prior).
6. **Helper selftest PASS:** candidate filter passes good Q=theta-like point, fails
   `f(Q)=4.5<sqrt21`; H3 arithmetic exact checks pass.

## Discrepancies / tolerances
- w1 ρ₂ CLARABEL primal below α by 1.05e-8 (`optimal_inaccurate`); exact lower 4,
  SCS above 4 by 1.63e-7. Do not report ρ₂(Q)<4.
- w1 ρ₂ upper is numerical rounded-dual bound (blocks PSD to 8.24e-6, residual
  stationarity); not exact rational certificate. Rounded 4.00657 gives C lower
  1.30819904, still >1.3041887.
- w4 cross-check consistent; no contradictions. w1/w2/w3 outputs absent at audit
  time (no claims to certify yet, not an error).
- No finite-only C7 claim; H3 itself remains open.
