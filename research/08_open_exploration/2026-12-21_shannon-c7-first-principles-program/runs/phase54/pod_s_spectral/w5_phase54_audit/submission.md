# w5_phase54_audit — Phase 54 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-231** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Known φ facts/baselines recorded; no Phase54 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase54_baselines.json`, `outputs/verify_phase54_audit.json` (valid JSON).

## Known facts
φ(1/k)=ln k=−lnC, φ(1)=0, φ≥−lnC equality at uniform-support C; curved/cusps not PWL. R2=ΣE[−lnC]−target,Rφ=ΣE[φ(C)]−target,Rφ≥R2 always; known R2 negative n12/n15, Rφ positive all tested (n9 C1 .429682791149 min known).

## Pending
No Phase54 w1/w2/w4 b≤φ candidates/margins or w3 concave-envelope/tangent/proof-route outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT SEMI-AUDIT — inflated margins invalid; corrected results
Pointwise b≤φ ⇒ M_b≤Rφ same crystal; earlier w3 rho≈.493/.45707 impossible/INVALID. Current w3 02_lp_correct rho=.416840954663/.416840855903 <Rφ .42968279; max_violation~9e−8/3e−8 numeric not rigorous. w4 scalar: −lnC worst −.025739337 (n12 negative R2),1−C worst −.570053,C² invalid minφ−b=−1,lnC worst−8.51,tangents invalid except node1/3 (worst−94.34),b=φ margin=Rφ positive worst .429682791149 at n9_C1. φ pointwise supremum of C-only scalar bounds ⇒ no scalar b can yield margin>Rφ; no improvement. w1/w2 no outputs at wrap. Semi-audit; no finite-only Θ claim.

## Correction confirmation
Initial w3 rho~.493 due E[C²] misuse; earlier .45707 due −ln(E[C]); invalid. Corrected .416840954663 at n9_C1, all11 margins positive (.41684–.98617) ≤Rφ; max violation~9e−8. Lead G .409867<Rφ. No valid >Rφ bound; w4 scalar cap stands.

## w1 phi_bounds outputs audited
b0=−lnC margin=R2 fails n12 negative (min −.098152577);1−C,lnC,(1−C)² valid but negative margins; α-half fails;C² invalid max viol1; quadratic LS invalid .08182. chord2 valid grid4001/all22 known positive min .222930568(D171_minR2_negative),n9C1 .352176. chord_fine16-knot valid/all22 positive min .296452262(n6_Rφmin),n9C1 .426883,max1.016112 n21. Best tested scalar chord_fine; numerical finite-known validity only, no universal Rφ>0 proof; margins≤Rφ; w2 no outputs. Semi-audit; no finite-only Θ claim.
