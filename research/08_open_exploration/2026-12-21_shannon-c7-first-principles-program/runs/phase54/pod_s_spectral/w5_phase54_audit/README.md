# w5_phase54_audit — Phase 54 lower-bound b(C)≤φ(C)/margins audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-231** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase54/pod_s_spectral/w5_phase54_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known φ facts/baselines recorded; no Phase54 worker outputs at audit time.

## Known φ / baseline facts
- φ(C)=minimum entropy over distributions with collision C; at C=1/k, φ=ln k=−ln C; at C=1, φ=0; φ(C)≥−ln C with equality at uniform-support C values. Curved pieces/cusps, not piecewise linear.
- R2=ΣE[−ln C_i]−target; Rφ=ΣE[φ(C_i)]−target; **Rφ≥R2 always**.
- Known R2 negative: n12 −.09165432488815961; n15 −.014817757157. Rφ positive all prior tested crystals (n9 C1 .429682791149 minimum known). Known n9 C0 EC list in phase54_baselines.json.

## Pending
No Phase54 w1/w2/w4 candidate lower bounds b≤φ (definitions/coefficients/grid-domain validity), margins M_b=ΣE[b(C_i)]−target recomputation, positive all-known margin claims, or w3 concave-envelope/tangent/proof-route outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT SEMI-AUDIT — inflated margins invalid; corrected results
- **Margin identity:** if b(C)<=φ(C) pointwise, then M_b=ΣE[b(C_i)]−target ≤ ΣE[φ(C_i)]−target = **Rφ** on the same crystal. Thus any reported rho>.42968279 for n9_C1 is impossible. **Earlier w3 rho≈.493 and .45707 are INVALID** (bug; .45707 also from −ln(E[C]) vs E[−lnC]); must not be used.
- **Current w3 02_lp_correct:** rho=.4168409546632 (all_support3/no_negativeR2) / .4168408559030 (all_full7), max margin n9_C1 .41684095 **< Rφ .42968279**, no improvement. Numeric constraint violations max_violation_full7 9.09e−8/3.38e−8 — so not a rigorous pointwise proof. Margins table all ≤Rφ consistent.
- **w4 independent scalar bounds:** valid `−lnC` worst margin **−.025739337** (n12 negative-R2 witness); valid `1−C` worst −.570053; `C²` invalid minφ−b=−1; `lnC` worst −8.51; tangents invalid except node1/3 (worst −94.34); **b=φ** margin=Rφ positive all known, worst **.429682791149 at n9_C1**. Proof route: φ is pointwise supremum of C-only scalar lower bounds; any valid scalar b≤φ gives M_b≤Rφ; **cannot beat .429682791149 with scalar C-only bounds** — valid negative/no-go result.
- **w1/w2:** only scripts/logs, no outputs at wrap. No valid bound with margin>Rφ or positive all-known margin beyond actual Rφ found. Semi-audit; no finite-only Θ claim.

## Bug history / correction confirmation
- **Initial inflated w3 rho≈.493 came from E[C²] misuse**; earlier .45707 from −ln(E[C]) vs E[−lnC]. Both INVALID. Corrected w3 rho=.416840954663 at n9_C1; all 11 margins positive (C0 .485269559,C1 .416840955,D141id .551268757,D141perm .526229924,D171 .575981600,D149neg .607540820,n15 .678715051,n18split .831200177,n18n9φ² .833681909,n21D141n9φ .943070879,n21n9φ²H3 .986167036) but each ≤Rφ; max violation~9.09e−8. **Lead two-basis G=.409867 also below Rφ.** No valid >Rφ bound; w4 scalar cap M_b≤Rφ stands.

## w1 phi_bounds outputs audited
- φ7 grid+9 bounds on22 known crystals (3.15s). `b0=−lnC` analytic valid, margin=R2, fails negative-R2 n12 (min −.098152577 D149_minR2; D171 −.091654325; D149_id −.012314902). `1−C`, `lnC`, `(1−C)²` valid but all margins negative; α-half fails; `C²` invalid max violation1 at C=1; quadratic LS invalid violation .08182.
- **Piecewise chord2** (chords1/3,ln3–1/2,ln2–1,0) valid grid4001 and all22 known positive: min .222930568 at D171_minR2_negative; n9C1 .352176. **chord_fine16-knot** valid grid and all22 known positive: min .296452262 at n6_Rφ_min; n9C1 .426883; max1.016112 n21 product.
- Best tested scalar relaxation chord_fine; **validity numerical grid and finite-known only; NOT universal Rφ>0 proof**; any valid b≤φ obeys M≤Rφ. Margins below actual Rφ; no bound exceeds Rφ. w2 only script/log no output at wrap. Semi-audit; no finite-only Θ claim.
