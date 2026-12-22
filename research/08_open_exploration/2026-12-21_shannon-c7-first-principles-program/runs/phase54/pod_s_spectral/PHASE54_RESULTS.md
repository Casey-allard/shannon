# Pod S — PHASE 54 RESULTS (task-231, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase54/pod_s_spectral/`. **Status:** Phase-54 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** explore richer lower bounds on φ(C) from bases (−lnC,1−C,C²,lnC etc),
concave envelope/supporting tangents; test resulting entropy relaxations on
known crystals; seek larger margins/proof route.

# HEADLINE/VERDICT (negative on >Rphi; positive explicit relaxation):
# NO valid scalar bound b(C)≤φ(C) exceeding Rphi was found; any such b must
# satisfy M_b=ΣE[b(C_i)]−target ≤ Rphi=ΣE[φ(C_i)]−target on every crystal.
# Best explicit corrected 4-basis LP bound b* has common margin rho=
# .416840954663 < n9 C1 Rphi .429682791149 (and < φ margin .429682791);
# two-basis candidate G=.409867 also below Rphi. b* IS positive on all11 known
# crystals including negative-R2 n12 (D149 margin .607541), stronger than R2;
# but it does NOT beat φ/Rphi and is not a universal all-n certificate.
# Earlier inflated w3 margin .493/1.137 was INVALID (used (E C)^2 for E[C²]);
# corrected script recomputes E[C²] by trie. Lead's earlier .45707 similarly
# corrected (−ln E[C] vs E[−lnC]).

---

## 1. w4 independent scalar bounds/margins (complete; authoritative cap)
φ7(C) implemented independently/verified dense grid; table: φ(1/7)=1.945910149,
φ(1/3)=1.098612289,φ(.5)=.693147181,φ(.530629)=.662197545,φ(.576242)=.614838707,
φ(1)=0; derivatives e.g. φ'(1/3+)=−10.7339,φ'(.5)=−7.56119,φ'(.530629)=−1.0212.
Margins M_b=Σ mass·b(C_i)−target on actual C atom distributions:
| b(C) | valid? | worst margin | worst crystal |
|---|---|---:|---|
| −lnC | yes | **−.025739337** | n12 D171 negperm (R2 neg) |
| 1−C | yes | −.570052514 | n18 n9base² |
| C² | **no** minφ−b=−1 | — | — |
| lnC | yes | −8.509780535 | n21 additive |
| φ(C) | yes equality | **+.429682791** | n9 C1 |
| tangents | only node1/3 valid | −94.3425 | n21 additive |
−lnC margin=R2: n9C0 .006290759; negative at n12 (D149 R2−.012314902,D171 neg
order−.025739337). 1−C,C²,lnC,linear etc invalid/useless. Tangents overshoot
(a tangent of general nonconcave φ isn't valid globally); only at node1/3 valid
terrible negative margin. Chords/quadratic minorants not useful. **φ itself is
pointwise supremum of C-only scalar lower bounds on [1/3,1]; any pointwise-valid
b≤φ has M_b≤Mφ=Rphi on every crystal. Thus scalar bounds cap at Rphi (worst
known .429682791 at n9C1) and cannot alone establish all-n cn absent additional
support/prefix/type structure or independent uniform Rphi lower bound.**
w4 docs present.

## 2. w3 corrected optimal 4-basis LP relaxation (complete; retained result)
Basis b(C)=β0+β1 lnC+β2 C+β3 C² (span{1,−lnC,1−C,C²,lnC,C} dim4). Equivalent
original b=a0+a1(−lnC)+a2(1−C)+a3 C² with a0=β0+β2,a1=−β1,a2=−β2,a3=β3.
**Corrected coefficients β=[−.942052341731368,−.9785199086074096,
2.8857124840418833,−1.943660142410515]; original a0=1.9436601423105153,
a1=.9785199086074096,a2=−2.8857124840418833,a3=−1.943660142410515:**
**b*(C)=1.943660142+.978519909(−lnC)−2.885712484(1−C)−1.943660142C².**
LP (HiGHS,1601-pt grid) max ρ s.t. b≤φ on[1/3,1], margins≥ρ, **E[C²]
recomputed by trie** (E[C²]≠(EC)²; earlier draft misused (EC)² giving invalid
rho.493/1.137). **Corrected optimal common margin ρ=.41684095466321525 at n9C1
< Rphi .429682791149 and < φ margin.**
Margins M_b* all11 known: C0 .485269559; **C1 .416840955 (min/bottleneck)**;
D141id .551268757;D141perm .526229924;D171 .575981600;**D149 negative-R2
.607540820**;n15 .678715051;n18split .831200177;n18 n9phi² .833681909;n21
D141n9phi .943070879;n21n9phi²H3 .986167036. **All positive incl negative-R2
n12; b* stronger than R2 on all tested (D149 R2−.012315→+.607541, D171 .013283
→+.575982).** Full[1/7,1] fit β=[−.948662114,−.981935303,+2.896072326,
−1.947410204],ρ=.416840856, margins positive; max full-grid violation
3.4e−8. Excluding D149 identical ρ (C1 bottleneck). support≤2 fit ρ=.416840832.
Naive correct expectations: −lnC margins=R2 fail negative-R2 n12;1−C all neg
−.225 to−.511; lnC all neg−3.3 to−8.5; C²,C,1 invalid at C=1 (C²=C=1>φ=0).
**Limits:** numerical grid/float LP; b*≤φ verified numerically not formally
proved; margins finite11 crystals not universal; no valid >Rphi bound; no all-n
Rphi positivity proof; no finite-only Θ. w3 README/submission/02_lp_correct
present; first draft discarded.

## 3. Lead correction and inflated-value audit trail
Lead CORRECTION: earlier .45707 used −ln(E[C_i]) instead of E[−lnC_i]; correct
ΣE−lnC_i=R2+target=1.969911 for n9 C1. LP-optimal two-basis g (α≈−.803,
β≈2.494) gives G=.409867 BELOW Rphi .429682; two-basis candidate does NOT
improve. w3 initial inflated rho≈.493 (margins up to1.137) exceeded possible
Rphi .429682 and was invalid due (EC)² misuse; corrected output02_lp_correct
rho .416840955. Both inflated numbers must not be used. w5 flagged in
verify discrepancies.

## 4. w1 completed φ margins/chord bounds on22 known crystals; w2 partial
w1 `01_phi_margins.json`+README/submission/summary present. φ grid+9 bounds on
**22 known crystal configs in3.15s** (n6/n9 C0,C1,bestgap;D141 id/perm;D171/D149
identity/minRphi/minR2-negative orders;n15 split;n18/n21 products):
- b0 −lnC valid analytic margin=R2; **fails negative-R2 n12 min−.098152577 at
  D149_minR2;D171_minR2−.091654325;D149_id−.012314902**.
- 1−C,lnC,(1−C)² valid but all margins negative; αhalf=.5(−lnC)+.5(1−C) valid
  fails negative-R2/some n9 min−.305919; **C² invalid violation1 atC=1**;
  quad_fit least-squares invalid violation.081823.
- **chord2** chords (1/3,ln3)–(1/2,ln2)–(1,0): valid on4001 grid (gap
  −2.2e−16); **all22 margins positive,min .222930568 at D171_minR2_negative;
  n9C1 .352176**; e.g. D149_minR2 .224695.
- **chord_fine 16-knot chord lower interpolant:** valid grid gap−2.5e−16;
  **all22 margins positive,min .296452262 at n6_Rphi_min;n9C1 .426883;max
  1.016112 at n21 product.** Best tested scalar relaxation; as knots densify
  b→φ,M_b→Rphi. Positivity finite22 known only; chord validity numerically
  grid-checked not formally proved. w1 docs present.

w2 COMPLETED docs/outputs present: exact phi7(C) C in[1/m,1/(m-1)],m=2..7: d=sqrt((mC-1)/(m-1)),b=(1+d)/m,a=(1-(m-1)d)/m,phi(C)=-(m-1)b lnb-a lna; verified brute force1201 grid max abs err6.66e-16. phi'=-ln(b/a)/(2(b-a)); right limit -m/2 at C=1/m, -> -inf at1/(m-1)^-. Strictly concave on each open branch; upward derivative jump/convex kink at cusps => not globally concave,piecewise concave with upward cusps. TANGENT CORRECTION: smooth tangent of concave branch lies ABOVE phi (upper bound), NOT valid lower bound; w4 confirms overshoot. Valid lower: -lnC,1-C; C2 invalid; lnC not positive; cusp lower support lines through(1/m,lnm) slopes m2..7=-1.3863,-2.4325,-3.4516,-4.4629,-5.4671,-6.4716 valid; branch chords valid on branch. Cusp-max margins selected n9 .352194,D141 .465897,D171neg .222937,n15product .594290,n18n9phi2 .704389 positive but below actual Rphi .429683-.859366. Proof route: pointwise b<=phi loses joint EC structure; need joint/potential/multilevel constraints on(C1..Cn),not single scalar relaxation; no all-n proof. w5 semi-audit final
**pass:true,audit_complete:true** updated with w1 completed outputs: flagged
earlier inflated w3/lead values invalid; corrected w3 rho .416840955<.429682;
w4 scalar cap;w1 chord_fine positive22 known min.296452 but numerical/finite
only; small numerical LP violations~9e−8/3.4e−8; no valid >Rphi; semi-audit
caveat no full independent recompute. w1/w2/w3/w4 docs present.
**Open:** no valid scalar b≤φ beats Rphi (mathematically must M_b≤Rphi on each
crystal); best explicit relaxation .416840955<.429682; w1 chord_fine positive all22 known min.296452<.429682 but finite/numerical only; b* validity numerical only; need additional structure or
exact φ treatment for all-n; float64 only; no exact/interval cert; no all-n
proof; no finite-only Θ; corridor unchanged.

## 5. Files
`PHASE54_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_phi_bounds/` (partial docs
fallback), `w2_envelope_theory/` (partial docs fallback),
`w3_optimized_bounds/`, `w4_independent_margins/`, `w5_phase54_audit/`.
