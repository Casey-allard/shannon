# Pod S — Phase 54 BLOCKER/VERDICT (task-231, tree-6be26c8968d658d3)

**NO valid scalar bound b(C)≤φ(C) with margin >Rphi was found; mathematically
impossible for pointwise b≤φ since M_b=ΣE[b(C_i)]−target ≤ ΣE[φ(C_i)]−target
=Rphi on each crystal.** Best explicit corrected 4-basis relaxation b* margin
**ρ=.416840954663 < n9C1 Rphi .429682791149**; two-basis .409867 also below;
b* positive on all11 known incl negative-R2 n12 (D149 margin .607541) but not
>Rphi and not universal all-n. Earlier inflated w3 rho .493 (margins up to
1.137) INVALID due (EC)² used for E[C²]; lead earlier .45707 invalid from
−ln(E[C]) vs E[−lnC]; both must not be used.

w3 CORRECTED bound: β=[−.942052341731368,−.9785199086074096,2.8857124840418833,
−1.943660142410515] on b(C)=β0+β1lnC+β2C+β3C²; original a0=β0+β2=1.943660142,
a1=−β1=.978519909,a2=−β2=−2.885712484,a3=β3=−1.943660142: **b*(C)=
1.943660142+.978519909(−lnC)−2.885712484(1−C)−1.943660142C².** LP HiGHS
1601-pt grid, E[C²] recomputed by trie, max ρ s.t. b≤φ[1/3,1], margins≥ρ:
**ρ=.41684095466321525 at n9C1 (<Rphi .429682791149).** Correct margins all11:
C0 .485269559;C1 .416840955 (min);D141id .551268757;D141perm .526229924;D171
.575981600;**D149 negative-R2 .607540820**;n15 .678715051;n18split .831200177;
n18n9phi² .833681909;n21D141n9phi .943070879;n21n9phi²H3 .986167036; all ≤Rphi,
positive incl negative-R2; stronger than R2 on tested. Full[1/7,1] fit β=
[−.948662114,−.981935303,+2.896072326,−1.947410204],ρ=.416840856; max full-grid
violation3.4e−8; all_support3 violation~9.09e−8. Excluding negative-R2 identical
ρ (C1 bottleneck). Naive correct: −lnC margins=R2 fail negative-R2 n12;1−C all
neg −.225..−.511;lnC all neg−3.3..−8.5;C²,C,1 invalid at C=1. b* validity
numerical grid/float not formal; margins finite11 crystals not universal; no
all-n Rphi positivity proof; no finite-only Θ. w3 README/submission/
02_lp_correct present; initial draft discarded.

w4 independent φ table/margins: φ(1/7)=1.945910149,φ(1/3)=1.098612289,φ(.5)
=.693147181,φ(.530629)=.662197545,φ(.576242)=.614838707,φ(1)=0; φ'(1/3+)
−10.7339,φ'(.5)−7.56119. **Scalar bounds: −lnC worst margin −.025739337 (n12
D171 negperm R2 neg; D149 R2−.012314902);1−C worst−.570052514;C² INVALID
minφ−b=−1;lnC worst−8.509780535;φ equality margin=Rphi positive all known
worst+.429682791 at n9C1; tangents only node1/3 valid margin−94.3425, others
overshoot invalid.** φ pointwise supremum of C-only scalar lower bounds on
[1/3,1]; any valid b≤φ has M_b≤Rphi on every crystal → scalar relaxation caps
at Rphi; cannot prove all-n cn without support/prefix/type structure or
independent uniform Rphi bound. w4 docs present.

LEAD correction: .45707 used −ln(E[C_i]); correct ΣE−lnC_i=R2+target=1.969911
n9C1; LP two-basis g(α≈−.803,β≈2.494) gives G=.409867 below Rphi .429682; no
improvement. Inflated values audit trail flagged w5.

w1 COMPLETED φ grid+9 bounds on22 known crystals3.15s, docs present:
−lnC valid margin=R2 fails negative-R2 n12 min−.098152577 D149_minR2,D171
−.091654325,D149_id−.012314902;1−C,lnC,(1−C)² valid all negative;αhalf fails
min−.305919;C² invalid violation1 atC=1;quad invalid .081823. **chord2
(1/3,ln3)–(1/2,ln2)–(1,0) valid grid4001 gap−2.2e−16, all22 positive min
.222930568 D171_minR2,n9C1 .352176,D149_minR2 .224695. chord_fine 16-knot
valid gap−2.5e−16, all22 positive min .296452262 n6_Rphi_min,n9C1 .426883,max
1.016112 n21 product.** As knots densify b→φ,M_b→Rphi; positivity finite22
known/numerical only, not formal/universal. w2 COMPLETED docs/outputs present: exact phi7(C) C in[1/m,1/(m-1)],m=2..7: d=sqrt((mC-1)/(m-1)),b=(1+d)/m,a=(1-(m-1)d)/m,phi(C)=-(m-1)b lnb-a lna; verified brute force1201 grid max abs err6.66e-16. phi'=-ln(b/a)/(2(b-a)); right limit -m/2 at C=1/m, -> -inf at1/(m-1)^-. Strictly concave on each open branch; upward derivative jump/convex kink at cusps => not globally concave,piecewise concave with upward cusps. TANGENT CORRECTION: smooth tangent of concave branch lies ABOVE phi (upper bound), NOT valid lower bound; w4 confirms overshoot. Valid lower: -lnC,1-C; C2 invalid; lnC not positive; cusp lower support lines through(1/m,lnm) slopes m2..7=-1.3863,-2.4325,-3.4516,-4.4629,-5.4671,-6.4716 valid; branch chords valid on branch. Cusp-max margins selected n9 .352194,D141 .465897,D171neg .222937,n15product .594290,n18n9phi2 .704389 positive but below actual Rphi .429683-.859366. Proof route: pointwise b<=phi loses joint EC structure; need joint/potential/multilevel constraints on(C1..Cn),not single scalar relaxation; no all-n proof. w5 semi-audit final **pass:true,audit_complete:true** updated w1 completed
outputs: flagged inflated w3/lead invalid; corrected w3 .416840955<.429682;
w4 scalar cap;w1 chord_fine positive22 known but numerical/finite only;small
numerical LP violations;no valid>Rphi;semi-audit caveat values from outputs/
summaries no full independent recompute. w1/w2/w3/w4 docs present.

**Open:** no valid scalar bound beats Rphi; explicit corrected relaxation
.416840955<.429682 positive all11 known but not universal; b* numerical
validity only; need additional structure or exact φ for all-n; float64 only;
no exact/interval cert; no all-n proof; no finite-only Θ; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.
