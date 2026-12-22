# Pod S lead submission — Phase 54 (task-231)

- Claimed task-231; same five workers under runs/phase54/pod_s_spectral/.
- **No valid scalar bound b(C)≤φ(C) with margin >Rphi found; impossible for
  pointwise b≤φ since M_b=ΣE[b(C_i)]−target≤ΣEφ(C_i)−target=Rphi on same
  crystal.**
- Lead correction: earlier .45707 used −ln(E[C_i]); correct ΣE−lnC_i=
  R2+target=1.969911 n9C1; two-basis LP G=.409867 below Rphi .429682; no
  improvement.
- w3 corrected 4-basis LP: b*(C)=1.943660142+.978519909(−lnC)−2.885712484(1−C)
  −1.943660142C²; β=[−.942052341731,−.978519908607,2.885712484042,
  −1.943660142411]; E[C²] recomputed by trie. **rho=.416840954663 at n9C1 <
  Rphi .429682791149.** Margins all11 positive: C0 .485269559;C1 .416840955;
  D141id .551268757;D141perm .526229924;D171 .575981600;D149 negative-R2
  .607540820;n15 .678715051;n18split .831200177;n18n9phi² .833681909;n21
  D141n9phi .943070879;n21n9phi²H3 .986167036. Full7 fit rho .416840856,max
  violation~3.4e−8/all_support3~9.09e−8. Initial inflated .493/1.137 invalid
  due (EC)² misuse; discarded/corrected.
- w4 independent φ table/scalar bounds: −lnC worst margin−.025739337 (n12
  D171 negperm R2 neg; D149 R2−.012314902);1−C worst−.570052514;C² invalid
  (minφ−b=−1);lnC worst−8.509780535;φ margin=Rphi positive all known worst
  +.429682791 at n9C1; tangents only node1/3 valid margin−94.3425, others
  overshoot invalid. φ pointwise supremum of C-only scalar lower bounds on
  [1/3,1]; any valid b≤φ has M_b≤Rphi; scalar route caps at Rphi; cannot prove
  all-n cn without support/prefix/type structure or independent uniform bound.
- w1 completed φ grid+9 bounds on22 known crystals3.15s: −lnC fails negative-R2 n12 min−.098152577;1−C,lnC,(1−C)² all negative;C² invalid;αhalf fails; **chord2 all22 positive min.222930568 D171_minR2,n9C1.352176;chord_fine16-knot all22 positive min.296452262 n6_Rphi,n9C1.426883,max1.016112 n21 product**, finite/numerical only; docs present. w2 partial run.log/script Ephi/Erenyi/linear/cusp margins
  (n15 margin_renyi .433406277601,margin_lin−.340752664073,cusp-only
  .590303527268≤Rphi .710536895050);docs fallback/no complete JSON.
- w5 semi-audit final pass:true,audit_complete:true: flagged inflated w3/lead
  values invalid; corrected w3 .416840955<.429682; w4 scalar cap; small
  numerical LP violations; no valid >Rphi; semi-audit only no full independent
  recompute.
- Open: no valid scalar bound beats Rphi; best explicit corrected relaxation
  .416840955<.429682 positive all11 known but not universal; b* validity
  numerical only; need additional structure or exact φ for all-n; float64
  only; no exact/interval cert; no all-n proof; no finite-only Θ claim;
  corridor unchanged.
