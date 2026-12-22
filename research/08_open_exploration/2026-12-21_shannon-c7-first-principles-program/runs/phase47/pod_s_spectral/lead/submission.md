# Pod S lead submission — Phase 47 (task-210)

- Claimed task-210; same five workers under runs/phase47/pod_s_spectral/.
- **NO Rphi below n9 .429682791149 found; NO Rphi≤0 counterexample.**
  Best Rphi: n9 .429682791149 unchanged; **n12 new record .5692533082091198**
  (old .573899143626; still .13957 above n9); n15 product .7265301954854206;
  n18 product n9phi² .8593655822778619 (new lower n18 Rphi vs1.032863).
- w1 exact all12! DP: D141 seed global min Rphi .5692533082091198,R2
  .3415892356811647,RJ.26834323051312214,Rfull−.047301849339272284,D141,Z
  3.241831803464918; order w1[0,1,8,4,5,2,3,6,7,9,10,11], w4[0,1,8,4,5,3,6,
  7,2,9,10,11], same values flagged w5. D171 min Rphi .5871870592492545
  (order[0,1,3,2,6,5,4,7,8,9,10,11],R2.096356606308); global min R2
  −.091654324888 at swap6,11. D149 min Rphi .606524859952; global min R2
  −.098152577055 at order[0,1,2,3,10,6,4,5,7,8,9,11],Rphi.643255619926 positive.
  below_n9/below0 false.
- w1 exact tensors: n6Rphimin² D121 .593694808683,R2.343909579899;
  n9bestRphi×L3 D123 .582173454103,R2.342702698740; others .609–.655; all
  above .569253/n9.
- w4: n9 seed3500 perms best .429682791149 unchanged; D149 Rphi best
  .620013995135;D171 .592597002804; 104 hitting edits on new n12 best no
  improvement; global best n9; below_n9/Rphi_le0 false.
- w2: n15 n6min⊗n9phi D451,Rphi .7265301954854206,R2.433406277601,RJ
  .348520592588,Rfull.001026668558; order105 no improve. n18 n9phi² D1681,
  Rphi .8593655822778619,R2.5229029753030008,RJ.405259146275,Rfull
  −.094288885041 (new lower n18 Rphi); n6min³ D1331 .890542213039,R2
  .515864369849; neg12×n6min D1881 .928031571112,R2.080300465061; order153
  no improve. All2401 neg n12→n15 shears: best Rphi .770931476738 s[5,2,0,3],
  D609,R2.129506658128; best R2−.014817757157 s[0,0,0,2],D523,Rphi.841804709:
  n15 negative R2 but Rphi positive. No Rphi≤0/drop.
- w3: φ(C)≥−lnC (Rényi)⇒Rphi≥R2 always; Rphi≤0⇒R2≤0; equality iff uniform
  support conditionals; φ not piecewise linear/global concave; tensor additive;
  products don't lower per-symbol average; shears/orders can lower Rphi
  (n12 .569253<2×n6min .593695) but none below n9/≤0; no universal Rphi≥cn;
  Rphi=0 would need deterministic & target0 not achieved; no all-n proof.
- w5 semi-audit final pass:true,audit_complete:true; audited w1 exact DP/tensor
  and w2 records; flagged w1/w4 order-string difference same values; raw DP
  `value` pre-target, physical post-target; semi-audit only.
- Open: no Rphi below n9/no Rphi≤0; new n12 Rphi only order-optimized D141;
  negative-R2 families Rphi .631–.842 positive; no exhaustive non-product Rphi
  scan; no universal Rphi lower bound/all-n proof; float64 only; no exact/
  interval cert; no finite-only Θ claim; corridor unchanged.
