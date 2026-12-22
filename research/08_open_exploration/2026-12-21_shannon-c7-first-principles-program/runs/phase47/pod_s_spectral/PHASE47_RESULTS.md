# Pod S — PHASE 47 RESULTS (task-210, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase47/pod_s_spectral/`. **Status:** Phase-47 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** search R_phi over n12/n15/n18 hitting crystals, negative-R2-related
families, tensor products/orders; seek below n9 or counterexample; attempt
structural lower-bound/equality view.

**VERDICT: NO Rphi below n9 .429682791149 found and NO Rphi≤0 counterexample;
best n12 Rphi improved to .569253308209, best n18 Rphi improved to
.859365582278 (product), best n15 Rphi .726530195485 (product); n9 Rphi-min
.429682791149 remains best overall.** No Rphi≤0; R2≤Rphi always (w3 rigorous),
so Rphi≤0 would require R2≤0; negative-R2 n12/n15 witnesses all have positive
Rphi (.631–.842). Rphi positivity remains unrefuted numerically.

---

## 1. w1/w4 n12 Rphi optimization (best new n12 Rphi record)
- **w4/w1 D141 Phase29 Rphi seed (K rows in w4 outputs/01_Rphi_perms.json and
  w1 03_validate_Rphi_best.json; base D141,R2 .348599872351,Rphi .573899143626,
  R_J.272202479484,R_full−.047301849339):** permutation
  **[0,1,8,4,5,2,3,6,7,9,10,11]** gives **Rphi=.5692533082091198**,R2
  .3415892356811647,R_J.26834323051312214,R_full−.047301849339272284, rank4,
  hitting2400 bad0,D141,Z3.241831803464918. Improves old n12 best .573899143626
  by .004645835417; **still above n9 .429682791149 by .1395705**. w1 exact
  order DP independently gives same .5692533082091198; w4 tested1700 perms;
  w4 edits104 hitting best Rphi unchanged .569253308209.
- w4 n9 seed:3500 perms best Rphi **.4296827911491299** unchanged at identity;
  **below_n9 false,Rphi_le0 false; best_global n9**. Other seeds: D149 Rphi best
  .620013995135,R2 .203270037697; D171 Rphi best .592597002804,R2 .169548168221;
  tensor Rphimin² .593694808683,R2 .343909579899; tensor K*+Rphimin .609010513787;
  tensor K*² .624326218892.
- w1 exact order DP: D171 primary **global min Rphi .5871870592492545** over all12! at order [0,1,3,2,6,5,4,7,8,9,10,11],R2.096356606308,R_J.003528397311,Rfull−.2007041869867; global min R2−.091654324888 at swap6,11. D149 edit **global min Rphi .606524859952** at same-pattern order,R2.101048631501,Rfull−.096185111771; **global min R2−.098152577055** at order [0,1,2,3,10,6,4,5,7,8,9,11] (more negative than primary; Rphi there .643255619926 positive). D141 min Rphi .5692533082091198; global min R2 .081062779559. below_n9/below0 both false. Exact subset DP over4096 masks,total5.23s.

## 2. w1 tensor products/orders at n12
`02_tensor_products_dp.json`: n6_Rphimin_orbit1×itself D121 min Rphi
**.5936948086827165** at identity order,R2 .343909579899,RJ.291782038900,Rfull
.096342222157; n6Rphimin×K* D121 .609010513787; n6K*×K*/.624326218892;
n6Rmin² .624326218892; n6Rphimin×leadK D143 .624174623276; n9bestRphi×L3 D123
**.5821734541027812** at identity,R2 .342702698740,RJ.283880784226,Rfull
.034106768568; n9bestR2×L3 .616535854326; four_lines .609962651815; leadK²
.654654437868. Best tensor product .5821734541 > D141 new record .5692533082;
all products above n9 .42968279. below_n9 false; below_prev_n12_Rphi false.

## 3. w2 n15/n18 Rphi products/orders and negative n12→n15 shears
Validated n6 Rphimin D11,R2.171954789950,Rphi.296847404346; n9 bestRphi D41,
R2.261451487651,Rphi.429682791139; neg n12 D171,R2−.091654324888,Rphi.631184166766.
Products additive:
- **n15 n6min⊗n9phi: D451,R2 .4334062776010508,Rphi .7265301954854206**,R_J
  .348520592588,Rfull.001026668558,Ea4.671679416,target2.750977314; order105
  single swaps no Rphi improvement.
- **n18 n6min³: D1331,R2 .515864369849,Rphi .890542213039497**,R_J.43767305835,
  Rfull.144513333236.
- **n18 n9phi²: D1681,R2 .5229029753030008,Rphi .8593655822778619**,
  R_J.405259146275,Rfull−.094288885041; **new lower n18 Rphi than prior n9best²
  1.032863**; order153 swaps no Rphi improvement.
- n18 n12negative⊗n6min D1881,R2 .080300465061451,Rphi .928031571112292,
  R_J−.008329306684,Rfull−.152533075908.
All far above n9; no Rphi≤0.
**Negative n12→n15 shear scan all2401 s (9.5s):** K15 rows (K12neg_i|φ_i)i1..4
+(0_12|L); best Rphi **.7709314767377458** s[5,2,0,3],D609,R2 .129506658128,
R_J.007169092948,Rfull−.360725040164; **best R2 −.014817757157220779**
s[0,0,0,2],D523,Rphi .841804708941229,R_J−.08303055841055,Rfull−.207024893683;
baseline s0 R2−.010403. So **n15 also has negative-R2 witnesses from negative n12
factor, but Rphi positive .8418**; no Rphi≤0, no Rphi<.42968/.573899.
Witnesses `02_witnesses.json`: n15 product,n18 n9phi²,n15 neg12 bestRphi/bestR2;
rank5/hitting16806 or rank6/hitting117648 all0bad verified w2. README/submission present.

## 4. w3 structural lower-bound/equality view (complete)
φ7(C)=min H(p) over7-symbol distributions with collision C; support≤m when
C≥1/m; φ(1/m)=ln m,φ nonincreasing,φ(1)=0. Table e.g. C .4→φ.980132,−lnC
.916291,gap+.063841; .6→.589514 vs.510826,gap+.078689; .8→.352127 vs.223144,
gap+.128983; exact zeros at C=1/m. **Not piecewise linear/global concave**:
curved locally concave pieces with cusps at1/m (9 positive second-diff spikes/
1998 grid; otherwise 1990 negative). **Rigorous:** H(p)≥−ln C (Rényi
monotonicity) ⇒ φ(C)≥−ln C, equality iff uniform on support (C=1/m).
Also φ≥1−C. Therefore **Rphi=ΣEφ(C_i)−target ≥ΣE[−ln C_i]−target=R2;
R2≤Rphi always. If Rphi≤0 then R2≤Rphi≤0.** Negative R2 does NOT imply
negative Rphi. Equality Rphi=R2 iff every conditional distribution is uniform
on its support a.s. Empirical gaps Rphi−R2: n9 baseline .510141; D171 n12 .624976;
negative double n12 .670553. Support-class chords for s=2/3 are tied to
numerical local concavity (not rigorously proved); no uniform mass bound.
Tensor additivity of Rphi/gap; products don't lower per-symbol average;
non-product shears/orders can lower Rphi (n9 bestgap .483798<baseline .516432;
n12 new Rphi .569253<2×n6min .593695), but no tested point below n9 or≤0.
Weak bound Rphi≥n−ΣEC_i−target negative at n9; no Rphi≥cn proved. Rphi=0
would require all C_i=1 deterministic & target0/Ea=0, not achieved in P_n;
no P_n Rphi=0 example and no proof impossible. No all-n proof. Docs present.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: audited w1 exact order DP/tensor findings and w2 records; flagged w1 order string [0,1,8,4,5,2,3,6,7,9,10,11] differs from w4 [0,1,8,4,5,3,6,7,2,9,10,11] but same Rphi/R2 values; raw DP `value` fields are pre-target totals, post-target R2/Rphi/RJ physical; no Rphi below n9/no Rphi≤0; w1/w2/w3/w4 docs present. Semi-audit only (no full independent DP/D-trie recompute). **Open:** no Rphi
below n9 .429682791149; best values n9 .429682791149,n12 .569253308209,n15
.726530195485,n18 .859365582278; no Rphi≤0; new n12 Rphi record only order-
optimized from D141 seed; no new non-product Rphi scan exhaustive beyond
families; w2 negative n12→n15 shears give negative R2 at n15 but Rphi positive;
no universal Rphi lower bound/all-n proof; float64 only; no exact/interval cert;
no finite-only Θ claim; corridor unchanged.

## 6. Files
`PHASE47_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n12_Rphi/`,
`w2_n15_n18_Rphi/`, `w3_Rphi_bounds/`, `w4_Rphi_search/`, `w5_phase47_audit/`.
