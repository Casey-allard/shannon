# Pod S — PHASE 50 RESULTS (task-219, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase50/pod_s_spectral/`. **Status:** Phase-50 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** broad n12 R_phi scan over n9 bases/all343 shears + edits/orders/local
moves; seek lower/counterexample.

**VERDICT: NO genuine Rphi below n12 record .5692533082091198 and NO Rphi≤0
counterexample. NO NEW RECORD. Best remains D141 Phase47 Rphi record
.5692533082091198 (R2 .341589235681,D141,Rfull−.047301849339) from prior phase;
Phase50 shears/edits/orders/local searches did not improve it.** w2 eval
.5692533081966 differs by1.25e−11 rounding noise, not genuine. No R2≤0 in
Phase50 (R2≤0 already known n12/n15 Phase46/47; their Rphi positive).

---

## 1. w1 broad n9 base screening + multi-base all343 shears
`01_screen_bases.json`: **screened2405/unique_bases2400 n9 hitting bases16.92s**;
best n9bestRphi Rphi .429682791149,R2.261451487651,RJ.202629573137,D9=41;
next random_phi bases r84/r127/r189/r214 Rphi **.449338067295008**,R2
.2532060010382162,RJ.227142230539,D9=33. `02_scan_shears_many.json`: all343
s∈F7³ on3 bases (other2397 bases not n12-sheared):
- **n9bestRphi D9=41: min Rphi .5821734541027817** s[0,0,0],R2
  .3427026987401347,RJ.283880784226318,Rfull.03410676856809536,Ea
  3.665535821364907,target2.1584969752817176,Cfull.11162572511117327,D123;
  minR2 .27832965803957244 s[1,4,5] (Rphi.66832075708587); minRJ
  .19962535198083486 s[1,4,5]; D12 range119–169.
- random r84/r127 D9=33: min Rphi .6018287302486593 s[0,0,0],R2
  .33445721212686874,RJ.30839344162736926,Rfull.21067353325585336,Ea
  3.2988874838282793,target1.9425914798417112,Cfull.11610445567617998.
No lower than .569253/no Rphi≤0. w1 docs fallback (outputs present).

## 2. w4 independent exhaustive shear matrix (21,952 n12 evals ~75s)
**All343 s∈F7³ ×8 hitting L3 lines ×8 n9 bases =21,952 n12 evaluations.**
- **Best Rphi .5821734541027817** — base n9Rphibest,line h3=(1,2,3),s[0,0,0],
  R2 .287143139921. **Does NOT beat Phase47 record .5692533082091198**; above
  n9 .429682791149.
- Best R2 in shear family .04967530089528038 (n9base,line h3,s[1,6,6]); still
  above Phase46 negative-R2 witnesses (.013283/−.091654 etc).
- Per-base best Rphi (all h3 line): n9Rphibest .582173454103; n9base
  .616756646360; n6bestR2+line .624269454536; n6orbit5+line .624269454536;
  n6star+line .625041982814; n6lead+line .625667454901; n6Rphimin+line
  .593694808683; shear(1,2)+line .629585777993.
- No Rphi<.569253308209/no Rphi≤0/no R2≤0. w4 docs present.

## 3. w2 local moves around D141 Rphi record
D141 ordered Kperm rows in README/submission/01_D141_local; perm
[0,1,8,4,5,3,6,7,2,9,10,11]; D141,rank4,hitting2400 bad0; validated
**Rphi .5692533082091198,R2 .3415892356811643,RJ .26834323051312214,Rfull
−.047301849339272284,Ea3.812281431596304,target2.2449099777066657,Cfull
.11106850250167995**; w2 evald .5692533081966134 differs1.25e−11 rounding noise
(not improvement).
- Sign flip col0 invariant diff0.0. **288 single-entry edits** checked rank4,
  **104 hitting** all2400/0bad evaluated: best Rphi stayed baseline
  .5692533081966134; best R2 edit gave R2.3279016816290796 but Rphi
  .6472661966181676 (worse),D125,rank4/hitting. Greedy multi-edit no single
  edit improved Rphi,trace empty. **66 coordinate single swaps after greedy:**
  best Rphi unchanged, identity optimal. Row/GL4 ops leave K unchanged; sign
  flips metric invariant. No Rphi<target/no Rphi≤0. Docs present.
- Coverage gap: D141 underlying n9 base all343 shears/local mutations not run
  by w2; no new SLSQP on D149/D171 here.

## 4. w3 D141 structure/theory (complete)
Direct D12 enumeration: **D141,Z3.241831803464918**, weight hist {0:1,3:4,4:2,
5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}; Ea3.8122814315963,target
2.2449099777067,Cfull.11106850250168,Rfull−.04730184933927. **Ranks: rankK4,
rank first9=4 (=k injective), rank last3=3 (full); MI(9|3)=(4+3−4)ln7=3ln7
=5.837730447 maximal.** **D141 is not 9+3 shear extension (those first9 rank3/
line kernel,MI ln7/2ln7) and not a product (MI0): general non-block rank4 graph
over4D first9 into all last3, no obvious base/shear/L decomposition; high
entanglement correlates with lower Rphi.** Identity order: R2.348599872351,
Rphi.573899143626,RJ.272202479484,Rfull−.047301849339; EC [.533201219,
.559679249,.595989478,1,.563522366,.870575466,.924794925,1,1,1,1,1]; Elog
2.593509423,Ephi2.818809121,gap.225299271. Perm order: R2.341589235681,
Rphi.569253308209,RJ.268343230513,Rfull−.047301849339; EC [.533201219,
.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1]; Elog
2.586499213,Ephi2.814163286,gap.227664073. Per-level h=Ephi_i−Epnz_i·L identity:
[.481944520,.467678798,.446547287,−.150012349,.473909191,−.001560461,
−.093012914,−.228943355,−.227378138,−.259375307,−.185885778,−.150012349],
sum=Rphi; deterministic forced-nonzero tail levels4,8–12 negative h offset by
positive first3/5. Rphi/n12=.047437776 slightly below n9 .047742532 per symbol.
**Rigorous Rphi≥R2; strict positive gap; equality iff conditional uniform on
support a.s.** Rphi≤0 needs avg h≤0; negative-h tail exists but positive levels
dominate; abstract deterministic cycles unweighted/unrealizable (Phase49). No
structural lower bound relating n12 Rphi to n9 proved; no all-n proof.
**200 random permutations best Rphi .593746>.569253,minR2 .255109 at Rphi.679;
record order strongly optimized relative to random sample, not exhaustive12!.**
w3 docs present.

## 5. Audit/status/open
w5 semi-audit **pass:true,audit_complete:true** after w2/w3; w1/w4 outputs
arrived later, w5 asked final update; w5 earlier conclusion no Rphi≤0/no genuine
below .569253; w2 rounding noise flagged; semi-audit only (no full independent
recompute); w4/w1 results from outputs. w2/w3/w4 docs present; w1 fallback.
**Open:** no genuine Rphi below .5692533082091198/no Rphi≤0; w4 21,952 evals
best .5821734541027817; w1 all343 on only3 bases, other2397 bases n12-shears
untested; w2 local edits/swaps no improvement; D141 general non-block/non-shear/
non-product MI3ln7; order optimization by sample not exhaustive; no structural
lower bound/no all-n proof; float64 only; no exact/interval cert; no finite-only
Θ claim; corridor unchanged.

## 6. Files
`PHASE50_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_multi_base_shears/`,
`w2_local_Rphi/`, `w3_Rphi_structure/`, `w4_independent_Rphi/`,
`w5_phase50_audit/`.
