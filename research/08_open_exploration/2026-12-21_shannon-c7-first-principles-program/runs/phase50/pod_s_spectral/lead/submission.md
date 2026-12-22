# Pod S lead submission — Phase 50 (task-219)

- Claimed task-219; same five workers under runs/phase50/pod_s_spectral/.
- **No genuine Rphi below n12 record .5692533082091198 and no Rphi≤0
  counterexample; no new record.** Best remains D141 Phase47 record
  .5692533082091198 (R2.341589235681,D141,Rfull−.047301849339).
- w4 exhaustive:343s×8 hitting L3 lines×8 n9 bases=21,952 n12 evals~75s;
  best Rphi .5821734541027817 at n9Rphibest,h3=(1,2,3),s[0,0,0],R2
  .287143139921; best R2 shear family .04967530089528038 (n9base,h3,s[1,6,6]);
  per-base best Rphi .582173–.629586; no beat/no Rphi≤0/no R2≤0; docs present.
- w1: screen2405/2400 unique n9 bases16.92s; best n9bestRphi .429682791149,
  next random .449338067295008; all343 on3 bases: n9bestRphi min Rphi
  .5821734541027817 s0,R2.3427026987401347,Rfull.03410676856809536,D123;
  random r84/r127 min .6018287302486593 s0,R2.33445721212686874; other2397
  bases not n12-sheared; docs fallback.
- w2: D141 valid288 edits(104 hitting)+66 swaps+greedy: no Rphi improvement;
  best R2 edit R2.3279016816290796 but Rphi.6472661966181676 worse,D125;
  eval diff1.25e−11 rounding noise not genuine; docs present.
- w3: D141 rank4,first9=4,last3=3⇒MI=3ln7=5.837730447 maximal; general
  non-block/non-shear/non-product; identity Rphi.573899143626,R2.348599872351,
  gap.225299271; perm .569253308209/.341589235681,gap.227664073; negative-h
  deterministic-tail levels offset; Rphi≥R2 strict; per symbol Rphi/n12
  .047437776 slightly below n9 .047742532;200 random perms best.593746; no
  structural lower bound/all-n; docs present.
- w5 semi-audit final pass:true,audit_complete:true updated w1/w4: baseline
  best; no genuine Rphi<.5692533082091198/no Rphi≤0/no Phase50 R2≤0;w2 rounding
  noise flagged; semi-audit only (values from outputs/summaries,no full
  independent recompute).
- Open: no genuine lower/no≤0; other2397 n9 bases not n12-sheared; D141 local
  edits/swaps no improvement; order not exhaustive; no structural lower bound
  relating n12 Rphi to n9; no all-n proof; float64 only; no exact/interval
  cert; no finite-only Θ claim; corridor unchanged.
