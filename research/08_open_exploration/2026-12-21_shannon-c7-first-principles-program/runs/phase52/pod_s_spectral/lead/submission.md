# Pod S lead submission — Phase 52 (task-225)

- Claimed task-225; same five workers under runs/phase52/pod_s_spectral/.
- **No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0
  counterexample; no new n18 record.** n18 best overall remains Phase47
  n9phi² .8593655822778619 (D1681,R2.5229029753030008); D141-based best
  D141⊕K6min .8661007125431222 (D1551,R2.5135440256307731).
- w3: n18 15+3 family K18(s)=[K15_i|φ_i]i1..5+[0¹⁵|L3],K15=D141⊕H3,
  s∈K15*=F7⁵ (16807). s0 split D141⊕H3⊕H3 D1269,Rphi.8742346341164224,R2
  .5040916578584711,Rfull.115200572838,additive D141+2H3. **Neighbor
  s=[0,0,0,0,2] D1551,Rphi.8661007125504803,R2.5135440256307309,RJ
  .41423424996314,Rfull.000869261739274485 = D141⊕K6min baseline within~7e−12
  rounding, NOT new record.** Other14 neighbors .896763–1.20318;15 random
  1.02335–1.285257;31 sampled none below .86610071255; docs present.
- w4 independent sampled1454/16807 structured/random shears (~121s; 1-sparse,
  s5 scans,3^5 grid,450 random): s0 same; **best Rphi s=[0,0,0,0,2] D1551,
  .8661007125504838,R2.51354402563073,RJ.41423424996312264,Rfull
  .000869261739274485 = baseline within rounding, NOT new record; below_prior
  false.** best R2 s=[2,2,0,0,0] D1287,.4598486049205146,Rphi.9243335343449184,
  Rfull.048114763230082236. below_n12 false,Rphi_le0 false. docs present.
- w2: D141→n15 all2401 shears independently23.9s; best Rphi split s0
  .7217439711493414,D423,R2.4228404467698206,Rfull.03394936174938046 (diff
  1.34e−11 rounding noise from canonical .7217439711627707); bestR2
  .37859739383186586 s[2,2,0,0],Rphi.771842871385. n18 K6star .897447886660,
  K6bestR2 .896675358382,two_lines .874234634102;40 random Φ twists per K6
  (120 evals) no Rphi improve; K6min baseline .866100712543,D1551 best
  D141-based; prior n9phi² .859365582278 better overall. docs present.
- w1 targeted39/16807 n18 shears (D15 preimage map3^15=14.35M,kernel423,precompute32.71s;33.97s): best Rphi .8661007125505029 at s=[0,0,0,0,5],D1551,R2.5135440256307668,RJ.4142342499632,Rfull.0008692617393,Ea5.5826729892022,target3.2874273635369,Cfull.0373173607381; matches D141⊕K6min within~1e−11 rounding, NOT new record. s[0,0,0,0,2] .8661007125505034;s0 D1269 .874234634116,R2.504091657858. Best targeted K18 rank6/hitting117648 bad0;best targeted R2 .5040916578584946 s0. README/submission/02_validate_best_n18.json present.
- w5 semi-audit final pass:true,audit_complete:true updated w2/w3/w4:
  rounding-equal neighbor not new record;w4 sampled1454/16807 not full;w1 targeted39 flagged; no Rphi<.569253/no≤0; semi-audit only no full independent recompute.
- Bounds/gain: Rphi≥R2; s0 gap.370142976;s5=2 gap.352556687; per-level Rphi
  n9.0477425,D141.0474378 lowest,n15.0481163,n18 products.0481167,s0.0485686;
  to beat D141 absolute from .8661 needs34.27% cut; no theorem impossible;no
  Rphi≤0 candidate/no structural lower bound/no all-n proof.
- Open: no Rphi below .5692533082091198/no Rphi≤0; no new n18 record; full
  16807 not exhausted (w4 1454,w3 31,w1 39); twists non-exhaustive; no new local
  orders; float64 only; no exact/interval cert; no all-n proof; no finite-only
  Θ claim; corridor unchanged.
