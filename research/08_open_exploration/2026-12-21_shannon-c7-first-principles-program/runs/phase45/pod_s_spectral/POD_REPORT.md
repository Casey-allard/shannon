# Pod S — POD_REPORT (Phase 45)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-204` |
| Phase | 45 — shears/local moves around n12 witness/K9 bestgap; order optimization |
| Write scope | `runs/phase45/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-45 complete; NEW n12 R2 record .0132830642853; w5 semi-audit final pass:true,audit_complete:true |

## Headline verdict
**TWO MORE n12 R2 drops found (w2; cross-checked w4; independently verified lead and w5).**
1. Coordinate swap coords3↔4 of Phase44 witness → **R2=.019390791170133426**, D149, Rphi=.6470151951431364, RJ=−.020930932166674, Rfull unchanged −.065035952278428.
2. Then single-entry edit **[3,6]=5** on swapped K → **NEW RECORD R2=.013283064285307233, D=171, Rphi=.638258822403627, RJ=−.059821711058423155, Rfull=−.20070418698672698,Ea=4.128111492897207,target=2.4308904905821866,Cfull=.10750839906863438** (w5 clean recompute).
K12 rows: `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`. **rank4, hitting all2400 nonzero bad0** (w2,w5,lead); D171 enumerated (Z3.241831803464918). R2 .0132830642853 is far below Phase44 .0404289336 and semigroup 2a .04391086445 (69.7% below 2a); below n6 a .021955432225; **still ABOVE n9 b .006290758767 by .0069923055** and above n18 2b .012581517534; Rphi .6382588224 above known n12 best Rphi .573899143626; no R2/Rphi≤0; no drop below n9. Lead independent D171 prefix eval: EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.653111651,1,1,1,.924794925,1], R2 .0132830642853,Rphi.638258822395,RJ−.0598217110584.

## Local results
- w2: original K 66 swaps best R2 .01939079117 at swap3↔4,best Rphi .61338144744 at swap3↔6 (R2 .1084989001);288 single edits (99 hitting) no R2 improvement,best Rphi .62461940147. On swapped K 66 further swaps no R2 improve,best Rphi .6022507336945 at K in 02_K12_refine (R2 .08900749954,D149,RJ.03657465774,Rfull−.06503595228). 99 single-entry edits: best R2 [3,6,5] new record .013283064285307,D171; best Rphi edit not better. Witnesses/docs present.
- w4 independent: permutation best R2 .0193907911701241 (swap3↔4),Rphi.6470151951342253,D149; permutation best Rphi **.5970109562787651** at perm[0,1,2,5,6,4,7,9,10,11,3,8],R2 .164495308787 (still above Rphi target .573899143626). 54 last3 edits best R2 .162232814684,Rphi .624619401466;8 row3 line replacements no improvement; K9 single edits41/162 hitting all evaluated no improvement;120-step hillclimb R2 unchanged,Rphi .629585777993. Docs present incl addendum on w2 record.
- w1 order optimization complete/w5 audited: all66 single swaps2.12s best swap[3,4] → R2 .019390791170123656,Rphi.6470151951342253,RJ−.0209309321667; random120 perms best R2 .191692017,Rphi.613190414 none beat; greedy swap hillclimb identity+4 random starts,max8 sweeps141.41s no R2 beyond swap; best Rphi .597010956279 at order[0,1,2,5,6,4,3,7,8,9,10,11],R2 .164495308787,RJ.111944386256; all12 sign flips/global negation invariant0.0; no K/entry edits. Docs present.
- w3 structure: witness D149,Z3.2418318034649176,Ea3.843092805524692,target2.263053643645234,RJ−.0032347355237143,R2.0404289336148245,Rphi.661998980404622; K9gap D33,R2.125286163881,Rphi.483797849567; split product D99,R2 .206537374969,Rphi .636288512521,RJ .189458933,Rfull .210673533. **Block MI: rankK12=4,rank first9=3,rank last3=2 ⇒ I=ln7; witness entangled.** D99→149, Ea3.299→3.843,target1.9426→2.2631; Elog rises .15435 but target rises .32046,net R2 drops .16611; Rphi rises .02571 tradeoff. **All343 s: s[4,2,2] and −s[3,5,5] global min R2 .040428933615; next best .081180668174 (s[2,0,4],D147) nearly double; all26 single-coordinate neighbors of s422 R2≥.162232814684 ⇒ sharp isolated min.** Rphi min over343 at s[2,3,3] .609059909037,R2.200699885389,D151. 500 random coordinate perms: original R2 .040428934 best (random best .193010663), no lower R2; min random Rphi .609757435 at R2 .270222536. Docs present.
- w1 order search: script only/no output JSON at wrap; pending/unaudited; no claims. Fallback docs.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: independently recomputed new record witness D171/rank4/hitting2400/R2/Rphi/RJ/Cfull matching; other candidates semi-audited from outputs only; w1 order outputs audited. w1/w2/w3/w4 docs present. Open: new record only one edit beyond swap, not further refined; additional K9 bases/343 scans/K9 mutants untested;  no n15/n18/n21 follow-up; float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below n9 b=.006290758767; no finite-only Θ claim; corridor unchanged.

Files: PHASE45_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_order_opt/ (INCOMPLETE),
w2_more_shears/, w3_local_theory/, w4_local_search/, w5_phase45_audit/.
