# Pod S — PHASE 45 RESULTS (task-204, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase45/pod_s_spectral/`. **Status:** Phase-45 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** explore shears/local moves around n12 non-product witness and K9
bestgap, permutation/local order optimization; evaluate R2/Rphi; seek drops/
counterexample.

**HEADLINE: TWO MORE n12 R2 DROPS FOUND (w2, cross-checked w4; lead and w5
independently verified final new record).**
1. **Permutation swap coordinates3↔4** of Phase44 witness: R2
   **.019390791170133426** (w2; w4 .0193907911701241), D149,Rphi
   .6470151951431364 (w4 .647015195134),RJ−.020930932166674,Rfull unchanged
   −.065035952278428. Beats Phase44 .040428933615 and n6 R2-min .021955432225;
   still above n9 b=.006290758767 and n18 2b=.012581517534? .01939>2b too.
2. **Then single-entry edit [3,6]=5 on swapped K** (row3 col6 0→5) gives NEW
   RECORD **R2=.013283064285307233**, D=**171**, **Rphi=.638258822403627**,
   RJ=**−.059821711058423155**, Rfull=**−.20070418698672698**, Ea
   4.128111492897207,target2.430890490582187,Cfull=.10750839906863438 (w5 clean recompute).
   Full K12 rows:
   `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.
   **rank4; hitting all2400 nonzero bad0 (w2,w4? lead independently checked
   rank4/all2400 bad0; w5 independently replicated D171/stats).** D171
   (enumerated); R2 .0132830642853 is far below Phase44 .0404289336 and
   semigroup 2a .04391086445 (69.7% below 2a), below n6 a .021955432225 and
   n18 2b? .013283>.012581517534; **still ABOVE n9 R2 b=.006290758767 by
   .0069923055**; not R2≤0/Rphi≤0. Rphi .6382588224 NOT below known n12 Rphi
   best .573899143626; RJ/Rfull negative allowed. Lead independently recomputed
   from D171: EC=[.610108659,.736183350,.556482509,.877068779,.858232831,
   .821753513,.653111651,1,1,1,.924794925,1]; R2 .0132830642853,Rphi
   .638258822395,RJ−.0598217110584. w5 independently confirmed.
Best Rphi local: w4 permutation [0,1,2,5,6,4,7,9,10,11,3,8] gives Rphi
**.5970109562787651**, R2 .164495308787,D149; w2 swap3↔6 Rphi .613381447440
(R2.108498900); refined w2 best Rphi .6022507336945 at K in 02_K12_refine.json
(R2 .08900749954,D149). None below n12 known best Rphi .573899143626; no
Rphi≤0. All float64; no exact/interval cert; no all-n proof.

---

## 1. w2 local/permutation search around witness (complete)
Start Phase44 K12 witness D149,R2 .04042893361483424,Rphi.6619989804111488.
- **Permutation swaps66 evals0.62s:** best R2 **.019390791170133426** at perm
  [0,1,2,4,3,5,6,7,8,9,10,11] (swap coords3↔4),Rphi.6470151951431364,RJ
  −.020930932166674,Rfull−.065035952278428,Ea3.84309280552469,D149; best Rphi
  **.6133814474399677** at swap3↔6,R2.10849890012093422.
- **Single-entry edits original K:** 288 rank4,99 hitting evaluated; best R2
  unchanged .04042893361483424; best Rphi .6246194014680615 at K row2 col9
  3→1 (R2.249291730617478).
- **Refinement on swapped K:** 66 further swaps no R2 improvement; best Rphi
  improved to **.6022507336944805** at K
  [[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],R2=.08900749954251053,
  D149,RJ.03657465773578,Rfull−.06503595227843. 99 single-entry edits on swapped
  K: **best R2 edit [3,6,5]** → K12 as headline, D171, rank4, hitting true
  all2400/0bad, R2 .013283064285307233,Rphi.638258822403627,RJ
  −.059821711058423155,Rfull−.20070418698672698. Best edit Rphi .6287865 not
  better. Witness `03_final_witnesses.json`; `04_summary.json`,README/submission present.
- Coverage gaps: additional K9 hitting bases/other343-s scans/mutants NOT
  completed; focused local moves around bestgap witness; no mixtures.

## 2. w4 independent local search (complete; docs addendum)
Same evaluator validated Phase44 baseline D149,R2 .04042893361482491,Rphi
.6619989804046233,RJ−.003234735523713894,Rfull−.06503595227842762,E3.84309280552469,
target2.263053643645233,Cfull.11102302226680162; hits all2400/rank4.
- **Permutation best R2 .0193907911701241** at [0,1,2,4,3,5,6,7,8,9,10,11]
  (swap3↔4),D149,hitting true,Rphi.6470151951342253,RJ−.02093093216670061.
- **Permutation best Rphi .5970109562787651** at [0,1,2,5,6,4,7,9,10,11,3,8],
  R2.16449530878734953,hitting true,still above target .573899143626.
- Edits:54 last3-block single edits best R2 .162232814684,Rphi.624619401466;
  8 row3 hitting-line replacements no improvement; K9 single-entry edits41/162
  preserve hitting342 all evaluated no improvement;120-step mixed hillclimb
  R2 unchanged,Rphi best .629585777993. No R2 below w2 combined move; no≤0.
w4 README/submission addendum acknowledges w2 .013283 record.

## 3. w3 witness structure/theory (docs present)
`01_witness_structure.json`: Phase44 witness D149,Z3.241831803464918,
Cfull.111023022266802,Ea3.843092805524692,target2.263053643645234,RJ
−.0032347355237143,R2.0404289336148245,Rphi.661998980404622,Rfull
−.065035952278429; EC/Elog/Ephi per level saved. K9gap baseline D33,
R2.125286163881,Rphi.483797849567. **Block structure:** rankK12=4,
rank first9=3,rank last3=2 ⇒ MI(first9;last3)=(3+2−4)ln7=ln7; entangled.
Split product D99,R2 sum .2065373749692,Rphi sum .6362885125206; witness D149
entanglement lowers R2 to .0404289336. All343 s scanned again18.7s,min R2
s[4,2,2] .0404289336148 (next s[3,5,5] .0404289336148). 500 random order perms
min R2 .193010662655,min Rphi ~.597? (JSON; did not hit swap3↔4 improvement).
Docs present.

## 4. w1 order optimization (complete; w5 audited)
Baseline D149 R2 .04042893361482491,Rphi.6619989804046229,RJ−.0032347355237143.
**All66 single swaps2.12s: best swap[3,4] → R2 .019390791170123656,Rphi
.6470151951342253,RJ−.0209309321667,Rfull invariant−.065035952278**; matches
w2 first drop. Random120 perms best R2 .191692017,best Rphi .613190414,none
beat swap. Greedy swap hillclimb identity+4 random starts,max8 sweeps,141.41s:
best R2/RJ .019390791170 at order[0,1,2,4,3,5,6,7,8,9,10,11]; no further R2
improvement; **best Rphi .597010956279 at order[0,1,2,5,6,4,3,7,8,9,10,11]
(R2 .164495308787,RJ .111944386256)**, still above known n12 best Rphi
.573899143626. All12 single coordinate sign flips+global negation invariant
maxdiff0.0. w1 did not run local K/entry edits; w2 edit[3,6]=5 remains lowest
audited R2. w1 README/submission/summary/01_order_opt.json present; w5 audited.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true** (independently recomputed new record n12 witness: rank4,hitting2400 bad0,D171,stats match; w1 order-opt outputs audited; other candidates semi-audited from outputs only).
**New record R2 .0132830642853 remains ABOVE n9 .006290758767 (not below n9);
below Phase44 .0404289336 and semigroup2a .0439108645; Rphi .6382588224 above
known n12 best Rphi .573899143626; no R2/Rphi≤0.** w1/w2/w3/w4 docs present. Open: no further search beyond local swap/edit; additional K9 bases/343 scans/mutants untested; no local refinement
of .013283 record beyond one edit (further edits/swaps might lower); no n15/
n18/n21 follow-up; float64 only; no exact/interval cert; no all-n proof; no
R2/Rphi≤0; no drop below n9 b; no finite-only Θ claim; corridor unchanged.

## 6. Files
`PHASE45_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_order_opt/` (INCOMPLETE),
`w2_more_shears/`, `w3_local_theory/`, `w4_local_search/`, `w5_phase45_audit/`.
