# Pod S — Phase 45 BLOCKER/HEADLINE (task-204, tree-6be26c8968d658d3)

**HEADLINE: TWO MORE n12 R2 DROPS; NEW RECORD R2=.013283064285307233, D171,
Rphi=.638258822403627, RJ=−.059821711058423155, Rfull=−.20070418698672698,
rank4/hitting all2400 nonzero bad0; independently verified lead+w5.**
Derivation from Phase44 witness: coordinate swap coords3↔4 → R2
.019390791170133426,Rphi.6470151951431364,RJ−.020930932166674,D149; then
single-entry edit [3,6]=5 on swapped K → K12 rows
`[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.
Lead independent D171 enumeration/prefix eval: Ea4.128111492897207,target
2.4308904905821866, R2 .0132830642853,Rphi.638258822395,RJ−.0598217110584,
EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,
.653111651,1,1,1,.924794925,1]. **R2 .013283 is below Phase44 .0404289336 and
semigroup2a .0439108645 (69.7% below 2a), below n6 a .021955432225; STILL
ABOVE n9 b .006290758767 (by .0069923055) and above n18 2b .012581517534;
Rphi .6382588224 above known n12 best Rphi .573899143626; no R2/Rphi≤0; no
drop below n9.**

Other local results: w4 permutation swap3↔4 best R2 .0193907911701241,Rphi
.6470151951342253,D149; w4 best Rphi .5970109562787651 via perm
[0,1,2,5,6,4,7,9,10,11,3,8],R2 .164495308787, still above .573899143626.
w2 swapped-K best Rphi .6022507336945 at K in 02_K12_refine.json,R2
.08900749954,D149; original K single-entry edits no R2 improvement; w4 local
edits (last3 54,line replacements8,K9 single41,hill120) no improvement.
w3: Phase44 witness rank first9=3,last3=2,dimK4 ⇒ MI(first9;last3)=ln7;
split product D99,R2 sum .206537375,Rphi sum .636288513; witness D149
entanglement lowers R2; all343 s min at[4,2,2];500 random perms min R2
.193010663 (didn't hit swap3↔4).
w5 semi-audit final **pass:true,audit_complete:true**: independently recomputed
new record witness D171/rank4/hitting2400/R2/Rphi/RJ; other candidates
semi-audited from outputs only; w1 pending/no outputs.
w1 order search complete/w5 audited (all66 swaps best swap3↔4 R2 .0193907911701; random120 none beat; greedy swaps no R2 improve; best Rphi .597010956279 at R2 .164495308787; sign flips invariant); w1/w2/w3/w4 docs present. Open: new record only one edit beyond swap; no further refinement;
additional K9 bases/343 scans/mutants untested; w1 pending; no n15/n18/n21
follow-up; float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0;
no drop below n9 b; no finite-only Θ; corridor unchanged3.2588407547461085≤
Θ(C7)≤3.3176672073940954.
