# Pod S — Phase 53 BLOCKER/VERDICT (task-228, tree-6be26c8968d658d3)

**NO Rphi below n12 D141 record .5692533082091198 and NO Rphi≤0 counterexample.
NO n21 point below n18 best .8593655822778619 found. Best n21 candidate additive
product D141⊕n9bestRphi Rphi .9989360993582488,D5781,R2 .6030407233324804,
Rfull −.094446291859558,per-symbol .047568385684 (lower per-symbol than
n18best .047742532 but higher absolute). Sampled n21 shears from D141-based
n18 bases w2 (97/66 evals) did not improve s0 additive; w4 only s0 baselines
completed,zero nonzero shears; w1 no output at wrap. Full117649 n21 shears open.**

w3 STRUCTURE: n21 18+3 K21=[K18_i|φ_i]i1..6+[0¹⁸|L3],L3(1,2,3),
D3∩L⊥={0,±v},v(1,1,6),u³; effective s=v·φ∈K18*=F7⁶,117649 shears. D21(s)=
{(d18,0):d18∈D18}∪{(d18,+v):f=−s}∪{(d18,−v):f=s},f=d18·K18 rows∈F7⁶. s0
product K18⊗H3 MI0; nonzero s first18 rank6,last3 rank2,k7⇒MI(18|3)=ln7.
**Additive n21: D141⊕n9bestRphi .9989360993582488,R2.6030407233324804,Rfull
−.094446291859558,D5781,per-symbol.047568385684; n18best⊕H3 1.0118562452315119,
R2.604154186391654,Rfull−.013037673952462817,D5043,per-symbol.048183630725;
D141⊕K6min⊕H3 1.0185913754967721,R2.5947952367196532,Rfull.08212047282792719,
D4653,per-symbol.048504351214; n18split⊕H3 1.0267252970700724,R2
.5853428689466532,Rfull.19645178392668639,D3807,per-symbol.048891680813.**
Group factorization K18=n9bestRphi²: D9all groups343,counts39–64,f0=41;
count(sA,sB)=product;D18base1681;D21=1681+2countA countB,min4723,max9873,s0
5043. K18=D141⊗K6min: D18base1551=141·11,s0 D4653,generic larger. Per-symbol
Rphi n9bestRphi .047742532,D141 .047437776,n18best .047742532,n18D141
.048116706,n18split .048568591. **Gains to beat n18 overall .859365582278:**
from D141⊕n9bestRphi .998936099 need .139570517081(13.97%) (per-symbol
<.04092217 vs .04756839); from n18best⊕H3 .152490662954(15.07%); from
D141+K6min⊕H3 .159225793219(15.63%). Beat D141 absolute .569253308209: from
best additive need .429682791149(43.01%); from n18best⊕H3 .442602937(43.74%);
per-level<.027107 vs .04757. Observed n18 shear gain s5=2 only .008134(0.93%);
14–15%/43% drops far larger; no theorem impossible. w3 docs present.

w2 n21 SAMPLED D141 FAMILY: **D141⊕K6min⊕H3 s0 D4653,Rphi1.0185913755017753,
R2.5947952367195848,RJ.4954854610518762,Rfull.08212047282792811,Ea
6.346920952313383,target3.7374644105426595,Cfull.021936905378639963; additive
.866100712543+.152490662954 within~5e−15. 97 evals(12.8s:37 sparse support≤1+
60 random s+hill single-coordinate checks): no shear lowered Rphi; best s0.**
D141⊕K6star⊕H3 s0 D4653,Rphi1.049938549618259,R2.4535875547449728,RJ
.3291963216421192,Rfull.08212047282792811;66 evals best Rphi s0 unchanged.
D141⊕K6bestR2⊕H3 s0 D4653,Rphi1.049166021341,R2.444795878995,RJ.338025526258,
Rfull.08212047282792811;66 evals best s0. D141⊕two_lines baseline D3807,Rphi
1.026725297061,R2.585342868947; samples still running at wrap; n9phi² not
started before wrap. Witness02 full7×21 rows primary s0=D141 K12 rows1–4+
K6min rows5–6+L3 row7; **rank7,hitting all823542 nonzero/0bad,D4653.** No
n21 below additive1.0185914/no<.569253/no≤0. Coverage primary97,others66 each;
not exhaustive117649; no local order/permutation; no general twists beyond
s_i e1;two_lines/n9phi² incomplete. w2 README/submission/witness present.

w4 INDEPENDENT n21: implemented block-syndrome evaluator; **only s0 baselines
for two bases completed before third-base block-lookup bug aborted script; ZERO
nonzero n21 shears completed.** Partial output. n9phi²⊕line s0 D5043,Rphi
1.011856245251924,R2.6041541863916176,RJ.4865103573636671,Rfull
−.013037673952462026,E6.566823679618614,target3.866956903557718,Cfull
.02119649948424905 (matches w3 1.01185624523). D141⊕K6min⊕line s0 D4653,Rphi
1.0185913755041502,R2.5947952367193841,RJ.49548546105156444,Rfull
.08212047282792811 (matches w2). No nonzero shear completed; no n21 below
.998936/.859365; no Rphi≤0. Bug unpatched at wrap; docs present.

w1 BROAD PARALLEL n21 scan: from n18best n9bestRphi²; D9 syndrome kernel
preimage41,counts39–64; factored D21=1681+2c(sA)c(sB),sampled4723–9873.
**Evaluated3354 unique s∈F7⁶ in114.32s on8 forked CPUs: s0,30 coordinate
directions,all729 {0,±1}⁶,block-diagonal(~1372),1100 random+500 sparse random;
full117649 not completed.** **Best sampled s0 baseline D5043,Rphi
1.011856245252067,R2.604154186391844,RJ.486510357364016,Rfull−.013037673952462,
Ea6.566823679618614,target3.866956903557718,Cfull.021196499484249; matches
additive n18best×H3 within~2e−11.** Best R2 .539781145691350 at s[0,0,0,1,4,5],
D5945,Rphi1.098003548235195 higher. No sampled lower than s0; none below
.998936099358/.859365582278/.569253308209; no Rphi≤0. Best K21 witness s0
product rank7,all823543 coeffs:823542 nonzero/hitting_bad0. README/submission/
outputs present; no local orders/L variants.

w5 SEMI-AUDIT final pass:true,audit_complete:true: w2 docs/witness present
primary rank7/hitting823542 bad0;w4 baseline-only zero nonzero shears;w3
additive best .998936099,D5781;w1 broad3354/117649 audited; partial coverage flagged; no n21 candidate below
n18 best .859365582278,n12 .5692533082091198,or Rphi≤0; semi-audit only no full
independent D-trie recompute. w1/w2/w3/w4 docs present.
**Open:** no Rphi below .5692533082091198/no Rphi≤0; no n21 point below n18
best .859365582278; best n21 additive .998936099358,D5781; w2 sampled97/66
evals no improve;w4 zero nonzero shears bug;w1 3354/117649 sampled; full117649 n21 shears
untested; no local orders/general twists; no structural lower bound;float64
only;no exact/interval cert;no all-n proof;no finite-only Θ; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.
