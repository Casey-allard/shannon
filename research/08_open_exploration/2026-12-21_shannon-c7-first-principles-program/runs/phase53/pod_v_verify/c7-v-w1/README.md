# c7-v-w1 — Phase-53 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 53 (goal round 52), shared
task-229, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase53/pod_v_verify/c7-v-w1/`; phase0–52 and other pod dirs read-only.
Pinned env as assigned. Baseline docs `README_phase52_baseline.md`,
`submission_phase52_baseline.md`; phase52 hash baseline
`outputs/phase52_hashes_baseline.json`.

## Answer

**NEW VALID n21 R_phi record `.99893609935825` via direct product n12
D141opt ⊕ n9 C1** (D=141·41=5781, rank7, hitting all823542 by product;
R2 `.603040723332646`, R_J `.470972803650803`, R_full
`−.094446291859830`): lower than old n21 record `1.011856245252` by
`.012920145894`, but still positive/far **above n18 record `.859365582298`,
n15 `.721743971163`, n12 `.569253308209`, n9 `.429682791149`**; no
below-n9/≤0. **Full117649 F7^6 shear scan NOT completed;** sampled/partial
coverage only: E w1 2500/58825 canonical=4.25% (~2.13% all), E w2 3 s,
E w4 5 shears, Pod S w1 3354 sampled from n9C1² base, Pod S w2 ~229
D141-family samples, Pod S w4 only s0 baselines then TypeError. **No sampled
nonzero shear beats old n21 record/base s0;** best sampled shear remains s0
old record `1.011856245252` (base1) or base2 product `1.018591375504`.
Best sampled R2 positive `.53978114569135` (Pod S w1
s[0,0,0,1,4,5],D5945,R_phi1.098003548235) lower than old n21 R2
`.604154186392` but >0. No negative R2/R_phi≤0. No proof/no Θ
counterexample; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤
θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,
Lean114). New record is tensor product, NOT shear improvement; all shear
attempts no lower. E w5 PTC PASS5/5 verifies bases/n21 s0 records; E w3
all117649 D enumeration Base1 only (D range4723–9873), no R_phi. E w4 s0
grid +8.5e−6 phi artifact.

Own code/receipt: `scripts/audit_n21shear_phase53.py` →
`outputs/n21shear_phase53_audit.json`.

## 1. New n21 product record — own additive verification

K21=blockdiag(K12 D141 optimized-order rank4, K9 C1 R_phi-min rank3);
direct sum/product of hitting codes; D21=141·41=5781;rank7; any nonzero
pair (v≠0 hits first12 by K12, or v=0,w≠0 hits last9 by K9) ⇒ all823542
nonzero codewords hit.

Own additive cross-check from already own-verified factors: n12 D141opt R2
.3415892356811647,R_phi .5692533082091193,R_J .26834323051313147,R_full
−.047301849339272284; n9 C1 R2 .26145148765148174,R_phi .429682791149131,
R_J .20262957313767194,R_full−.047144442520557606. Sums: D5781, **R2
.6030407233326464,R_phi .9989360993582503,R_J .4709728036508034,R_full
−.09444629185982989**. Pod S w3 row: R_phi .9989360993582488,R2
.6030407233324804,R_full−.094446291859558,D5781,per-symbol .047568385684;
agreement ~e−13. **Genuine new n21 R_phi record, lower than old
1.011856245252 by .012920145894; still positive and above n18 record
.8593655822982713,n15 .7217439711627711,n12 D141 .569253308209,n9
.429682791149; not below n9/n12/n15/n18 and not ≤0.** New R2 positive lower
than old n21 R2 .6041541863917321 by .001113463059. Direct product/
additivity, not shear/nonproduct. Product rank7/hitting follows from
K12/K9 hitting; own already verified factors. Pod S w1 scanned3354 samples
from n9C1² base, not this product; Pod S results declares best n21 candidate
.9989360993582488; lead E root summary predates/omits new product and only
mentions old s0 record. No global proof; n21 shear full scan open.

## 2. Shear family theory / D enumeration

E w3: K21=[K18_i|s_i w]i1..6+[0^18|L=(1,2,3)],w=(5,5,2),s∈F7^6→117649
effective shears; every linear φ rank7 hitting. D21(s)=D18zero+N_s+N_-s,
Z21=Z18zero+u^3(Q_s+Q_-s); s0 Base1 D=3·1681=5043 old record. E w3 Base1
convolution all117649 D: range4723–9873,268 distinct values,min4723 at
s=((3,5,0),(3,5,0)),max9873 at s=((0,0,3),(0,0,3)),Z21
7.832192218161 constant; D-min4723 not s0 and no R_phi eval/no D-R_phi
monotonic bound. Symmetry s↔−s exact for R2/R_phi/RJ/Rfull (canonical
58825); E w1 verified5 pairs max diff1.78e−15.

Pod S w3 additive products: D141⊕n9bestRphi **.9989360993582488**,D5781,R2
.6030407233324804,R_full−.094446291859558,per-symbol .047568385684; old
n18best⊕H3=1.0118562452315119,D5043,R2 .604154186391654,R_full
−.013037673952463; D141⊕K6min⊕H3=1.0185913754967721,R2 .5947952367196532,
D4653; D141⊕two-lines=1.0267252970700724,R2 .5853428689466532,D3807;
n9bestRphi per-symbol .047742532,D141 .047437776,n18best .047742532,
n18D141 .048116706,n18split .048568591. R_phi≥R2 pointwise proof. No lower
bound/global proof.

## 3. Partial scans / coverage / artifacts

- **E w1:** status `partial_full_scan_not_completed`: canonical58825, full
  117649, rows returned2500/58825=4.25% (~2.13% all),5 chunks,wall38.1s at
  progress,projected~14–15min; **best_R_phi_seen 1.0118562452519053
  s[0,0,0,0,0,0]**,best_R2_seen .5397811456910526 (s not captured);
  observed D range5043–9745; zero covered rows below n18 record
  .859365582298/n9 .429682791149/≤0. K18 all117648 hitting true,K21base
  all823542 true (wall.86s); symmetry5 pairs max diff1.78e−15. s0 trie21
  R_phi1.0118562452519155,R2 .6041541863916109,RJ .4865103573637235,
  R_full−.01303767395246247; optimized baseline R_phi1.0118562452519053;
  old record verified.
- **E w2:** only3/58825 canonical Base2: s0 D4653 R_phi
  1.0185913755041374,R2 .5947952367193801; s_e5 D5781 R_phi
  1.145101231102,R2 .593322120327; s_e4 D4935 R_phi1.247078119584,R2
  .819754431547; summary minR_phi1.018591375504,minR2 .593322120327,
  below_n21 False,below_n9 False,any_R_phi_le0 False,full_scan_complete
  False; precompute74.31s,eval~.66–.82s single core,extrapolated ~41177s
  single-core (~1.4–1.6h8core),not done.
- **E w4:** killed after5 shears Base1 (2–7s/eval): s0 grid
  R_phi1.011864730003838 (+8.5e−6 phi-grid artifact vs exact
  1.011856245252;R2 .6041541863916136 matches),e0–e3 R_phi
  1.223122971726/1.248883389752/1.120329719605/1.223122971726,D
  5289/5453/6437/5289;R2 .760415/.823492/.655041/.760415; all above s0;
  base2 not scanned; no below claim.
- **Pod S w1:** broad from n9C1² base:3354 candidates evaluated(114.32s),
  best R_phi **1.011856245252067** s0,D5043,R2 .604154186391844,RJ
  .48651035736401615,R_full−.013037673952461581; best R2
  **.5397811456913502** s[0,0,0,1,4,5],D5945,R_phi1.0980035482351953,RJ
  .4022549251185543,R_full−.1756282838946026 positive;3354<117649, not
  exhaustive.
- **Pod S w2:** D141-family sampled: D141_K6min⊕H3 D4653 baseline s0
  R_phi1.0185913755017753,R2 .5947952367195848,RJ .4954854610518762,
  R_full .08212047282792811,Ea6.346920952313383,target3.7374644105426595,
  Cfull.021936905378639963;97 evals no improve; K6star D4653 baseline
  1.049938549618259,R2 .4535875547449728,66 evals best R_phi s0,best R2
  .435174692198 at s[0,0,0,0,0,2] R_phi1.088617816947; K6bestR2 D4653
  baseline1.049166021341,R2 .444795878995,66 evals best R_phi s0,best R2
  .436925788194 s[0,0,0,0,1,0] R_phi1.082902816942; two_lines baseline
  D3807,R_phi1.026725297061,R2 .585342868947,samples cut; n9phi² not run;
  no_R_phi_below_target True,no_R_phi_nonpositive True.
- **Pod S w4 bug:** only s0 baselines for n9phi² D5043 R_phi
  1.011856245251924,R2 .6041541863916176,RJ .4865103573636671,R_full
  −.013037673952462026; D141K6min s0 D4653,R_phi1.0185913755041502,R2
  .5947952367193841,RJ .49548546105156444,R_full .08212047282792811;
  TypeError get_block third base,zero nonzero shears evaluated; known
  reference beat_0.998936099358 False/beat_n18 False/R_phi_le0 False. No
  partial claim below; full open.

## 4. E w5 PTC and lead

E w5 PTC **PASS5/5:** n18.base1 D1681,R2 .5229029753029795,R_phi
.8593655822982713,RJ .4052591462752897,R_full−.09428888504111566;
n18.base2 D1551,R2 .5135440256307593,R_phi .8661007125504963,RJ
.4142342499631382,R_full .0008692617392731528; n21.base1_s0 D5043,R2
.6041541863917321,R_phi1.0118562452520021,RJ .4865103573638456,R_full
−.013037673952458917; n21.base2_s0 D4653,R2 .5947952367195839,R_phi
1.0185913755042728,RJ .4954854610516497,R_full .082120472827937;
audit.phase53_inventory True. It verifies baselines/products, not full
scan/new product; report inventory w1/w2/w4 partial. Lead E root status
full117649 not completed,w1 partial2500,w2 3,w4 5,w3 all D only,w5 PASS5/5;
baseline base1_n21_s0 listed role n21 record old1.011856245252; **lead
summary does NOT mention new product .998936099358; Pod S results/w3 does.
Update n21 record to new product after independent additive check.**
Pod S w5 semi-audit pass true baseline/w2/w3 summaries; confirms w3
additive includes best .998936; w1/w4 pending at its snapshot but w1 later
delivered; no independent D-trie full n21 candidate by w5.

## 5. Verdict / carried

**New valid n21 R_phi record .99893609935825 via direct product n12
D141opt⊕n9 C1** (D5781,rank7,hitting823542 by product; own additive
cross-check R2 .6030407233326464,R_phi .9989360993582503,RJ
.4709728036508034,R_full−.0944462918598299; Pod S w3 .9989360993582488,R2
.6030407233324804,R_full−.094446291859558). Lower than old n21 record
1.011856245252 by .012920145894, but still positive/far above n18 record
.859365582298,n15 .721743971163,n12 .569253308209,n9 .429682791149; not
below n9/n12/n15/n18 and not ≤0; not a shear improvement (tensor product
order). **Full117649 F7^6 shear scan NOT completed:** E w1 partial
2500/58825 canonical=4.25% (~2.13% all),best seen s0 old1.011856245252;
E w2 3/58825 Base2 min1.018591375504; E w4 5 shears base1 above; Pod S w1
3354 samples n9C1² best s0,best R2 .539781 positive; Pod S w2 ~229
D141-family samples no improvement; Pod S w4 zero nonzero shears bug. No
sampled nonzero shear beats old baseline or new product; no negative R2/
R_phi≤0 in n21 tested (best R2 .539781 positive, lower than old .604154).
E w5 PASS5/5 baselines/s0; E w3 all117649 D enumeration Base1 only range
4723–9873,Z constant7.832192218161,symmetry58825; no D-R_phi monotonic
bound. E w4 s0 grid +8.5e−6 phi artifact. No proof/global/all-n/Θ
counterexample; corridor unchanged; α(C7⁴)=108 never upper; R2 negative n12
witnesses remain valid finite; R_phi actual tested positive unproved.

Carried: new n21 R_phi product record .99893609935825,R2 .603040723332646;
old n21 record1.011856245252 superseded; n18 record .8593655822982713;
new n18 positive R2 low .4598486049205; n15 new record .7217439711627711;
n12 D141 .569253308209; n9 .429682791149; n6 .296847404346; n3H
.152490662954; R2 negative n12 records −.098152577055 D149 DP order,
R_phi+.643255619926; swap6,11 −.0916543,R_phi+.631184; R2 positivity
refuted finite n12; R_phi actual tested positive but unproved; R_phi≥R2≥RJ.
Original E w2 n18 twist artifacts invalid; Phase52 full n18 shears no
improvement beyond .86610071255; Phase51 n15 record valid; Phase50 D141
unchanged; Phase49 finite-type four support shapes observed closed,30
patterns/75 transitions,formal negative cycles abstract/non-realizable;
Phase48 continuous C1 vertex no drop; Phase47 D141 DP new R_phi record;
Phase46 R2 positivity refuted; Phase45 P5 structural min H×p2 R2
.392719957157/R_phi .584176013899,invalid w1 npy discarded,no P5 LP
vertex; Phase44 semigroup matched R2 but n12 non-product refuted; n9 b
indecomposable/sheared; no KKT proof; Phase42 P4 corrected gaussian/sparse
R2 .948095/.904328,R_phi1.160974/1.118162;E w4 raw .215/.412 falsified
missing u; Phase41 no P6 LP vertex;known n6 corrected; Phase40 general n21
improvements vs seed only; Phase39 covering expected uncovered703.0674689;
Phase38 mixtures positive/far above n9; phase33 late G3 cert
R2≥.006262318627345616>0 local only; Phase32–26 findings carried;
α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase53.json`, `outputs/phase53_claim_audit.json`,
`outputs/n21shear_phase53_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
