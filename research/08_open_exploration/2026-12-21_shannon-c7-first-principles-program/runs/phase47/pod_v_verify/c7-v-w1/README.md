# c7-v-w1 — Phase-47 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 47 (goal round 46), shared
task-211, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase47/pod_v_verify/c7-v-w1/`; phase0–46 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase46_baseline.md`, `submission_phase46_baseline.md`; phase46 hash
baseline `outputs/phase46_hashes_baseline.json`.

## Answer

**No R_phi≤0; no R_phi below n9 `.429682791149`; no complete Θ(C7)
proof/counterexample.** Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114).

**New n12 R_phi record `.5692533082091193`** at D141 Phase29 R_phi-best
crystal with DP order `[0,1,8,4,5,2,3,6,7,9,10,11]`: own-verified rank4/
hit2400/bad0,D141, below prior n12 record `.5738991436263476` by
`.004645835417`, but **still ABOVE n9 R_phi `.429682791149131` by
`.139570517060`**. Own also verifies D171 exact-order R_phi minimum
`.5871870592492545`, D149 DP R_phi minimum `.6065248599517146`, and
**new more-negative R2 `−.09815257705481484`** (D149 DP min-R2 order) with
R_phi `+.643255619926367`. All R_phi candidates positive; no below n9.
R2≥0 was already refuted Phase46 and is now deeper negative; R_phi remains
positive in finite tested points. No global/all-n proof; no Θ bound moved.

Own code/receipts: `outputs/rphi_own_audit.json`,
`scripts/audit_rphi_phase47.py` → `outputs/rphi_phase47_audit.json`.

## 1. New n12 R_phi record — D141 DP order (own verified)

Base K (Phase29 R_phi-best original order):
[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],
[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]].
DP order `[0,1,8,4,5,2,3,6,7,9,10,11]`; K_perm=[[6,4,4,0,0,0,3,1,4,2,0,6],
[6,6,1,0,0,4,0,2,4,2,0,3],[0,0,0,0,0,3,1,0,0,0,0,2],
[2,2,4,1,2,4,2,1,2,0,3,6]].
Own brute enumeration all2400 nonzero codewords, rank mod7, brute D over
all3^12: **rank4, nonzero2400, bad0, D141**, hist
`{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}`, Z
3.241831803464918, Ea3.8122814315963036, target2.2449099777066657,
C_full.11106850250167996; **R_phi .5692533082091193,
R2 .3415892356811647, R_J .26834323051313147, R_full −.047301849339272284.**
Own original order gives prior record R_phi .5738991436263476,
R2 .3485998723510422,R_J.2722024794839535,R_full−.04730184933927273 — matches
prior best exactly. Lead reaudit R_phi .5692533082091171,
R2 .34158923568116384,R_J.2683432305131217; Pod S w1 exact DP
.5692533082091198,R2 .3415892356811647; Pod S w4 .5692533082091198,
R2 .3415892356811643. Agreement ~e−15. Genuine new n12 R_phi record, below
prior .5738991436263476 by .004645835417 but above n9 .429682791149131 by
.139570517060; not below n9, not ≤0. Fixed-D141 exact subset DP over12!
claimed by Pod S w1; own validates chosen order/value, not independent12!
proof.

## 2. D171 / D149 DP R_phi minima and new negative R2

- **D171 original K0**, order `[0,1,3,2,6,5,4,7,8,9,10,11]`: own rank4/D171,
  **R_phi .5871870592492545, R2 .09635660630769793,
  R_J .0035283973110789013, R_full −.20070418698672654**, EC
  `[.6101086594,.7361833503,.5579352192,.8690290158,.6395431213,
  .7046409437,.9657193463,1,1,1,.9247949247,1]`. Matches Pod S w1 DP/
  E w2/E w1/E w4 .587187; no record (>.569253 D141), above n9. E w1 hill
  final_K is row-equivalent form same R_phi/same D171. D171 min-R2 order
  `[0,1,2,3,4,5,11,6,7,8,9,10]` own gives Phase46 R2 −.0916543248881605,
  R_phi .6311841667604474.
- **D149 witness B**, order `[0,1,3,2,6,5,4,7,8,9,10,11]`: own rank4/D149,
  **R_phi .6065248599517146, R2 .1010486315008472,
  R_J .03617357407847743, R_full −.09618511177123867**, EC
  `[.6190995911,.7553591421,.5706640599,.8852217117,.7168142168,
  .5994914297,.9382283965,1,1,1,1,1]`. Matches DP/E w2
  .6065248599517141; above .569253 record and n9; positive.
- **NEW MORE-NEGATIVE R2:** D149 witness B with min-R2 order
  `[0,1,2,3,10,6,4,5,7,8,9,11]`: own **R2 −.09815257705481484**
  (more negative than Phase46 −.091654/−.012315), **R_phi positive
  .643255619926367** > n9 and >.569253, R_J −.14471153585989338,
  R_full −.09618511177123867; D149,Z3.241831803464918,
  Ea3.93151689969175,target2.3151232861485638,C_full.1087244940081951.
  Lead R2 −.09815257705481484,R_phi .6432556199263657,R_J
  −.14471153585990226 matches. Genuine valid rank4/hit2400/bad0 crystal;
  negative R2 allowed/refuted positivity, R_phi still positive; not R_phi≤0.

## 3. Other Phase47 R_phi searches — no lower/no negative

- Witness A/B base (own Phase46-verified): R_phi .6311841667604474/
  .6582381080606767 positive; R2 −.0916543248881605/−.01231490227476506.
- **E w1** all66 swaps+288 edits+hill from A/B: best overall R_phi
  .5871870592492541 D171; B edits best R_phi .6260088803620287
  (row1 col10 0→6,D151,R2 .0009290103477037626,R_J−.0541136238475,
  R_full−.11208266185); B edits best R2 −.019005533140447284,
  R_phi .6483686877782575,R_J−.06682271760611735,
  R_full−.10482346576257395.
- **E w2** 386 evals: best_R_phi .5871870592492545,
  min_R_phi_all .587187, best_R2_among −.09165432488816005,
  `below_n9_Rphi:False`, `any_Rphi_le_0:False`; A hill
  .587187,B hill .6065248599517141,D171 hill .5871870592492545; SA weak
  A .6166486799879,B .6220922103632,D171 .5958520906012; edits B
  .6260088803620.
- **E w4** SA 6×350: A R_phi .60267792106,B .606524858619; hill A/B
  .587187057785; no R_phi below .573899/n9.
- **Pod S w4** permutations tested3500 across seeds: best_global
  .4296827911491299 equals n9 seed identity, `below_n9:False`,
  `Rphi_le0:False`; n12 seeds best D141 .569253,D171 .592597,D149 .620014,
  tensors .593695–.656389; bestphi edits104 on D141 base stays R_phi
  .5692533082091198,bestR2 edit R_phi .647266; no lower/negative.
- **Tensor products DP (Pod S w1):** n6 Rphi-min² min R_phi
  .5936948086827165; all products above new .569253 and n9;
  `below_n9_Rphi:False`,`below_prev_n12_Rphi:False`.
- **Theory:** Pod S w3 phi(1/m)=lnm,phi(1)=0,phi≥−lnC≥1−C,phi
  nonincreasing,support≤m; R_phi≥R2 pointwise; R_phi≤0 implies R2≤0;
  no positivity theorem. E w3 phi=min entropy given collision; R_phi−R2=
  ΣE[phi(C)+lnC]≥0 ⇒ R_phi≥R2≥RJ; no general positive lower bound; A/B
  R_phi−R2=.722838491648/.670553010336; all tested positive; n9 lowest.
  Numeric concavity not established (curvature checks fail simple global
  sign); do not cite concavity.

## 4. Verdict / carried

No R_phi≤0; no R_phi below n9 .429682791149131; no complete Θ(C7) proof/
counterexample; corridor unchanged; α(C7⁴)=108 never upper. Own verifies new
n12 R_phi record .5692533082091193 (D141 DP order) above n9 and below prior
.573899; D171 exact-order min .5871870592492545; D149 DP min
.6065248599517146; new more-negative R2 −.09815257705481484 (D149 DP order)
with positive R_phi .643255619926367. No candidate below .569253; none below
n9; none ≤0. R_phi positivity remains unproved but holds all tested;
R2≥0 refuted Phase46 and deeper negative now. All searches finite/
nonexhaustive across crystals/orders; fixed-D-set DP exact over12! claimed;
no global/all-n proof; no Θ bound/counterexample.

Carried: n9 R_phi .429682791149131 lowest tested; prior n12 R_phi best
.573899143626 now improved to .5692533082091193 D141 DP order; R_phi
positivity holds; R2 negative valid counterexamples Phase46 and new
−.09815257705481484 D149 DP order; R_phi>=R2>=RJ pointwise; negative
RJ/Rfull allowed relaxation. Phase46 R2 negative swap6,11 −.0916543 and
edit row4col7 −.0123149 valid; R_phi .631184/.658238 positive. Phase45
P5 structural min H×p2 R2 .392719957157/R_phi .584176013899; invalid w1
product_vertex/npy discarded; no P5 LP vertex. Phase44 semigroup products
matched R2 but n12 non-product refuted lower bound; n9 b indecomposable/
sheared; no KKT proof. Phase43 P5 etc; Phase42 P4 corrected saved
gaussian/sparse R2 .948095/.904328,R_phi1.160974/1.118162; E w4 raw
.215/.412 falsified missing u. Phase41 no P6 LP vertex; known n6 values
corrected. Phase40 general n21 improvements vs seed only. Phase39 covering
expected uncovered703.0674689. Phase38 mixtures positive/far above n9.
Phase33 late G3 interval cert R2≥.006262318627345616>0 local only;
Phase32–26 findings carried; α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase47.json`, `outputs/phase47_claim_audit.json`,
`outputs/rphi_phase47_audit.json`, `outputs/rphi_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
