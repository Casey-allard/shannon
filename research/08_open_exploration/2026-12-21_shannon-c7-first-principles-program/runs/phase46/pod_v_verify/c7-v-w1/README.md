# c7-v-w1 — Phase-46 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 46 (goal round 45), shared
task-208, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase46/pod_v_verify/c7-v-w1/`; phase0–45 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase45_baseline.md`, `submission_phase45_baseline.md`; phase45 hash
baseline `outputs/phase45_hashes_baseline.json`.

## Answer

**Complete Θ(C7) proof/counterexample: NONE.** Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114).

**Phase46 genuinely refutes universal finite-n R2≥0.** Own independent
enumeration verifies valid n12 rank4 K12/all2400 nonzero hit/bad0 uniform
K⊥ crystals with **R2 negative**:
- **swap columns6↔11 of start D171, order [0,1,2,3,4,5,11,7,8,9,10,6]: D171,
  R2 −.0916543248881605, R_phi +.6311841667604474, R_J −.1542203261344257,
  R_full −.20070418698672698.**
- **edit fourth row(0-based row3) col7 0→5 of start D171: D149,
  R2 −.01231490227476506, R_phi +.6582381080606767,
  R_J −.05320755704879909, R_full −.09618511177123912.**
Both are real valid crystals, not invalid edits/roundoff/timeouts; R_phi
stays positive and far above n9 .429682791149. **Also genuine positive
R2 .0018938613610255** (E w2 tabu R2 best, own verified rank4/hit2400/
bad0,D171,R_phi .6248893919300795) is **below n9 R2 .006290758767 and
below n18 2b .012581517534 but above 0**. **No R_phi≤0; no R_phi below
n9 .429682791149 or prior n12 record .573899143626** (best new R_phi
.587187059249255 / swap4,6 .5957880380849159 both above .573899 record).
**Start D171 R2 .0132830642852957 is above n18 2b .012581517534** (not below
as Phase45 wording suggested; difference +.000701546751). No global/all-n
proof; no Θ bound moved; R_phi positivity unchanged.

Own code/receipts: `outputs/d171_own_audit.json`,
`scripts/audit_d171_phase46.py` → `outputs/d171_phase46_audit.json`.

## 1. Start D171 verified

K=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]].
Own brute rank mod7, all2400 nonzero coefficients hitting (coord in{3,4}),
brute D={d∈{−1,0,1}^12:K d^T=0}: **rank4, nonzero2400, bad0, D171**, hist
{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}, Z3.241831803464918,
Ea4.128111492897206, target2.430890490582186, Cfull.10750839906863441;
**R2 .013283064285295687, R_phi .6382588223950365,
R_J −.05982171105843648, R_full −.20070418698672698.**
Matches lead/PTC/w2 ~e−14. Numerically .0132830642853 > .012581517534 (n18
2b) by .000701546751, and > n9 .006290758767; R_phi > n9 and > prior n12
R_phi record .573899143626.

## 2. Negative-R2 witnesses — own independent verification

### A. Swap6↔11, D171
Exact K=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
(order [0,1,2,3,4,5,11,7,8,9,10,6]).
Own: rank4, nonzero2400, bad0, **D171**, same weight hist/Z/Ea/target/
Cfull as start; **R2 −.0916543248881605, R_phi .6311841667604474,
R_J −.1542203261344257, R_full −.20070418698672698.**
Lead reaudit −.09165432488815961, R_phi .6311841667604443, R_J
−.15422032613443637; PTC w5 −.0916543248881605,.6311841667604474,
−.1542203261344257; E w2 all_swaps min −.09165432488816005,
.631184166760447,−.15422032613442394; E w1 −.0916543248881605; Pod S w2
−.09165432488814851; E w4 −.09165432488816139. Agreement ~e−13.
Genuine negative R2; R_phi positive.

### B. Edit fourth row(0-based row3) col7 0→5, D149
Exact K=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]].
Own: rank4, nonzero2400, bad0, **D149**, hist
{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2},
Z3.241831803464918, Ea3.93151689969175, target2.3151232861485638,
Cfull.10872449400819512; **R2 −.01231490227476506, R_phi
.6582381080606767, R_J −.05320755704879909, R_full −.09618511177123912.**
Lead −.012314902274764616,.6582381080606763; PTC w5
−.01231490227476506,.6582381080606767,R_J−.05320755704879909; E w1/Pod S
w1/E w4 −.012314902274765949. Genuine second negative-R2 valid crystal;
R_phi positive.

## 3. Positive tabu R2 below n9 and n18 2b

E w2 tabu R2 best K=[[1,0,1,4,2,0,0,2,6,1,1,0],
[0,1,5,5,4,0,0,6,3,4,2,0],[0,0,0,0,0,1,0,5,4,0,0,3],
[0,0,0,0,0,0,1,3,5,3,0,0]].
Own: rank4, nonzero2400, bad0, D171, same weights/Z/Ea/target/Cfull;
**R2 .0018938613610255395** (E w2 .0018938613610268717),
**R_phi .6248893919300795, R_J −.07660553628424704,
R_full −.20070418698672743.** Positive and **below n9 R2 .006290758767
and n18 2b .012581517534**, but above0. Found by E w2 tabu R2 80 steps.
R_phi still above n9 .429682791149 and prior n12 record .573899143626.
Negative swap R2 −.091654 is even lower raw R2 than this positive value.

## 4. R_phi candidates — no new record/no R_phi≤0

- E w2 tabu R_phi best K=[[1,0,4,1,0,1,0,0,3,3,2,4],
  [0,1,2,2,0,5,0,0,2,2,3,0],[0,0,0,0,1,0,0,0,3,2,0,2],
  [0,0,0,0,0,0,1,5,3,2,0,6]]: own rank4,hit2400,bad0,D171,
  R2 .09635660630769793, **R_phi .587187059249255**,
  R_J .006419260027657359,R_full−.20070418698672698 (E w2
  .5871870592492545).
- swap(4,6) K=[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,5,0,0,0,0,1,2,3]]: own rank4,
  hit2400,bad0,D171, R2 .08227631642325806, **R_phi .5957880380849159**,
  R_J −.0030733814497305723,R_full−.20070418698672654 (E w1/Pod S w2).
- Both positive, **above prior n12 R_phi record .573899143626** and far
  above n9 .429682791149. No new R_phi record; no R_phi≤0; no below-n9
  R_phi.

## 5. Search coverage/artifacts/inconsistency

- Pod S w1 exhaustive single-entry edits:288 tested, rank_fail0,
  hitting_fail206, valid82; best_R2 negative edit[3,7]0→5 D149
  −.01231490227476506,R_phi.6582381080606776; best_Rphi baseline-equivalent
  edit[1,2]4→3; 12 sign flips invariant maxdiff0; GL4 row-transform tests
  all_same; ~5.5s.
- Pod S w2 D171 local:66 swaps then132 swap-step evals; best_R2 negative
  swap6,11/related edit; edits288 rank_ok288,hitting82; best_Rphi swap4,6
  .595788; headline numerical counterexample R2<0 genuine valid uniform
  crystal; no R_phi below .573899; other K9 mutations×343 shears not scanned.
- E w1: all66 swaps (best negative swap6,11; bestRphi swap4,6 .595788),
  edits288 rank_fail0,hitting_fail206,feasible82 (bestR2 negative edit[3,7],
  bestRphi same as baseline); complete JSON.
- E w2: all66 swaps minR2 negative; edits on RREF row-equivalent basis288,
  rank4_hitting85,minR2 positive .013078 D173; tabu found negative swap
  R2 −.091654 and positive R2 .00189386; **summary bug: summary.min_R2
  .00189386 positive and any_R2_le_0 False contradict its own
  all_swaps.min_R2 −.09165432488816005; raw all_swaps/lead/Pod S/own
  establish negative R2—do not cite E w2 positivity flags.**
- E w4: swaps/edits confirm negatives; hill reaches swap6,11 negative and
  swap4,6 Rphi .595788; no further SA/tabu at snapshot.
- Lead independently reaudited both negative witnesses; PTC w5 independent
  candidates match own ~e−15.
- Local searches nonexhaustive; no global order/local optimality proof; no
  all-n proof.

## 6. Verdict / carried

Own independent enumeration verifies start D171 and Phase46 genuine new
finite-n facts: valid n12 rank4/hitting2400 crystals with **negative R2
−.0916543248881605 (D171 swap6,11) and −.01231490227476506 (D149 edit
row4col7=5)**, R_phi positive; plus **positive tabu R2 .0018938613610255**
below n9 and n18 2b but above0. **Universal R2≥0 is refuted at n12;
R_phi≤0 none; no below-n9 R_phi or new R_phi record.** Negative R_J/R_full
allowed; no Θ proof/counterexample; corridor unchanged; no all-n proof.
Start R2 .0132830642853 > n18 2b .012581517534 (correct Phase45 wording).

Carried: n9 R2 .006290758767/R_phi .429682791149 remains lowest R_phi and
was lowest R2 until Phase46 (now Phase46 valid R2 negative/positive .001893
below it); n12 prior bestR2 .0132830642853 superseded by negative/positive
Phase46 candidates; n12 R_phi record .573899143626 unchanged; n18 2b
.012581517534 product R2 now beaten by Phase46 n12 R2; n21 etc unchanged;
n18 exact P18/n21 exact P21 own-verified values carried; n6 K*/lead/
exhaustive no R2≤0 (prior finite search only; not universal); Phase44
semigroup products R2 matched but new n12 non-product refuted lower bound;
n9 b indecomposable/sheared; no KKT/block proof. Phase43 P5 structural min
H×p2 R2 .392719957157/R_phi .584176013899; invalid w1 product_vertex/npy
discarded; no P5 LP vertex. Phase42 P4 corrected saved gaussian/sparse R2
.948095/.904328,R_phi1.160974/1.118162; E w4 raw .215/.412 falsified
missing u. Phase41 no P6 LP vertex; known n6 values corrected. Phase40
general n21 improvements vs seed only. Phase39 covering expected
uncovered703.0674689. Phase38 mixtures positive/far above n9. Phase33
late G3 interval cert R2≥.006262318627345616>0 local only; Phase32–26
findings carried; α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase46.json`, `outputs/phase46_claim_audit.json`,
`outputs/d171_phase46_audit.json`, `outputs/d171_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
