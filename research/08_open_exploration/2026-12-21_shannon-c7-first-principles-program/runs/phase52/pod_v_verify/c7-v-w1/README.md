# c7-v-w1 — Phase-52 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 52 (goal round 51), shared
task-226, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase52/pod_v_verify/c7-v-w1/`; phase0–51 and other pod dirs read-only.
Pinned env as assigned. Baseline docs `README_phase51_baseline.md`,
`submission_phase51_baseline.md`; phase51 hash baseline
`outputs/phase51_hashes_baseline.json`.

## Answer

**No new n18 R_phi minimum; current n18 record `.8593655822982713`
(n9C1²,D1681) UNCHANGED; no R_phi≤0; no R_phi below n9 `.429682791149`,
n12 `.569253308209`, or n15 `.7217439711627711`.** Full16807-shear scan
from n15 D141opt⊕line completed by E w1 (wall101.71s): **best R_phi
`.866100712550482` at s[0,0,0,0,5],D1551 — still ABOVE n18 record by
`.006735130252`**; it equals n12 D141opt⊕n6min direct product
(.569253308209+.296847404346=.866100712555), not a new record. **Best R2
`.45984860492051194` at s[2,2,0,0,0],D1287,R_phi `.9243335343449175`,
R_J `.38510202530710425`,R_full `.048114763230082236` — positive and lower
than prior n18 R2 `.522902975303`, a new lower POSITIVE n18 R2, not
negative.** No negative R2 and no R_phi≤0 in16807 rows; no R_phi<record
count0.

**E w2 `01_full_shear_scan.json` claiming below_n18_Rphi True,below_n9_Rphi
True,any_R2_le0 True,minR_phi .271706924157/R2 −.027196600236 at s0 is an
INVALID evaluator artifact and REJECTED:** its s0 D1269 metrics contradict
exact s0 product `.874234634116/.504091657858` (E w1/E w5/Pod S); it
apparently evaluated n=15 levels with redirected weights/missing last3
line-block contributions, while actual s0 is contiguous n15⊕line additive.
Its canonical8404/16807 values cannot be used.

**No proof/all-n/counterexample Θ; corridor unchanged `3.2588407547461085 ≤
Θ(C7) ≤ θ(C7)=3.3176672073940954`; α(C7⁴)=108 never upper**
(authority108–112,Lean114). No shear/order/global-min proof.

Own code/receipt: `scripts/audit_n18shear_phase52.py` →
`outputs/n18shear_phase52_audit.json`.

## 1. Construction and s0 product verified

E w3: K18=[K15 rows | φ_i] i=1..5 plus [0^15|L=(1,2,3)], φ_i=s_i w with
w=3^-1 V=(5,5,2), V=(1,1,6)∈L⊥ box; s∈F7^5 gives7^5=16807 effective
shear classes. K15 hitting rank5 ⇒ any nonzero first-block v hits first15;
tL hits last3; every linear φ gives rank6 hitting K18. K15 E w3 rank5,
bad0/16806,D423,Z4.349988393135242; K18 E w5 rank6,bad0/117648.
D18(s)={d15∈D15kernel423,d3=0}∪{d15:K15 d15=±s,d3=∓V}; s=0 gives
D=3*423=1269 direct product K15⊕line.

Exact s0 E w1/E w5: D1269,Z5.836946568352741/742,Ea5.340777357818705/708,
target3.1449840717181026, **R2 .5040916578584707/.8584813,R_phi
.8742346341164211/.1164273,R_J .4308456526904467/.6904276,R_full
.1152005728380332/.03364,Cfull .038381310463198696/.634.** Own additive
cross-check from already own-verified factors: n15 record R2
.4228404467698222,R_phi .72174397116312,R_J .3495944416017838,R_full
.0339493617493857 + line R2 .0812512110886575,R_phi .152490662954,R_J
.08125121108865235,R_full .08125121108865258 = R2 .5040916578584797,
R_phi .87423463411712,R_J .4308456526904361,R_full .1152005728380383 —
matches E w1/E w5 within~e−13. **E w5 PTC PASS4/4:**
K15.record_verified,n18.s0_product_verified,n18.record_verified,
audit.phase52_member_claims all True; n18 record n9C1² D1681
`.8593655822982713`,R2 `.5229029753029795`,R_J `.40525914627529`,
R_full `−.094288885041116` unchanged.

## 2. Full16807 E w1 scan — no R_phi improvement; new lower positive R2

E w1 final full rows count16807, wall101.71s (D12 build9.74s,total112.67s),
D range1209–2463.

- **min R_phi .866100712550482** at s[0,0,0,0,5],D1551,R2
  .5135440256307273,R_J .4142342499631866,R_full .000869261739274485 —
  equals n12 D141opt⊕n6min direct product (R2 .341589235681+.17195478995=
  .5135440256308; R_phi .569253308209+.296847404346=.86610071255, D141*11
  =1551). **ABOVE n18 record .8593655822982713 by .006735130252**;
  count_Rphi_below_record0.
- **min R2 .45984860492051194** at s[2,2,0,0,0],D1287,R_phi
  .9243335343449175,R_J .38510202530710425,R_full .048114763230082236 —
  positive; 127 rows have R2 lower than old n18 R2 .522902975303, none
  negative. New lower POSITIVE n18 R2, not negative R2.
- count_Rphi_le0=0; count_R2_negative=0; max R_phi1.288005503950 at
  s[2,0,5,3,1].
- Dmin1209 at s[3,6,0,3,0],R_phi1.009094859677; Dmax2463 at s[0,2,4,3,1],
  R_phi1.210883221688. Hitting brute samples9 all hitting117648 nonzero
  true.
- **E w3 D enumeration min1269/max2463 disagrees with E w1 actual full scan
  Dmin1209** (w3 hist min1269; likely D formula/edge omission), no record
  impact; canonical full-box D range1209–2463 from E w1 rows/E w2 D_range.
  No R_phi below n18 record/n9/n12/n15; no counterexample.

## 3. E w2 full scan rejected as invalid evaluator artifact

E w2 claims min_R_phi .2717069241570522 at s[0,0,0,0,0],R2
−.027196600235900092,R_J−.10044260540393601,R_full .1152005728380332,
D1269; summary any_R2_le0 True,below_n18_Rphi True,below_n9_Rphi True;
results8404 canonical reps (s~−s symmetry).

**Its s0 D1269 is same D size but metrics contradict exact s0 product:**
valid s0 D1269 R2 +.5040916578584707,R_phi +.8742346341164211,R_J
+.4308456526904467,R_full+.1152005728380332 (E w1/E w5/Pod S), so E w2
R_phi is too low by .602527709959 and R2 too low by .531288258094.
Construction note says “last3 coordinates deterministic ⇒ levels16–18
C=1 phi0; stats n=15 with wt_full including+3 for nonzero syndrome
groups”; actual valid s0 has nontrivial last3 line block contributing R2
.081251211089/R_phi .152490662954, and evaluating first15 levels with
redirected +3 weights/target removes that block/creates false negative R2;
evaluator invalid. **Reject below-n18/below-n9/R2≤0/minR_phi .2717/
negative R2 claims entirely.** D_range1209–2463 agrees E w1 actual D range
(D enumeration may be okay) but R_phi/R2/RJ/Rfull unusable. Lead root
summary predates E w1 final/E w2 output and states full scan not completed;
our audit supersedes: full E w1 complete no improvement; E w2 invalid
cannot overturn. Pod S w1/w4/E w4/E w5 valid s0 and sampled values agree
E w1, not E w2.

## 4. Other workers coverage

- **E w4 partial:** only24 sampled shears (elapsed9.37s); best s0 grid
  R_phi .8742396150273071/R2 .5040916578584724; s0 grid +4.98e−6 high
  phi-grid artifact vs exact .874234634116; others R_phi1.0208–1.2032;
  note sample only, full not completed.
- **Pod S w1 targeted39:** after full D15 precompute14.35M/32.71s; best
  R_phi .8661007125505029 s[0,0,0,0,5],D1551,R2 .5135440256307668,R_J
  .41423424996320035,R_full .0008692617392740409; rank6,hitting_size
  117649,nonzero117648,bad0; s0 .8742346341164349; above record.
- **Pod S w4 independent:** sampled1454/planned1454 (wall120.92s; not full
  16807): baseline s0 D1269 R2 .5040916578584702,R_phi
  .8742346341164233; best_R_phi .8661007125504838 s[0,0,0,0,2],D1551,R2
  .51354402563073; best_R2 .4598486049205146 s[2,2,0,0,0],D1287,R_phi
  .9243335343449184; below_n12_record False,
  below_prior_n18_D141_K6min False,Rphi_le0 False; sampled structured not
  exhaustive.
- **Pod S w2 broad:** n15 D141 shears2401 re-eval best R_phi
  .721743971149 s0; n18 baselines K6star .89744788666,K6bestR2
  .89667535838,two_lines .874234634102 (all>record .8593656); random40
  twists per baseline best at Φ0, no improvement.
- **Pod S w3 probe anomaly:** s0 reports D2383,Z0.0 yet same R2/R_phi as
  valid s0 D1269,Z5.836946568; D/Z fields clearly inconsistent/overcount
  bug (impossible Z0 with weights); metrics match valid product; cite
  metrics only, not D/Z. Neighbors/random R_phi>1.0; no improvement.

## 5. Verdict / carried

No new n18 R_phi minimum; record .8593655822982713 unchanged; no R_phi≤0;
no R_phi below n9 .429682791149/n12 .569253308209/n15 .7217439711627711.
Full E w1 scan16807 complete wall101.71s: best R_phi .866100712550482
s00005 D1551 >record by .00673513; equals n12 D141opt⊕n6min product; best
R2 .45984860492051194 s22000 D1287,R_phi .9243335343449175,R_J
.38510202530710425,R_full .048114763230082236 positive — new lower
positive n18 R2 vs prior .522902975303, not negative; none negative
R2/R_phi≤0/R_phi<record. D range1209–2463; E w3 Dmin1269 discrepancy.
E w2 claims invalid evaluator artifacts rejected. E w5 PTC PASS4/4
verifies K15 record,n18 s0 product,n18 record; E w4 partial24/Pod S w1
targeted39/Pod S w4 sampled1454 agree no improvement. No proof/global/
all-n/Θ counterexample; corridor unchanged; α(C7⁴)=108 never upper.

Carried: n18 record .8593655822982713,R2 .522902975303; new n18 positive R2
low .4598486049205 (still positive); n15 new record .7217439711627711;
n12 D141 .569253308209; n9 .429682791149; n6 .296847404346; n3H
.152490662954; R2 negative n12 records −.098152577055 D149 DP order,
R_phi+.643255619926; swap6,11 −.0916543,R_phi+.631184; R2 positivity
refuted finite n12; R_phi actual tested positive but unproved; R_phi≥R2≥RJ.
Original E w2 n18 twist artifacts invalid; E w1 full no improvement.
Phase51 n15 record valid; Phase50 shear scan D141 unchanged; Phase49
finite-type four support shapes observed closed,30 probability patterns/75
transitions, formal negative cycles abstract/non-realizable; Phase48
continuous C1 vertex no drop; Phase47 D141 DP new R_phi record; Phase46 R2
positivity refuted; Phase45 P5 structural min H×p2 R2 .392719957157/R_phi
.584176013899,invalid w1 npy discarded,no P5 LP vertex; Phase44 semigroup
matched R2 but n12 non-product refuted; n9 b indecomposable/sheared; no KKT
proof; Phase42 P4 corrected gaussian/sparse R2 .948095/.904328,R_phi
1.160974/1.118162;E w4 raw .215/.412 falsified missing u; Phase41 no P6 LP
vertex;known n6 corrected; Phase40 general n21 improvements vs seed only;
Phase39 covering expected uncovered703.0674689; Phase38 mixtures positive/
far above n9; phase33 late G3 cert R2≥.006262318627345616>0 local only;
Phase32–26 findings carried; α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase52.json`, `outputs/phase52_claim_audit.json`,
`outputs/n18shear_phase52_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
