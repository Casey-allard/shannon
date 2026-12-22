# c7-v-w1 — Phase-51 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 51. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-223. **Write scope:** only
`runs/phase51/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase50_baseline.md, submission_phase50_baseline.md.

## Verdict

**NEW VALID n15 R_phi record `.7217439711627711`**: D141 optimized-order
K12 ⊕ hitting line L=(1,2,3), direct product, **D423, rank5, hitting16806
bad0**, beating old n15 `.726389806580` by `.004645835417` — but still far
**above n9 `.429682791149`**, above n12 D141 `.569253308209`, n6
`.296847404346` and n3 H `.152490662954`; R_phi positive. **n18 record
`.8593655822982713` unchanged**; no verified twist beats it. **No R_phi≤0;
no below-n9; no global/all-n proof; no Θ(C7) counterexample.** Corridor
unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`;
**α(C7⁴)=108 never upper** (authority108–112,Lean114).

**E w2 original 01_extend_scan n15 shear/n18 twist improvements invalid
artifacts:** D enumeration restricted to product D12/D9 sets, missing
non-product cosets/nonzero syndromes; n15 shear weights omitted d3 weight.
Original file present at interim snapshot but withdrawn/removed by final
audit and superseded by 02_fixed_scan; reject improved_n15_record True/
improved_n18_record True. Fixed scan n15 product_new_record D423 .721744
correct and flags improved False; its summary n15_product 1.40299/D2355
and shear best1.648 contradict its own product_new_record/E w1/Pod S w4/
E w5, so cite only product_new_record/negative flags/n18 D range with
caution. No new n18 record. Own `scripts/audit_extension_phase51.py` →
`outputs/extension_phase51_audit.json`.

## 1. New n15 record — own additive cross-check + E w5 PTC

K15_opt=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],
[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]].
Own cross-check from already own-verified factors: D141 optimized R2
.3415892356811647,R_phi .5692533082091193,R_J .26834323051313147,
R_full−.047301849339272284; line L=(1,2,3) R2 .0812512110886575,R_phi
.152490662954,R_J .08125121108865235,R_full .08125121108865258.
Contiguous sums R2 .4228404467698222,R_phi .72174397116312,R_J
.3495944416017838,R_full .0339493617493857, matching E w5/lead ~e−13.
E w5 PTC **PASS4/4** n15.optimized_D141_line_record True: rank5,pivots
[0,1,2,5,12],bad0/16806,D423,Z4.349988393135242,Ea4.576529394707505,
target2.694947024712384,**R2 .42284044676981924,R_phi .7217439711627711,
R_J .349594441601782,R_full .03394936174938**. Lead/E w1 product/E w2
product_new_record/Pod S w4 agree .72174397116277. Old record E w5
n15.record_verified identity-order D141⊕line D423,R2 .429851083439697,
R_phi .726389806580,R_J .3534536905726,R_full .033949361749381. New lower
by .004645835417 because n12 factor optimized order .569253 vs identity
.573899; still >n9/n12/n6/n3 and >0. Legitimate tensor product order, not
non-product/twist. E w4 `.721748952837` +4.98e−6 high φ-grid (w5 flags),
R2 matches; use canonical .721743971163. Pod S w3 split_s0 D625 vs
canonical D423 unverified D discrepancy; metrics same; canonical D423
corroborated. E w5 conclusion stray “RJ .36136?” typo; actual RJ field
.349594441601782 correct.

## 2. n15 shears / other lines — no further improvement

- **E w1:** all2401 D141 shears rankfail0,hitfail0,feasible2401,wall24.14s;
  best R_phi s[0,0,0,0] D423 **.7217439711627729**,R2 .42284044676982147,
  R_J .3495944416017971,R_full .03394936174938135; best R2
  .3785973938318654 at s[5,5,0,0],D429,R_phi .7718428713912684,
  R_J .3038508142184626,R_full−.0331364478585714 positive. HminusL
  removed from shear rows due prefix-H weighting bug; R2/R_phi/RJ/Rfull
  exact.
- **Pod S w4:** line(1,2,3) all2401 shears + other7 hitting lines×343
  s4=0 samples wall92.32s; best_global R_phi .7217439711627707,D423,
  R2 .42284044676981836,R_J .3495944416017709,R_full .033949361749381346;
  best R2 .3785973938318623 D429,R_phi .7718428713912666 (w4 s[2,2,0,0]
  equivalent w3/w1 s[5,5,0,0]); other7 lines best R_phi same
  .7217439711627707; below_record0.569253 False,Rphi_le0 False.
- **Pod S w3:** neighbors24 s±1 all R_phi>.8998; random120 minR_phi
  .771842871391 s[5,5,0,0],D429,minR2 .3785973938318623; ranks split K15
  rank5/rankA12 4/rankB3 1/MI0 s=0; shear s≠0 example rankA4,rankB3 2,MI1,
  parent rank5. No shear/line below s=0 product; new record is product
  itself; no n15 R2 negative; no below n9/≤0.
- **E w4:** direct R_phi .721748952837,R2 .42284044676981836,D423; 48
  shear samples,60 perms; best R2 perm38 .348874124929,R_phi .8332487;
  none lower than direct; all hitting; n18 not evaluated.

## 3. n18 unchanged; original twist artifacts rejected

- **E w5 n18 record verified:** n9C1² rank6,bad0/117648,D1681,
  Z5.836946568352741,Ea5.802575716507419,target3.4169198565520036,
  R2 .5229029753029795,**R_phi .8593655822982713,R_J .4052591462752897,
  R_full−.09428888504111566.**
- **E w2 original 01 twists invalid:** D41/R_phi .429682791149 (n9 base)
  and D141/R_phi .569253308209 (n12 base), improved_n18_record True;
  loop restricted dA,dB to D9×D9/D12×D6 and missed general box offsets with
  nonzero syndromes; actual twists D2233–2463 in fixed scan. File
  withdrawn/removed.
- **E w2 02_fixed_scan:** improved_n18_record False; valid_twists_C1_C1
  count60,D_range[2233,2463],best R_phi1.2961604004454266>record .8593656,
  best R2 .7609686369>0. Its summary n15_product1.40299/D2355 inconsistent
  with product_new_record; cite cautiously.
- **Pod S w2 independent n18 D141⊕K6:** direct K6min D1551 R_phi
  .8661007125431222,R2 .5135440256307731,R_J .4142342499632097,
  R_full .000869261739274 > n18 record .8593656; K6star
  .897447886660,R2 .372336343656,R_J .247945110553; K6bestR2
  .896675358382,R2 .363544667907,R_J .256774. 90 random twists/234 evals
  best R_phi remains direct .8661007125431222,best R2 .42607559575840437
  positive at R_phi .9476429176202599; rank6,hitting True,bad0,hill0; no
  below target .569253/≤0. Earlier raw 01_twists.json truncated/invalid at
  snapshot; 02_summary valid. Coverage K6min only; no D141 underlying n9
  all343 shears; no two-lines/H3² twists; no n18 order/local permutations
  beyond Φ search.
- E w3 theory: any twist K18=(K1|M;0|K2) of hitting blocks preserves
  hitting/rank; full-box D non-product; R_phi nonadditive may lower/raise;
  no proof beat record/n9/zero. No genuine n18 improvement.

## 4. Verdict/carried

New valid n15 R_phi record .7217439711627711 beats old .726389806580 by
.004645835417 but remains positive/far above n9 .429682791149 and above
n12 D141 .569253,n6 .296847404346,n3H .152490662954; not below n9/new
global/n12. E w1 all2401 D141 shears no improvement over product; best R2
.378597 positive. Pod S w4 all2401 line123 shears+other lines no
improvement; no below record/n9/≤0. n18 record .8593655822982713 unchanged;
no verified twist beats; original E w2 n18/n15 shear improvements invalid
artifacts; Pod S w2 D141⊕K6 direct/twists no improvement. No R_phi≤0/no
below-n9/no global/all-n proof/no Θ counterexample; corridor unchanged;
α(C7⁴)=108 never upper.

Carried: n12 R_phi record .569253308209,R2 .341589235681; n12 prior
.573899143626; n9 R_phi .429682791149,R2 .006290758767; n6 R_phi
.296847404346; n3H R_phi .152490662954; n15 new record .721743971163
(was .726389806580); n18 record .859365582298; R2 negative record
−.098152577055 D149 DP order,R_phi+.643255619926; swap6,11 −.0916543,
R_phi+.631184; R2 positivity refuted finite n12; R_phi actual tested
positive but unproved; R_phi≥R2≥RJ. Phase50 shear scan D141 unchanged;
Phase49 finite-type four support shapes observed closed,30 probability
patterns/75 transitions,formal negative cycles abstract/non-realizable.
Phase48 continuous C1 vertex no drop; Phase47 D141 DP new R_phi record;
Phase46 R2 positivity refuted; Phase45 P5 structural min H×p2 R2
.392719957157/R_phi .584176013899,invalid w1 npy discarded,no P5 LP
vertex; Phase44 semigroup matched R2 but n12 non-product refuted;n9 b
indecomposable/sheared;no KKT proof; Phase42 P4 corrected gaussian/sparse
R2 .948095/.904328,R_phi1.160974/1.118162;E w4 raw .215/.412 falsified
missing u; Phase41 no P6 LP vertex;known n6 corrected; Phase40 general n21
improvements vs seed only; Phase39 covering expected uncovered703.0674689;
Phase38 mixtures positive/far above n9; phase33 late G3 cert
R2≥.006262318627345616>0 local only; Phase32–26 findings carried;
α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase51.json`, `outputs/phase51_claim_audit.json`,
`outputs/extension_phase51_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
