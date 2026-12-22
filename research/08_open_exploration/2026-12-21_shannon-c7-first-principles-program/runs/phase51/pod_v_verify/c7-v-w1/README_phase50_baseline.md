# c7-v-w1 — Phase-50 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 50 (goal round 49), shared
task-220, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase50/pod_v_verify/c7-v-w1/`; phase0–49 and other pod dirs read-only.
Pinned env as assigned. Baseline docs `README_phase49_baseline.md`,
`submission_phase49_baseline.md`; phase49 hash baseline
`outputs/phase49_hashes_baseline.json`.

## Answer

**No new n12 R_phi minimum; no R_phi≤0; no R_phi below n9 `.429682791149`,
below previous n12 record `.5692533082091198`, or below global n3 H
`.152490662954`/n6 `.296847404346`; no new R2 negative record; no complete
Θ(C7)/H−L proof or counterexample.** Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108
never upper** (authority108–112,Lean114).

Broad 343-shear scans reproduce known values only. **Best R_phi over five
bases×343 shears plus new C1 scan is `.5821734541027812`** (n9bestRphi base
s[0,0,0],D123; new C1 scan same canonical value; E w4 C1 reports
`.582177696097` due φ-grid difference 4.24e−6) — still **ABOVE D141 record
`.5692533082091198` by ~.012920145893** and above n9 `.429682791149`. Best
shear R2 `.04042893361482536` at n9bestgap s[3,5,5],D149 (the Phase44 D149
non-product witness; not new and far above negative R2 record−.098152577055).
Pod S w1 screened2405 shears/2400 unique n9 bases16.92s; top40_R_phi first
is known n9bestRphi `.429682791149`; no new lower n9 base. D141 local:
288 single-entry edits rankok all,104 hitting, no improving R_phi;66 swaps
identity best; sign flip invariant; greedy none; best remains
`.569253308209`. Random order200 minR_phi `.593746462179` worse. No
shear/order/minimum counterexample or proof.

Own code/receipts: `scripts/audit_shear_phase50.py` →
`outputs/shear_phase50_audit.json`.

## 1. Shear parametrization (E w3 theory)

K12={(v,φ(v)):v∈K9}+{(0,tL)}, L=(1,2,3); general
φ∈Hom(K9,F7^3) has7^9 choices but D/R depend only on restriction to
D3=L⊥∩{0,±1}^3={0,±v3}, v3=(1,1,6), i.e. on φ(v3)∈F7^3 →7^3=343
syndrome-shift classes. First block K9 hitting ⇒ any nonzero v hits in
first9 coordinates; v=0 part tL hits because every nonzero multiple of
L=(1,2,3) is in{3,4}^3; any linear φ gives rank4 hitting K12. C1 D-size
histogram over343: min119 at s[3,5,0],max169 at s[0,0,3], values119–169;
Z≈3.241831803465; no monotonic D→R_phi bound; order changes sequential
metrics not D/invariants; shear and order independent levers (D141 record
is order-optimized, not a new D). Parametrization consistent with scans; no
lower bound/global exhaustiveness proof. Shear labels differ between
implementations for same value/D.

## 2. E w2 complete 1715-shear scan (five bases×343,6.45s)

- min_R_phi **.5821734541027812** at n9bestRphi s[0,0,0],D123,
  R2 .3427026987401356,R_J .28388078422632246,R_full .0341067685680958.
- min_R2 **.04042893361482536** at n9bestgap s[3,5,5],D149,
  R_phi .6619989804046229,R_J−.003234735523702348,
  R_full−.06503595227842807 — known Phase44 D149 non-product witness, not
  new; far above negative R2 record−.098152577055.
- min_R_J−.0032347355 D149; min_R_full−.2528337022854421 at n9bestRphi
  s[0,2,6],D169.
- `below_n9_Rphi:False`,`improve_n12_Rphi_best:False`,`any_Rphi_le_0:False`.
- Per-base best R_phi: n9bestR2 .6167566463601095 s[1,6,6],D157;
  n9bestRphi .5821734541027812 s[0,0,0],D123; n9orbit6split
  .6256674549006438 s[0,0,2],D143; n9orbit5split .6250419828141256
  s[0,0,2],D121; n9bestgap .6090599090370326 s[5,4,4],D151.
  D ranges [117,169],[119,169],[117,175],[99,169],[99,163].
- Order single-swaps: best_R_phi_over_orders .5821734541027812 identity on
  n9bestRphi; best_R2_over_orders .08592059200642055 on n9orbit5split
  order swap(7,8) (R_phi .6633348755); no order improves R_phi.

## 3. E w4 scans same five prior bases + new C1 (each343)

Best R_phi: n9bestR2 .6167566463601095 s[1,6,6]; n9bestRphi
.5821734541027817 s[0,0,0]; n9orbit6split .6256674549006442 s[0,0,2];
n9orbit5split .6250419828141256 s[0,0,5]; n9bestgap .6090599090370326
s[2,3,3]; new C1 .5821776960971645 s[0,0,0],D123. Targets n9 .429682791149,
n12record .569253308209. All best >.58217>record .569253; no below/
nonpositive. C1 .582177696097 vs E w2/E w5 canonical .582173454103 differs
+4.24e−6 (φ-grid/interpolation), far from target/record; not a drop. Shear
s labels differ from E w5 for some bases (n9bestRphi E w4 s[0,0,0] vs
E w5 s[5,4,1]; n9orbit5 E w4 s[0,0,5] vs E w2 s[0,0,2]; same values).

## 4. E w5 PTC and Pod S results

- **E w5 PTC PASS:** independently D141 record rank4/hitbad0,D141,
  R_phi .5692533082091229,R2 .34158923568116917,R_J .2683432305131328,
  R_full−.047301849339272284; scans343 each five bases,
  hitting_bad_at_minRphi0; min_R_phi n9C1 .582173454102787 s[0,0,0]D123;
  n9bestR2 .616756646360118 s[5,4,1]D157; n9orbit6 .62566745490066
  s[0,0,2]D143; n9orbit5 .625041982814131 s[0,0,2]D121; n9bestgap
  .6090599090370405 s[1,6,3]D151; no below-n9/broken record.
- **Pod S w1:** screened2405 (unique2400) n9 hitting bases16.92s; top40
  first known n9bestRphi .429682791149131,D41; known n9bestR2
  .006290758767/.516431574789,D39; no new lower n9 base. Screening
  heuristic/not exhaustive all n9 planes; no below n9.
- **Pod S w2 local D141:**288 single-entry edits rankok288,hitting104;
  best_R_phi remains .5692533081966134 (float diff1.25e−11 from record),
  best_R2 .3279016816290796 at D125 edit R_phi .647266196618 >record;
  greedy none;66 swaps best identity; sign flip col0 invariant diff0;
  target .569253308208,`no_Rphi_below_target True`,
  `no_Rphi_nonpositive True`. Coverage gaps: family(b) D141 n9-base343
  shear scan not run there; no new SLSQP.
- **Pod S w3 structure:** D141 identity R_phi .5738991436263476,
  R2 .3485998723510422; perm order R_phi .5692533082091198,
  R2 .3415892356811647,R_J .2683432305131248,R_full−.047301849339272284,
  Ea3.812281431596304,target2.2449099777066657; D141,
  Z3.241831803464918,hist{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,
  11:14,12:4}; random order200 minR_phi .593746462179 (perm
  [1,0,11,8,2,4,5,6,7,10,3,9]) worse, minR2 .255109459276,
  maxRphi .922275059199; rankK4,rank_first9 4,rank_last3 3,MI/ln7=3,
  MI5.837730447; gap R_phi−R2 identity .225299271,perm .227664073.
  No new min.

## 5. Verdict / carried

No new n12 R_phi minimum and no R_phi≤0/counterexample/proof. Corridor
unchanged; α(C7⁴)=108 never upper. Best shear R_phi .582173454103
(>record .569253308209); best shear R2 .040428933615 (known D149, not new);
no below n9/n3H/n6; no new R2 witness; no global/exhaustive-over-all-planes
or order proof; no Θ bound. Shear parameter labels differ across workers
for same value/D; C1 minor φ-grid difference4.24e−6 not a drop.

Carried: n12 R_phi record .569253308209 (D141 DP order),R2 .341589235681;
n12 prior .573899143626; n9 R_phi .429682791149,R2 .006290758767; n6 R_phi
.296847404346; n3H R_phi .152490662954; R2 negative record
−.098152577055 D149 DP order with R_phi+.643255619926; swap6,11 −.0916543
R_phi+.631184; R2 positivity refuted finite n12; R_phi actual tested
positive but unproved; R_phi≥R2≥RJ. Phase49 finite-type: four support
shapes observed closed,30 probability patterns/75 transitions, formal
negative cycles abstract/non-realizable, n15 current lowest .726389806580
omitted by E w1/w2/w5. Phase48 continuous C1 vertex no drop; Phase47 D141
DP new R_phi record; Phase46 R2 positivity refuted; Phase45 P5 structural
min H×p2 R2 .392719957157/R_phi .584176013899,invalid w1 npy discarded,no
P5 LP vertex; Phase44 semigroup matched R2 but n12 non-product refuted;n9 b
indecomposable/sheared;no KKT proof; Phase42 P4 corrected gaussian/sparse
R2 .948095/.904328,R_phi1.160974/1.118162;E w4 raw .215/.412 falsified
missing u; Phase41 no P6 LP vertex;known n6 corrected; Phase40 general n21
improvements vs seed only; Phase39 covering expected uncovered703.0674689;
Phase38 mixtures positive/far above n9; phase33 late G3 cert
R2≥.006262318627345616>0 local only; Phase32–26 findings carried;
α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase50.json`, `outputs/phase50_claim_audit.json`,
`outputs/shear_phase50_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
