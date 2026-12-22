# c7-v-w1 — Phase-50 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 50. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-220. **Write scope:** only
`runs/phase50/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase49_baseline.md, submission_phase49_baseline.md.

## Verdict

**No new n12 R_phi minimum; no R_phi≤0; no R_phi below n9 `.429682791149`,
below previous n12 record `.5692533082091198`, or below global n3 H
`.152490662954`/n6 `.296847404346`; no new R2 negative record; no complete
Θ(C7)/H−L proof or counterexample.** Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108
never upper** (authority108–112,Lean114). Broad 343-shear scans reproduce
known values only. **Best R_phi over five bases×343 shears plus new C1 scan
is `.5821734541027812`** (n9bestRphi s[0,0,0],D123; canonical new C1 same;
E w4 C1 `.582177696097` slight φ-grid diff +4.24e−6), still **ABOVE D141
record `.5692533082091198` by ~.012920145893** and above n9. Best shear R2
`.04042893361482536` at n9bestgap s[3,5,5],D149 — known Phase44 D149 witness,
not new, far above negative R2 record−.098152577055. Pod S w1 screened2405
shears/2400 unique n9 bases16.92s,top first known n9bestRphi .429682791149;
no lower. D141 local:288 edits rankokall,hitting104,no improving R_phi;66
swaps identity; sign flip invariant;greedy none;best .569253308209;random
order200 minR_phi .593746 worse. No shear/order/minimum counterexample or
proof. Own `scripts/audit_shear_phase50.py` →
`outputs/shear_phase50_audit.json`.

## 1. Shear parametrization (E w3)

K12={(v,φ(v)):v∈K9}+{(0,tL)},L=(1,2,3); φ∈Hom(K9,F7^3)7^9 choices
collapse to343 syndrome-shift classes on D3=L⊥∩{0,±1}^3={0,±v3},
v3=(1,1,6);K9 hitting+L hitting ⇒ any linear φ rank4 hitting. C1 D
histogram over343:min119 s[3,5,0],max169 s[0,0,3],values119–169,
Z≈3.241831803465; no monotonic D→R_phi bound;order changes sequential
metrics not D/invariants;shear and order independent (D141 record is
order-optimized not new D). No lower bound/global exhaustiveness proof.
Shear labels differ across implementations for same value/D.

## 2. E w2 complete 1715-shear scan (five bases×343,6.45s)

- min_R_phi **.5821734541027812** n9bestRphi s[0,0,0],D123,
  R2 .3427026987401356,R_J .28388078422632246,R_full .0341067685680958.
- min_R2 **.04042893361482536** n9bestgap s[3,5,5],D149,
  R_phi .6619989804046229,R_J−.003234735523702348,
  R_full−.06503595227842807 — known Phase44 D149 witness,not new.
- min_R_J−.0032347355 D149;min_R_full−.2528337022854421 n9bestRphi
  s[0,2,6],D169.
- `below_n9_Rphi:False`,`improve_n12_Rphi_best:False`,`any_Rphi_le_0:False`.
- Per-base best: n9bestR2 .6167566463601095 s[1,6,6],D157; n9bestRphi
  .5821734541027812 s000,D123; n9orbit6 .6256674549006438 s002,D143;
  n9orbit5 .6250419828141256 s002,D121; n9bestgap .6090599090370326
  s544,D151. D ranges[117,169],[119,169],[117,175],[99,169],[99,163].
- Order swaps:best_R_phi .5821734541027812 identity;best_R2
  .08592059200642055 n9orbit5 order swap(7,8),R_phi .6633348755;no order
  improves R_phi.

## 3. E w4 scans five prior bases + new C1 (each343)

Best R_phi: n9bestR2 .6167566463601095 s[1,6,6];n9bestRphi
.5821734541027817 s000;n9orbit6 .6256674549006442 s002;n9orbit5
.6250419828141256 s005;n9bestgap .6090599090370326 s233;new C1
.5821776960971645 s000,D123. Targets n9 .429682791149,n12record
.569253308209;all>.58217>record;no below/nonpositive. C1 .582177696097
vs canonical .582173454103 differs +4.24e−6 φ-grid/interpolation,far
from target/record;not drop. s labels differ from E w5 for some bases
(n9bestRphi Ew4 s000 vs Ew5 s[5,4,1];n9orbit5 Ew4 s005 vs Ew2 s002;same
values).

## 4. E w5 PTC and Pod S

- **E w5 PTC PASS:** independently D141 record rank4/hitbad0,D141,
  R_phi .5692533082091229,R2 .34158923568116917,R_J .2683432305131328,
  R_full−.047301849339272284; scans343 each five bases,
  hitting_bad_at_minRphi0; min_R_phi n9C1 .582173454102787 s000,D123;
  n9bestR2 .616756646360118 s[5,4,1],D157;n9orbit6 .62566745490066
  s002,D143;n9orbit5 .625041982814131 s002,D121;n9bestgap
  .6090599090370405 s[1,6,3],D151;no below-n9/broken record.
- **Pod S w1:** screened2405(unique2400)n9 hitting bases16.92s;top40 first
  known n9bestRphi .429682791149131,D41;known n9bestR2
  .006290758767/.516431574789,D39;no new lower n9 base; screening not
  exhaustive all n9 planes;no below n9.
- **Pod S w2 local D141:**288 edits rankok288,hitting104;best_R_phi remains
  .5692533081966134(float diff1.25e−11),best_R2 .3279016816290796 D125 edit
  R_phi .647266196618>record;greedy none;66 swaps identity;sign flip col0
  invariant diff0;target .569253308208,no_Rphi_below_target True,
  no_Rphi_nonpositive True;gaps family(b)D141 shear not run there/no new
  SLSQP.
- **Pod S w3 structure:** D141 identity R_phi .5738991436263476,R2
  .3485998723510422;perm order R_phi .5692533082091198,R2
  .3415892356811647,RJ.2683432305131248,Rfull−.047301849339272284,
  Ea3.812281431596304,target2.2449099777066657;D141,Z3.241831803464918,
  hist{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4};random
  order200 minRphi .593746462179 worse,minR2 .255109459276,maxRphi
  .922275059199;rankK4,rank_first9 4,rank_last3 3,MI/ln7=3,MI5.837730447;
  gap identity .225299271,perm .227664073. No new min.

## 5. Verdict/carried

No new n12 Rphi minimum/no Rphi≤0/counterexample/proof. Corridor unchanged;
α(C7⁴)=108 never upper. Best shear Rphi .582173454103>record
.569253308209;best shear R2 .040428933615 known D149 not new;no below
n9/n3H/n6;no new R2 witness;no global/exhaustive-over-all-planes or order
proof;no Θ bound. Shear labels differ across workers same value/D;C1 minor
φ-grid diff4.24e−6 not drop.

Carried: n12 Rphi record .569253308209(D141 DP order),R2 .341589235681;
n12 prior .573899143626;n9 Rphi .429682791149,R2 .006290758767;n6 Rphi
.296847404346;n3H Rphi .152490662954;R2 negative record−.098152577055 D149
DP order with Rphi+.643255619926;swap6,11−.0916543,Rphi+.631184;R2
positivity refuted finite n12;Rphi actual tested positive but unproved;
Rphi≥R2≥RJ. Phase49 finite-type:four support shapes observed closed,30
probability patterns/75 transitions,formal negative cycles abstract/
non-realizable,n15 current lowest .726389806580 omitted by E w1/w2/w5.
Phase48 continuous C1 vertex no drop;Phase47 D141 DP new Rphi record;Phase46
R2 positivity refuted;Phase45 P5 structural min H×p2 R2 .392719957157/Rphi
.584176013899,invalid w1 npy discarded,no P5 LP vertex;Phase44 semigroup
matched R2 but n12 non-product refuted;n9 b indecomposable/sheared;no KKT
proof;Phase42 P4 corrected gaussian/sparse R2 .948095/.904328,Rphi
1.160974/1.118162;E w4 raw .215/.412 falsified missing u;Phase41 no P6 LP
vertex;known n6 corrected;Phase40 general n21 improvements vs seed only;
Phase39 covering expected uncovered703.0674689;Phase38 mixtures positive/
far above n9;phase33 late G3 cert R2≥.006262318627345616>0 local only;
Phase32–26 findings carried;α(C7⁴)=108 never upper;no new Θ bound.

## Receipts

`outputs/selftest_phase50.json`, `outputs/phase50_claim_audit.json`,
`outputs/shear_phase50_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
