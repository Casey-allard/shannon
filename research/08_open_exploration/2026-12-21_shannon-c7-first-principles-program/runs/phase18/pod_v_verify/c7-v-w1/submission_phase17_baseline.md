# c7-v-w1 — Phase-17 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 17. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-122. **Write scope:** only
`runs/phase17/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase16_baseline.md`, `submission_phase16_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. R_J intermediate and induction claims

Own `scripts/audit_induction_phase17.py` → `outputs/induction_phase17_audit.json`.
`R_J:=Σ_i −ln(E C_i)−nΛln(1/s)`; per-level Jensen `−ln(E C_i)≤E[−ln C_i]`
gives valid **R_J≤R2≤Rφ≤H−L** and R_rep≤R2. Own values from own Phase14
E C_i and Phase16 R2/Rrep:
p1 R_J+.20499990,R2 .26396303,Rφ .32795693; p2 +.23469653/.31146875/.43168535;
p1² +.40999981/.52792605/.65591386; p1³ +.61499971/.79188908/.98387080;
p1⊗p2 +.43969643/.57543177/.75964228; H u1 **+.08125121** (R2=.08125121,
Rφ=.15249066); H s=.6 +.16662106/.16662106/.19729846; uniform n1/n2/n3
+.70359941/+1.40719882/+2.11079823 (R2 same; Rφ .73993289/+1.47986578/
+2.21979867). R_J≤R2 all own rows. R_J not ordered vs R_rep (p2 .23469653
<.25355816; p* .25273393>.22822529). Pod E w2: 53 points any_RJ≤0 false,
any R2/Rφ/Rrep≤0 false, all_RJ≤R2 true, min R_J+.0812512111 at H u1.
**No induction proof:** per-level δ_i negative at H i=1,2 (−.150012 each),
S62/S65 i=2 (−.00838/−.01279); pointwise/coordinatewise positivity fails;
slicing induction/prefix potential unproved; no KKT/global potential; no
uniform Λ bound. No negative R_J/R2/Rφ/Rrep found. R_full full-row-collision
candidate (w1) empirically ≤R2 all rows but not guaranteed/not E[Z]; no
replacement for R_rep/R2/Rφ.

## 2. n6 non-product optimization

Pod S w3 exact sparse evaluations (u1): H×H baseline Rφ **.304981325907**,
R2 **.162502422177**, target .900074094011,support2401. Nonproduct:
0.5H×H+0.5(H_g⊗H_h), g=h=(1,0,0) or(1,1,1): Rφ **1.20124595**,R2
**1.02918985**; 0.5H×H+0.5(H_dir124⊗H_dir124): Rφ **1.08657318**,R2
**.91678990**. All above baseline; none≤0; sample not exhaustive.
w2 H×H vs Q×H: t=.1 Rφ.570841594,R2.353864347; t=.5 Rφ.955649959,R2
.781305696; t=.5 Q×Q Rφ1.086573181,R2.916789898; all above baseline.
w4 structure: H×H vertex; affine dim102024,W6 rank15625,support2401,outside
115248; product tangent436, nonproduct101588. Explicit p_outer uniform on
H6=ker(1,2,3,1,2,3) support16807 feasible constant W6p. Rφ first variation
along generic nonproduct feasible directions **+∞**: deterministic levels
i=1,2,4,5 C_i=1−a_i t+O(t²), φ(1−ε)~(ε/2)ln(2/ε) derivative→∞; no finite
derivative/Hessian at H×H. R2 deterministic levels −C_i′(0)≥0; nondeterministic
levels i=0,3 open; full n6 Hessian not computed; product ray slopes positive
(~19.616 Rφ/~5.122 R2 additive). No descending first-order direction found;
no global/local proof or counterexample; H×H remains best known.

## 3. Carried

Phase15 support bound H(Y|X)≥EL refuted at exact global H×H n6 (EL2.196965>
EH1.488143; Sgap1.296891>gap.588069); Sgap empirical only. m4 Q_H² best225,
no code≥226; **225≤α(Q_H²)≤299** (θ²299.548039152,θ′=θ no improvement;
rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness
proof. α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,1122=14,1113=15,
1112=15; deg68∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108 never upper;
Phase12 n2 LB1/16 invalid/correct0; Phase11 lower .0908519569864053 valid
separately; CE/Fourier refutations carried; no new Θ bound.

## 4. Receipts

`outputs/selftest_phase17.json`, `outputs/phase17_claim_audit.json`,
`outputs/induction_phase17_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
