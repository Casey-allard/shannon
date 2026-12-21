# c7-v-w1 — Phase-22 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 22. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-136. **Write scope:** only
`runs/phase22/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase21_baseline.md`, `submission_phase21_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. R_J values, searches, Taylor/moment bounds

Own `scripts/audit_rj_q_phase22.py` → `outputs/rj_q_phase22_audit.json`.
Own R_J from own Phase14 E C_i: p1 .20499990,p2 .23469653,p1² .40999981,
p1³ .61499971,p1⊗p2 .43969643,H u1 **.08125121**,H s=.6 .16662106,
uniform n1/n2/n3 .70359941/1.40719882/2.11079823,H×H .16250242. Min H;
no negative/below-H. Wider Pod E w2:449 points any_RJ≤0 false,below_H
false,min H; min n2 .1921703(s=.6),n3 H,n6 .5149663. Pod E w1 SLSQP n2
min +.09461820 (below p2 .2347 but >H; per n .04731>H .02708), n3 H;
products positive H×H .16250242,H³ .24375363,p1⁴ .81999961,p2² .46939306,
S20² .38677742,p2³ .70408959,p1⁵ 1.02499952,p1⁶ 1.22999942,p1²⊗p2
.64469634,p1²⊗p2² .87939287,H⊗p1 .28625111,H⊗p2 .31594779. w5 PTC PASS
independent evaluator within3e-6; no negative.
**Taylor/moment correction:** z_i=1−E C_i; valid mean series
`J_K=Σ_iΣ_{k≤K}z_i^k/k−target≤R_J`. R1=J1 linear fails H/H×H:
−.037884229785/−.075768459570. Mean-quadratic `B2=Σ_i(z_i+z_i²/2)−target`
positive all 16 rows,min H **+.0470507426**,H×H .094101485,Hdef .113497399,
p1 .194528442,p2 .226114669,p* .249404615,S62 .204982353; own B2≤R_J all
own rows,B2>0 all. Higher mean truncations K3 .070388,K4 .077602 at H,
tail .03420. **K2=B2+½ΣVar(C_i) is lower bound on R2 only, NOT R_J.**
Own check from w4 moments: K2>R_J at **12/16 rows**, e.g. p1 .22021687>
.20499990;p2 .26564849>.23469653;p1³ .66065062>.61499971;S62 .25064383>
.21074461;p* .30160893>.25273391;p1⊗p2 .48586537>.43969643;S20 .22788256>
.19338871. K2≤R2 all rows; K2≤R_J only when Var=0 (H,Hdef,uniform,
H×H). w5/w4 flag w3's `K2≤R_J` false. No proof B2>0 or R_J>0 uniformly;
needs mean collision/KKT/higher moments; variance proves R2 not R_J.
No negative R_J/B2/K2 counterexample.

## 2. Q tangent cubic and certificate/search status

Q_C0=1−lnC0−C_full/C0−target≤R_full valid. Tested Q>0,min H
**.002224761133**; p_outer n6 .002224811229, H×H .150591719,uniform3
.856718409,p1⊗p2 .463269207,p1³ .607570697. Pod S w1 134 LP vertices min
H .00222473747(support49,max .5569);100 mixtures min H; H-ray min
.00242973; best valid SLSQP near H .002224737436 has p_min −1.12e−13
numeric not counterexample; diverged −7e31 invalid; negative_found false.
Pod S w3 extreme faces:8 hyperplanes/coset family min H .002224761;n6
products .150591719;random LP vertices .40565;reweighted .38060;200
low-point mixtures .0562974 all above H; no Q<0/below-H. Pod S w2
hyperplane lines:19608 projective lines,29 signed-perm orbits,8 allowed;
all 8 patterns C_full>0,R_full>0,L>0; min p_outer K=(1,2,3,1,2,3)
.002224811/R_full2.184750498; max L .455370; H×H→p_outer ray R_full
.1625→2.1848,L positive;780 products positive. w4 8 line patterns exact,
p_outer ties H at C0*, no negative.
Phase21 Handelman carried correction: full586 degree≤3 orbit-sum sampled
LP numerically infeasible with rounded Farkas (q·y−.00122398<0,minAᵀy
+1.184e−9), but float error bounds εq≈1.13e−5,εA≈1.09e−11,||y||₁≈108 are
comparable to margins; signs not rigorously preserved. Only numeric
obstruction at samples; no exact/invariant pointwise proof,no global Q≥0
proof,no Q<0 counterexample. 41-var restricted LP used non-P3 points
(p≥0 failed) ⇒ not evidence; lead M300 solver Unknown/timeout no verified
dual. No SOS/Handelman/dual certificate.

## 3. Carried

R_full valid≤H−L, not ordered vsR2 generally; R_J≤R2≤Rφ≤H−L; R_rep≤R2.
Corrected Phase20 mixture C_full=.199885639488,R_full=.403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V=1 fails p1 prefixes;
finite-DAG harmonic potential equivalence only; roots≤1 at cH (H/H×H
saturation1); no universal V/ρ proof. Support bound refuted at H×H n6
(EL2.196965>EH1.488143;Sgap1.296891>gap.588069). m4 Q_H² best225,no code
≥226; **225≤α(Q_H²)≤299** (θ²299.548039152,θ′=θ no improvement;rowfibre
LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness proof.
α(Q_H²)=21; Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2
LB1/16 invalid/correct0; Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried; no new Θ bound.

## 4. Receipts

`outputs/selftest_phase22.json`, `outputs/phase22_claim_audit.json`,
`outputs/rj_q_phase22_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
