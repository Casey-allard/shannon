# c7-v-w1 — Phase-23 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 23. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-139. **Write scope:** only
`runs/phase23/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase22_baseline.md`, `submission_phase22_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. n2 P2 exact polynomial/SOS/Handelman claims

Own `scripts/audit_n2_sos_rj_phase23.py` →
`outputs/n2_sos_rj_phase23_audit.json`. P2: N49,rank W2=25,affine dim24,
symmetry group order392; orbit counts deg0..3 **[1,1,10,73]=85**; raw
monomials deg2 1225,deg3 20825 match C(50,2),C(51,3).
**n2 Handelman degree≤3 orbit-sum LP** (w1): 85 cols,M_train300,M_test120,
rank12,sv24.6845/3.09e−18; HiGHS **infeasible status2**; Farkas
min bᵀy=**−.1651191083<0**,min Aᵀy=−3.64e−17(numeric0),||y||₂17.1534,
max constant floor t−.200826; no feasible c. Numeric sampled infeasibility
only; no exact rational/interval error certificate, no PSD/Gram/SOS matrix,
no SDP objective/gap, no global dual; cannot certify Q≥0/Q<0 globally.

**New finding: p2 NOT minimum of Q_C0* or R_full on P2.** Own regeneration
of w4 seed20261221 vertex t65 support23 valid P2 (minp0,Wp residual
1.25e−16; `outputs/p2_vertex_repro_audit.json`,p saved `p2_best_vertex.npy`):
C_full .57091727256,T .33407956250,**R_full .226431399003**,
**Q_C0* .159996678354 < p2 .161684456312**. Own sequential evaluator
(`p2_vertex_entropy_audit.json`): p2 EC[.73972228778,.85066665261],target
.22851885826,R_J .234696531457,B2 .226114669412; vertex t65 EC[.63011779241,
.85672463949],target .33407956250,**R_J .282407661995,B2 .257748343816**
both above p2. Lower Q from lower R_full, not R_J/B2; both positive. Pod S
w3 300 LP vertices minQ .1814516,300 mixtures min .1955626,SLSQP feasible
starts≥.184678; FD Hessian at p2 dim24 all negative (min−59.906,max−5.940)
nonconvex boundary; missed t65. Pod S w5 pass true; discrepancies record
w4 vertex Q below p2 and baseline corrected to w4 min vertex. No Q<0 or
R_full≤0 point found; no Q≥0 global proof/certificate.

## 2. R_J/B2 on P2

Own p2 values above. p1² R_J .4099998068,B2 .3890568830; uniform R_J
1.4071988216,B2 1.0602493856. B2=Σ(z_i+z_i²/2)−target≤R_J valid
(z=1−EC; carries Phase22 K2 correction: K2=B2+½ΣVar bounds R2 only).
Pod E w2 340 points any R_J≤0 false,any B2≤0 false,below_p2 both false;
min both p2; slopes at p2 positive min RJ1.103787,B2 1.020535. Pod E w4
150 LP vertices min both p2;100 mixtures min .559027/.504711>p2;rays>p2;
no interval/SOS cert. **No global proof R_J≥R_J(p2) or B2≥B2(p2) on
continuous P2; n2 positivity OPEN.** No R_J/B2<0 or below-p2 counterexample;
tangent Q below p2 is not R_J/B2 counterexample. No exact algebraic/SOS/
interval/Gram/PSD/dual certificate in audited outputs.

## 3. Carried

Phase21 Handelman full586 numeric infeasible only (float error comparable
margins;41var restricted used non-P3 points invalid). R_J/B2 valid sampled
positive H min .0812512111; wider449pts no negative/below-H. R_full
valid≤H−L,not ordered vsR2; corrected Phase20 mixture C_full=.199885639488,
R_full=.403201620267/per n .067200270>cH; prior .11489899/.01914983
retracted. V=1 fails p1 prefixes; finite-DAG harmonic equivalence only;
roots≤1 at cH(H/H×H saturation1); no universal V/ρ proof. Support bound
refuted at H×H n6(EL2.196965>EH1.488143;Sgap1.296891>gap.588069). m4 Q_H²
best225,no code≥226; **225≤α(Q_H²)≤299**(θ²299.548039152,θ′=θ no
improvement;rowfibre LP321.5625/MILP dual320 weaker);no α≥260/290/300 or
θ-tightness proof;α(Q_H²)=21;Phase13 exact α1123=15,0123=14,1122=14,
1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never
upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053
valid separately;CE/Fourier refutations carried;no new Θ bound.

## 4. Receipts

`outputs/selftest_phase23.json`, `outputs/phase23_claim_audit.json`,
`outputs/n2_sos_rj_phase23_audit.json`, `outputs/p2_vertex_repro_audit.json`,
`outputs/p2_vertex_entropy_audit.json`, `outputs/p2_best_vertex.npy`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
