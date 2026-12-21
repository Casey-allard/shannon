# c7-v-w1 — Phase-16 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 16. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-119. **Write scope:** only
`runs/phase16/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase15_baseline.md`, `submission_phase15_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Jensen collapse R_rep and E[Z] identity

Own `scripts/audit_rrep_phase16.py` → `outputs/rrep_phase16_audit.json`.
Definitions: q_i prefix conditionals, C_i=Σq_i², Z=∏_iC_i,
R_rep=−ln E_q[Z]−nΛln(1/s); Jensen R_rep≤R2≤Rφ≤H−L valid.
Own prefix-DP values match pilot:
| point | E Z actual | candidate | R_rep | R2 | R2−R_rep |
|---|---:|---:|---:|---:|---:|
| p1 n1 u1 | .709737283 | .709737283 | +.20499990 | .26396303 | .05896312 |
| p2 n2 u1 | .617499500 | .612973525 | +.25355816 | .31146875 | .05791058 |
| p1² n2 u1 | .503727011 | .503727011 | +.40999981 | .52792605 | .11792625 |
| p1³ n3 u1 | .357513840 | .357513840 | +.61499971 | .79188908 | .17688937 |
| p1⊗p2 n3 u1 | .438262418 | .435050164 | +.45855807 | .57543177 | .11687371 |
| H n3 u1 | .587847183 | .587847183 | **+.08125121** | .08125121 | 0 |
| H n3 s=.6 | .533160638 | .533160638 | +.16662106 | .16662106 | 0 |
| uniform n1/n2/n3 | .362993941/.131764601/.047829752 | same | +.70359941/+1.40719882/+2.11079823 | same | 0 |
| H×H n6 u1 | .345564310 | .345564310 | +.16250242 | .16250242 | 0 |
**Identity `E Z=m^{-2}Σp_xp_y²W_xy²` FALSE:** p2 candidate−actual=
−.004525975445 (~.74% below actual); p1⊗p2 diff −.003212253517. Holds n1,
p1 powers, H u1/s=.6, uniform n1–3, H×H; candidate=E[Σ_yK_x(y)²] full-row
collision, not E[∏C_i]; failures actual>candidate, so −ln(candidate)−target
overestimates R_rep and is not a valid substitute. Pod E w2 identity fails
43/51; holds only 8 listed; w4 fails 11/22 rows; w5 PTC independently confirms
p2 failure and pilot values.
**Actual R_rep positive all tested, no R_rep≤0:** w2 51 points
any_R_rep_le_0 false; w4 22 rows no negative; w1/w5 products positive; min
known +.0812512111 at H u1 (c=.02708374); H×H=.16250242 additive; p1² etc
additive; no uniform proof of R_rep≥c n; no certified counterexample. If
uniform R_rep≥c n proved ⇒ R2≥R_rep and H−L≥R2 ⇒ conditional Θ<θ via
Phase-7; unproved. R2/Rφ unproved uniformly likewise.

## 2. R_phi optimization / new inequalities / support

Pod S: best_Rphi remains H n3 u1 **+.152490662954**, best_R2 H
**+.081251211089**; 80 random u1 face/LP vertices Rφ ~.85+ (>H), 134
mixtures best H; n2 120 samples best Rφ .47951126/R2 .37948578; n6
8-hyperplane mixtures best Rφ1.177788; SLSQP converges to H
(.152490663/R2 .0812512111); local convex mixtures increase both (ΔRφ
+.006392→+.388695); sparse mixture Rφ .15888,.19843,.31914 > baseline; no
Rφ≤0/lower minimum counterexample; H local min along tested directions only,
no global proof (n6 nullspace not exhausted). Rφ/R2 valid lower bounds on
true gap; true gap/TRMI open/unrefuted.
Phase15 support-size bound remains REFUTED: H(Y|X)≥E[L(a)] false at exact
global H×H n6 u1 (EL2.196965>EH1.488143; Sgap1.296891>gap.588069); Sgap
empirical only; no uniform Λ proof; no new support/simple inequality in
Phase16.

## 3. Carried

m4 Q_H² best verified product225; no code≥226; 225≤α≤299 (θ²=299.548039152,
θ′=θ no improvement; rowfibre LP321.5625/MILP dual320 weaker); no
α≥260/290/300 claim; no θ-tightness proof. α(Q_H²)=21 exact; Phase13 exact
m4 α:1123=15,0123=14,1122=14,1113=15,1112=15; deg68∈{14,15}; nontight
0113=14,0012=10. α(C7⁴)=108 never upper; authority108≤112,Lean114. Phase12
n2 LB1/16 invalid/correct0; Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried; no new Θ bound.

## 4. Receipts

`outputs/selftest_phase16.json`, `outputs/phase16_claim_audit.json`,
`outputs/rrep_phase16_audit.json`, `outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.
