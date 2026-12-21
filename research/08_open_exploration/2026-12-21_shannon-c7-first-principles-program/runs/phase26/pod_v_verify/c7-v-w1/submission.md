# c7-v-w1 — Phase-26 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 26. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-148. **Write scope:** only
`runs/phase26/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase25_baseline.md`, `submission_phase25_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Superadditivity/equality audit

Own `scripts/audit_superadditivity_phase26.py` →
`outputs/superadditivity_phase26_audit.json`; own counterexamples
`outputs/superadditivity_counterexample_audit.json`.
**Joint-q convention:** q=p_xp_yW_xy/m normalized over (x,y); X-marginal
q_x=p_x(Wp)_x/m=p_x r_x; conditional Y|X=K/r_x. E w3 evaluator is CORRECT;
c7-v-w1 interim bug claim retracted. Own joint-q evaluator matches E w3
exactly and matches face p2 EC[.73972228778,.85066665261],target
.22851885826,R_J .234696531457,R2 .311468746068.
| point | R_J | R2 | weighted slice R_J | Δ |
|---|---:|---:|---:|---:|
| worst random n2 | .034102872781 | .048371043637 | .085318774291 | **−.051215901510** |
| worst_sparse n2 | .230551524257 | .320810696189 | .310792177994 | **−.080240653737** |
| worst_negative_RJ n2 | **−.001532297949** | **−.001340994582** | 1.789645e−6 | **−.001534087594** |
Details: worst EC[.97722902,.94070519],target.05005684,m.39038555;
worst_sparse EC[.89448229,.71391164],target.21795472,m.37076091;
worst_negative EC[.97662785,.99999964],target.02518227,m.81209349.
n1 slices ~0 to .0001506 (one −8e−43 numeric zero); E w3 n1 random min
−2.2e−15. **Universal R_J(p)≥Σw_aR_J(p_a) FALSE; arbitrary nonface n2
R_J/R2 can be negative; R_J/R2≤H−L remain valid, no face positivity
counterexample; iteration cannot give R_J≥0 all p/linear gap.**
**Pod S lead/w1 reported violations NOT reproduced:** own joint-q on saved
lead p gives R_J .264281240825,weighted .230114398882,D **+.034166841943**
(reported .1917530157/.2404295734/−.0486765577); w1 best_p n2 gives R_J
.409866426992,weighted .354754872329,D **+.055111554663** (reported
−.0909493). Suspect surplus_lib weighting (p_x/r_x with unnormalized row
mass missing /m); their negative-D values/counts unverified. E w3 examples
above are reliable and sufficient.
**Iteration/equality:** E w4 face min surplus .05198555 S62; random n4
surplus **−.0101339** negative;6 negative surpluses; no all-n linear gap/
potential. Pod S w2: independent crystals R_J=R2=target=0 ⇒ D=0 (trivial);
product crystal⊗rest equality; single-slice equality R_J>0,D=0 with large
face residual. **No equality crystal in P_n:** rigorous support-residual
lower bounds .009148(n2)/.0029187(n3), sampled residuals .060/.0129;
tradeoff D vs residual no D→0 at residual0; crystals not P_n minimizers;
no global equality characterization proof. Pod S w2 negative different
slices not relied on (suspect evaluator); E w3 negative D examples suffice.
No counterexample to positive face R_J/B2/R2/R_phi; no all-n proof/linear
gap; no P_n equality.

## 2. Carried

Phase25 P2 higher-degree: orbit counts d0..6 [1,1,10,73,808,7639,67224],
cumulative[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS strict
extension17426 vars/2925 constraints/Aaug nnz764070 SCS killed/timeout no
status/objective/Gram/eigs/residual/cert/Farkas; d3/d4/level1 numeric
infeasible only; d5/d6 ranks unknown; Hessian concavity evidence only; no
higher-degree/exact/dual certificate. Phase25 slicing: product/uniform/p1^k
slices face;p2,H,H×H,S62,S65,p*,S20 slices nonface;H slices lines excess
.05200517,R_J≈0;H×H gap .0812512111;p2 avg slice R_J .12048187 positive;
all tested amortized gaps positive but no induction/compensation proof;w5
PASS. Corrected P2 vertex .159996678354<p2 .161684456312<p1²
.384305579362<uniform .959181065323; B1 min .170320517586(w2)/.171582642(w4)/
.172510703(w1 own-verified),no B1≤0,p2 still sampled min B2/R_J
.226114669/.234696531; Phase23 vertex t65 Q .159996678<p2 .161684456,
R_full .226431399<p2 .260914676 while R_J .282407662,B2 .257748344>p2.
Phase21 Handelman numeric only; K2 bounds R2 not R_J; corrected mixture
C_full=.199885639488,R_full=.403201620267/per n .067200270>cH; prior
.11489899/.01914983 retracted. V=1 fails p1 prefixes; finite-DAG harmonic
equivalence only; roots≤1 at cH(H/H×H saturation1); no universal V/ρ proof.
Support bound refuted at H×H n6. m4 Q_H² best225,no code≥226;
225≤α(Q_H²)≤299(θ²299.548039152,θ′=θ no improvement;rowfibre LP321.5625/
MILP dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(Q_H²)=21;
Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};
nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried;no new Θ bound.

## 3. Receipts

`outputs/selftest_phase26.json`, `outputs/phase26_claim_audit.json`,
`outputs/superadditivity_phase26_audit.json`,
`outputs/superadditivity_counterexample_audit.json`,
`outputs/superadditivity_leads_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
