# c7-v-w1 — Phase-26 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 26 (goal round 25),
shared task-148, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase26/pod_v_verify/c7-v-w1/`; phase0–25 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase25_baseline.md`, `submission_phase25_baseline.md`;
phase25 hash baseline `outputs/phase25_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-26 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Universal X-slice superadditivity R_J(p)≥Σ_a w_a R_J(p_a) is FALSE for
arbitrary p — independently verified. Arbitrary non-face n2 p can have
R_J<0 and R2<0 under the defined joint q; this is not a face/positivity
counterexample (R_J/R2≤H−L remain valid). Iteration gives no all-n linear
gap; no equality/minimizer in P_n; no global proof.**
* **Convention audit / retraction of my own interim:** defined
  `q(x,y)=p_xp_yW_xy/m` is normalized over (x,y); its X-marginal is
  `q_x=p_x(Wp)_x/m=p_x r_x`, not p_x. Conditional Y|X=x is
  `K_x/r_x=(p_yW_xy/(Wp)_x)`. E w3 `evaluate2` uses weights p_x*rowmass=r_x
  and conditionals K/r_x — **CORRECT**; my first re-eval using X~p was wrong
  and is retracted. Own independent joint-q evaluator now matches E w3
  exactly to displayed precision on all checked points (and matches face p2
  known EC [.73972228778,.85066665261],target .22851885826,R_J
  .234696531457,R2 .311468746068).
* **Verified E w3 counterexamples to universal superadditivity**
  (`outputs/superadditivity_counterexample_audit.json`,
  `scripts/audit_superadditivity_phase26.py` →
  `outputs/superadditivity_phase26_audit.json`):
  | point | R_J | R2 | weighted slice R_J | Δ |
  |---|---:|---:|---:|---:|
  | worst random n2 | +.034102872781 | +.048371043637 | .085318774291 | **−.051215901510** |
  | worst_sparse n2 | +.230551524257 | +.320810696189 | .310792177994 | **−.080240653737** |
  | worst_negative_RJ n2 | **−.001532297949** | **−.001340994582** | 1.789645e−6 | **−.001534087594** |
  `worst` EC [.97722902,.94070519],target .05005684,m .39038555;
  `worst_sparse` EC [.89448229,.71391164],target .21795472,m .37076091;
  `worst_negative_RJ` EC [.97662785,.99999964],target .02518227,m .81209349.
  Its n1 slices are ~0 to .0001506 (one −8.4e−43 numerical zero), none
  genuinely negative; E w3 n1 random min ~−2.2e−15. Negative n2 R_J/R2 arises
  from superadditivity failure with nonnegative n1 slices, not a negative
  1D slice. `R_J/R2≤H−L` remain valid for arbitrary p (H−L can still be
  positive); no face/P_n positivity counterexample.
* **Pod S lead/w1 reported violations NOT reproduced:** own joint-q
  evaluation of saved `lead_violation_example.json` p gives R_J=.264281240825,
  weighted slice .230114398882, Δ=**+.034166841943** (reported
  .1917530157/.2404295734/−.0486765577); w1 best_p n2 gives R_J
  .409866426992, weighted .354754872329, Δ=**+.055111554663** (reported
  min_D −.0909493224). Pod S `surplus_lib.py` weights appear inconsistent
  (mixing p_x/r_x with unnormalized row mass without /m). Their negative-D
  examples/counts are suspect/unverified; **E w3 examples above are
  independently reproduced and sufficient**. Do not use Pod S w1/lead Δ
  magnitudes to quantify violation.
* **Iteration / equality:** E w4 slice iteration: face points min surplus
  +.05198555 (S62); random n4 dense surplus **−.0101339** (negative), 6
  negative surpluses; iteration does not yield an all-n linear c n gap; no
  uniform amortized potential. Pod S w2 equality families: independent
  crystals have R_J=R2=target=0 ⇒ D=0 (trivial equality), product
  crystal⊗rest also equality; single-slice equality distributions have
  R_J>0,D=0 but large face residual. **No equality crystal lies in P_n:**
  rigorous support-face residual lower bounds .009148 (n2)/.0029187 (n3),
  sampled crystal residuals .060 n2/.0129 n3; tradeoff D vs residual shows
  no D→0 at residual0; crystals are not P_n minimizers. Pod S w3 quantifies
  exclusion; no global equality characterization proof. Pod S w2
  diff-first-slices negative D not relied on (same suspect evaluator);
  E w3 true negative D examples suffice.
* **No counterexample to positive face bounds:** known face R_J/B2/R2/R_phi
  values H .0812512111, p2 .2346965315, etc remain positive; arbitrary
  non-face negative R_J/R2 does not contradict valid bounds. No all-n proof;
  no linear gap; no equality D=0 on P_n.

**Carried (unchanged):** Phase25 P2 higher-degree certificates absent:
orbit counts d0..6 [1,1,10,73,808,7639,67224], cumulative
[1,2,12,85,893,8532,75756]; d5 LP no output at snapshot; module-level2 SOS
strict extension 17426 vars/2925 constraints/Aaug nnz764070 SCS killed at
120s timeout no status/objective/Gram/eigs/residual/cert/Farkas; known
d3/d4 Handelman and level1 SOS numeric infeasible only; d5/d6 ranks unknown;
w3 corrected arrays identity/poly eval max1.79e−13, Hessian negative
definite evidence only; no higher-degree or exact/dual certificate.
All-n slicing Phase25: product/uniform/p1^k slices face; p2,H,H×H,S62,S65,
p*,S20 slices nonface; H slices line uniforms excess .05200517,R_J≈0;
H×H slices gap .0812512111; p2 avg slice R_J .12048187 positive; all tested
amortized gaps positive but no induction/compensation proof; w5 PTC PASS.
Corrected P2 values vertex .159996678354<p2 .161684456312<p1²
.384305579362<uniform .959181065323 all positive; Phase24 level1 SOS
CLARABEL/SCS numeric infeasible no cert; B1 positive wider samples min
.170320517586(w2)/.171582642(w4)/.172510703(w1 own-verified), no B1≤0, p2
still sampled min B2/R_J .226114669/.234696531; Phase23 vertex t65 Q
.159996678<p2 .161684456,R_full .226431399<p2 .260914676 but its R_J
.282407662,B2 .257748344>p2. Phase21 Handelman full586 numeric only;
Phase22 K2 correction (K2 bounds R2 only). R_full valid ≤H−L, not ordered
vs R2 generally; corrected mixture C_full=.199885639488,R_full=.403201620267/
per n .067200270>c_H; prior .11489899/.01914983 retracted. V≡1 fails p1
prefixes; finite-DAG harmonic equivalence only; roots≤1 at c_H (H/H×H
saturation1); no universal V/ρ proof. Support-size bound `H(Y|X)≥E L(a)`
refuted at global H×H n6 (EL=2.196964795>EH=1.488143365; Sgap=1.296890701>
gap .588069271), empirical only. m4 Q_H² best verified product225; no
code≥226; **225≤α(Q_H²)≤299** (θ²=299.548039152,θ′=θ no Schrijver
improvement;rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 or
θ-tightness proof. α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,
1122=14,1113=15,1112=15; deg68(0112)∈{14,15}; nontight0113=14,0012=10.
α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16 invalid/correct LB0
(Phase11 lower .0908519569864053 valid separately); CE/Fourier refutations
carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase25_baseline.md, submission.md,
│   submission_phase25_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase26.py, audit_phase26_claims.py,
│           audit_superadditivity_phase26.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase26.json/txt, phase26_claim_audit.json/txt,
    superadditivity_phase26_audit.json/txt,
    superadditivity_counterexample_audit.json,
    superadditivity_leads_audit.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase25_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Joint-q convention
confirmed; E w3 correct; own evaluator matches. Universal X-slice
superadditivity FALSE: worst n2 Δ−.0512159; worst_sparse −.08024065;
worst_negative_RJ R_J−.001532298/R2−.001340995 with n1 slices ~≥0. Pod S
lead/w1 reported violations not reproduced (Δ positive +.03417/+.05511);
suspect evaluator. Iteration fails (E w4 random n4 surplus −.0101339);
equality only crystals/product/slice families not in P_n (residual rigorous
bounds .009148/.0029187; no D→0 at residual0); no global equality proof.
Face positivity unrefuted; no all-n proof/linear gap. Carried higher-degree
P2 no certificates; level1/d3/d4 numeric only; B1/vertex/K2/Phase21
Handelman numeric-only; harmonic Bellman only; corrected mixture
.40320162; support bound refuted; m4 Q_H² best225/225≤α≤299; α(Q_H²)=21;
α(C7⁴)=108 never upper; corridor unchanged.
