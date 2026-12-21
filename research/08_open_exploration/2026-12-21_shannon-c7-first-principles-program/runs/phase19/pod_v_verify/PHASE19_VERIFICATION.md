# PHASE19_VERIFICATION — Pod V independent audit (Phase 19 / goal round 18)

**Campaign:** research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/ · **Phase:** 19 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-128` (`solve-p19-v`)

All Phase-19 Pod V writes under `runs/phase19/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

## 0. Bottom line

**Any complete proof of Shannon capacity of C7 in Phase-19 material? NO.** Certified corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

### Bellman contraction
- **V≡1 uniform pointwise contraction REFUTED at positive-probability prefixes.** M_i(u)=E_q[C_{i+1}C_{i+2}C_{i+3}|u], C_j=Σq_j², target T=exp(−3Λln(1/s)−3c), c=.027083737; worst ratio **1.640223812936**. p1³ at positive-prob triple x2=x3=x4=5: C=1 each product1, weight .02738429>0, 7/125 prefixes >1 (prob .1591). p1 n1 max ratio 1.640223812936 (max C=1 over positive-prob x=5, weight .301417; own root ratio1.164128); p1⁴/p1⁶ 1.640224; p1⊗p2 1.358701; p*1.322986; S20 1.174041; S62 1.403641; S65 1.418697; p2 two-step1.152098; p1²1.390813; p2²1.327009; S20²1.302272;p1²⊗p2 1.505307. Weighted mean M≤1 everywhere; no negative M.
- **H u1 and H×H n6 SATURATE exactly ratio1** at every tested prefix (H all49 roots; H×H all24010 prefixes), not violation. Hdef s=.6 .918173; uniform n3 .131395 pass.
- **C-path/K-path:** ∏C/T exceeds many including p1³1.64022,p1×p2 1.48765,p2 1.26144,p*1.32299,S62 1.40364,S65 1.41870,S20 1.20894, nonproduct n6 0.8H×H+0.2H2×H2 (H2=ker((1,2,4)·x)) 1.74768. Path probabilities ∏q_j/T exceed even at H/H×H (H1.26776,H×H1.60722,Hdef1.20261,nonproduct2.54648) but max path≠expected bound; root expectation=C_full/T=1 saturation at H×H.
- **No R_full≤0/R_rep≤0/cycle/path violating R_full found.** H×H block product exactly1 saturation; p1³ repeated block ratio1.640>1 per block but expected/root ratio .586403^m→0, R_full=m*.615>0; nonproduct n6 worst C-path1.74768 still R_full=.11489899>0 (C_full=.26667963,Λ=.34156475); all tested R_full positive min H .08125121. **V≡1 failure is not a counterexample to averaged R_rep/R_full/TRMI/Theta.**
- **A/B OPERATOR CORRECTION:** T_A iterating C_j gives E_q[∏C_j]=E[Z]≤ρ^n, controlling R_rep route, NOT C_full; T_B using path probabilities q_j(Y_j) gives C_full and R_full. Roots coincide H/uniform/p1^k/H×H but differ p2 EZ .617499500 vs Cfull .612973525; p1⊗p2 .438262418/.435050164; S62,S65,p*,S20. Brief “C_j triples⇒C_full” misattributed; C route still sufficient via R_rep if proved.
- **No state-dependent V/ρ certificate found; arbitrary potential route is circular/equivalent:** canonical W_A(π)=E[∏_{j>i}C_j|π] eigenvalue1 under T_A; W_B(π)=E[∏_{j>i}q_j(Y_j)|π] eigenvalue1 under T_B; scaled V=W/ρ^(n−i) gives TV=ρ³V exactly. Any positive super-solution TV≤ρ³V terminal V≥1 iterates to product≤V(root)ρ^n; root≤1 exactly target. Bellman LP/SOS with arbitrary V is not an independent shortcut; existence open. No explicit V/ρ/LP/SOS certificate; no uniform/global proof; no R_full/R_rep counterexample; no Theta(C7) bound.

### Polynomial/SOS/tangent cubic
- **Correct tangent cubic Q_{C0}≤m²R_full valid:** −ln C≥1−lnC0−C/C0 gives R_full≥L_{C0}=1−lnC0−C_full/C0−target=Q_{C0}/m². Correct `Q_{C0}=m²(1−lnC0)−(1/C0)Σ_{x,y}p_xp_y²W_xy²−m ln(1/u1)Σ_{x,y}p_xp_yW_xy a(x,y)`, a=#{i:|x_i−y_i|=1}, m=θ^{−3} (n6 m6=m²); m²target=m ln(1/u1)Σp_xp_yW a. Assigned formula with (m²/C0)Σ and missing m is mis-normalized; w4/w1 corrected; w2 README stale formula while code/numerics normalized. Q cubic nonhomogeneous/nonconvex; equality at C0=C_full(p); tangent gap ln(C/C0)+1−C/C0≥0.
- At C0=1: H Q/m²=−.037884229785 negative (R1 fails); at C0=C_H=.587847 Q/m²=+.081251211089=R_full. Negative Q at wrong C0 does not refute R_full.
- **C0*≈.4048817487–.40488177 is maximin over five known (intersection [.4029088457,.4058243663]) and gives positive margin on ALL SIX known benchmarks:** H +.00222474, p_outer +.00222481, uniform6 Q/m²=+.03989162 (C_full=.0022876848,target1.8586183573), H×H+.15059173, uniform3+.85671841, p1³+.60757070. C0=C_H/Cstar fail uniform6/p_outer only; **known n6 benchmarks do NOT refute fixed-C0 tangent**; earlier “no universal C0 across n6” was wrong and corrected.
- **No analytic universal C0 / global proof over all P_n/P6.** **NO SOS/MOMENT SDP CERTIFICATE BUILT** (Pod S w2 explicit: no PSD matrices, no SDP objective/gap, no proof; dense degree-2 Gram in343 vars ~59,340 monomials before symmetry/affine elimination; symmetry reduction incomplete; positivity multipliers missing). No rigorous interval B&B/dual global lower bound; exact pointwise intervals and finite scans only. w2 finite values best minimax C0=.588,min tangent LB .08125117731055 at H;30 random P3 vertices C_full .2982–.3570,R_full .4514–.5757; mixtures positive. w3 best single C0=.404881769889,min sampled Q=.00222476113348; w1/w4 scans P3 vertices/mixtures/cosets Q≥0 at C0_H;30 random vertices min .319363; no P3 Q<0/no R_full≤0/no below-H; SLSQP tiny negative p slack not feasible. No polynomial identity/SOS/PSD/dual/exact rational positivity certificate; no uniform proof; no Theta(C7) bound.
- **Carried unchanged:** R_full/R_J/R2/Rphi valid positive all tested H min .0812512111,H×H .16250242=2H; R_full/R2 nonordered; w5 raw abstract witness4.439 invalid unnormalized, w2 normalized example R_full1.01614>R2.93996; R_J/R_full direct search no feasible≤0/below-H; n6 outer p_outer R_J2.239112264/R_full2.184750498 above H×H; dense n6 outer R_J not computed. Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no Phase19 update; Pod A/L/T absent); α(Q_H²)=21 oldQ3 exact finite; m4 Phase13 alpha valid (five exact,0112∈{14,15}); α(C7⁴)=108 NOT exact/never upper (authority108–112,Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower `.0908519569864053` valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; true entropy gap/weak TRMI/collision/PZ open/unrefuted. **No θ-tightness/Θ(C7) bound; NO complete proof.**

**Ledger: 29 entries, 0 solution claims** = 6 lead-curated + w2 7 + w3 5 + w4 7 + w5 4 (w1 audits in `P19-W1-REPRO`). Classes `VALID_FRAGMENT=13`, `REFUTED=8`, `CONDITIONAL=2`, `PRIOR_ART=2`, `OVERCLAIM=2`, `OPEN=1`, `OTHER=1`. Phase19 dirs Pod E/S/V; Pod A phase19 absent; Pod E root PHASE19_RESULTS.md/json present; Pod S root complete; all five worker submissions present/integrated (w2 final7 arrived18:07); no Pod V pycache.

## 1. Corrections register
- V≡1 pointwise contraction refuted at positive-prob prefixes; H/H×H ratio1 saturation; failure only kills V≡1 pointwise, not averaged R_rep/R_full/TRMI/Theta. w3 “V=1 root works all n3 candidates” refers averaged root values; pointwise fails p1³ x=(5,5,5). n<3 conventions differ: bl=min gives p1 n1 1.179327,p2 1.152098 (fail); padded3 gives p1 root1.164128,p2 .9436 pass; both valid conventions, don't mix; 3-step n≥3 unaffected.
- A/B operator correction (C-tower→R_rep/E[Z]; path-probability tower→C_full/R_full); canonical potentials eigenvalue1, scaled equality, arbitrary super-solution equivalent target.
- Tangent cubic normalization correction; Q≤m²R_full valid, equality C0=C_full; H C0=1 negative tangent not R_full failure.
- C0* maximin passes all six known benchmarks incl uniform6/p_outer; known points do not refute fixed-C0 tangent; no global/P_n proof; no SOS certificate.
- No SOS/PSD/Gram/dual certificate; no interval B&B/global bound; finite scans only; Q cubic nonhomogeneous/nonconvex; p_x≥0 essential.
- Carried Phase15/16 refutations retained; no108 upper; no new Q_H² claims.

## 2. Worker inventory (Phase 19)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 111 files README/submission/scripts/outputs; manifest `2c064565…` 107 files; ALL_PHASE19_SELFTESTS_PASSED, PHASE19_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | V≡1 fails pointwise; no V/ρ certificate; Q valid/no SOS/global; no proof |
| **c7-v-w2** | 7 candidates, README/submission/scripts/outputs, Pod E snapshot | V≡1 fails pointwise; A/B distinction; canonical W harmonic equivalence; no R_full counterexample; no uniform proof/no actual SOS or polynomial certificate in Pod E; no proof |
| **c7-v-w3** | 5 candidates, README/submission/scripts/outputs | V≡1 refuted pointwise; canonical eigenvalue1 equivalence; Q finite only/no SOS/global; no proof |
| **c7-v-w4** | 7 candidates, README/submission/scripts/outputs | V≡1 refuted; canonical potentials equivalence; tangent cubic finite-only/no SOS; no proof |
| **c7-v-w5** | 4 candidates, README/submission/scripts/outputs | Independent Bellman/tangent checks; A/B correction; C0* covers all six known benchmarks; prior art/hygiene; no proof |

all five worker submissions integrated (w2 final7 arrived18:07). No Pod V `__pycache__`/`.pyc` remained.
