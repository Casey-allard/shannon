# Pod S — PHASE 41 RESULTS (task-192, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase41/pod_s_spectral/`. **Status:** Phase-41 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** generate P6 face vertices (random LP objectives or structured) and
local/random mixtures; evaluate R2/Rphi; seek lower/counterexample.

**VERDICT: NO drop below n6 minima and NO counterexample found; NO random-
objective P6 vertex was actually returned within the LP time limits.** P6
matrix verified: **A=Wsel^{⊗6} shape15625×117649, nnz11,390,625, rank15625**
(local B5 rank5), RHS θ^-6 1; build0.43s. Known n6 crystals feasible:
p≥0,sum1,A p residual max7.6e−19. w1/w2/w4/w3/w5 all confirm known baselines
and flag lead's `.030747107975/.296847404346` pairs K* R2 with different-orbit
Rphi minimum, not one crystal. **True n6 minima remain separate: R2
.021955432225421 (orbit5 R2-min, Rphi there .327422050195); Rphi
.296847404341358 (different orbit, R2 there .171954789950).** Known values:
K* R2 .030747107975,Rphi .328194578473,RJ−.020398119960,Rfull .048171111079,D11;
leadK R2 .190253473026,Rphi .328820050559,D13. LP attempts: w2 Gaussian
objective HiGHS status1 **Time limit reached** at27.77s (nit2284, no primal
vertex); w1 02_lp_vertices first random objectives still running at wrap
(>2min, no output JSON); **0 LP vertices evaluated**. Local/coset mixture
scans (w4): 336 single-coset tests each for orbit5_R2min,Rphi_min,K* plus
random q56 each for orbit5/Rphi_min — **all best at baseline delta0; no R2/Rphi
improvement**; distinct-K mixture script still running/no output at wrap.
w3 proves all n6 crystals are vertices of full P6 and generic random objective
a.s. returns support15625 vertices, not crystals. So Phase41 finds no lower
values/counterexample; the central LP-vertex sampling task is BLOCKED by HiGHS
solve cost (15625 equalities,11.4M nnz) rather than a negative mathematical
result. All numeric float64; no exact/interval cert; no all-n proof.

---

## 1. P6 matrix/setup and known baselines (w1 face_setup; w2 same)
A=Wsel^{⊗6}, Wsel=first5 rows of W1 rank5; A shape(15625,117649), nnz
11,390,625; rank A=5^6=15625 (tensor rank theorem; local B5 rank5); m=θ^-6=
.0007498995261957689; b_norm.093737440774; uniform residual max6.3e−18,sum1.
Known crystals (support2401,sum1,face residual7.589e−19):
- K* rows [[0,2,3,1,1,0],[1,5,3,2,0,2]]: R2 .0307471079749526,Rphi
  .328194578472776,RJ−.020398119959794,Rfull .048171111078503,D11.
- n6 R2-min orbit5 rows [[0,1,0,1,2,3],[1,2,2,0,5,3]]: R2 .021955432225414,
  Rphi .327422050195015,RJ−.011568915343397,Rfull .048171111078503,D11.
- leadK rows [[1,1,2,4,6,4],[5,3,2,1,5,6]]: R2 .190253473026103,Rphi
  .328820050559223,RJ .105648766899426,Rfull−.065347000818158,D13.
- Rphi_min orbit1 rows from w4 `01_n6_coset.json`: R2 .171954789950,Rphi
  .296847404341308,RJ .145891019450067,Rfull .048171111078503,D11.
w3/w4/w5 correction: lead baseline .030747108/.296847404 mixes K* R2 with
different-orbit Rphi-min, not one crystal.

## 2. w1/w2 LP vertex attempts (no vertex returned)
- **w1** `02_lp_vertices.py`: random Gaussian then sparse1000 objectives,
  linprog(method='highs',time_limit90,presolveTrue). Process still running at
  wrap (>2min CPU); no `02_lp_vertices.json` written at report time; no LP
  vertex metrics claimed. `01_face_setup.json/log` valid (setup above).
- **w2** `01_p6_setup_lp.py`: independently built same A (build0.46s,nnz
  11.39M), validated known crystals feasible. One Gaussian objective with
  time_limit25: **status=1, success=False, "Time limit reached. (HiGHS Status13:
  model_status Time limit reached; primal_status Infeasible)"**, nit2284,
  seconds27.77. **No vertex returned; 0 vertices evaluated; no targeted
  LP-vertex mixtures done.** `01_p6_setup_lp.json`, `02_summary.json`
  document obstruction. README/submission present.
Thus no random-objective LP vertex R2/Rphi value exists from w2/w1 at wrap;
full LP feasible but expensive/degenerate (15625 equalities,117649 vars,
11.4M nnz).

## 3. w4 local/coset arbitrary-P6 mixture scans
`01_n6_coset.json`: evaluator for arbitrary P6 p (row conditional over D6
offsets, weights u1^wt, target, sequential EC) validated on baselines above.
**Single-coset scans (mix (1−ε)? coset neighbors) 336 tests each:** orbit5_R2min
best R2 .021955432225420 (delta0),best Rphi .327422050195 (delta0); Rphimin_scan
best R2 .171954789950 (delta0),best Rphi .296847404341358 (delta0); Kstar best
R2 .030747107974951 (delta0),best Rphi .328194578472768 (delta0). **No
improvement.** **Random q scans 56 each:** orbit5_R2min best baseline
.021955432225420/.327422050195; Rphimin_scan best baseline
.171954789950/.296847404341. All baseline best; no R2/Rphi lower on coset
mixtures tested. `02_mix_diffK.py` distinct-K arbitrary-P6 mixtures was still
running at wrap; no output saved; no mixture values claimed. README/submission
fallback.

## 4. w3 P6 theory (complete)
P6={p≥0:W6p=θ^-6 1}; W6 rank5^6=15625,N=117649,kernel dim102024,sum implied;
generic nondegenerate vertex support≤15625; crystals support2401 degenerate.
**All n6 uniform K⊥ crystals are vertices of full P6:** if q supported on
H=K⊥ with W6q=0, Fourier support zero eigen modes; q supported H⇒qhat
constant on K-cosets; qhat(0)=0⇒zero on zero coset; K+P6=F7^6 checked
exhaustively all7 orbit reps (cosets hit2401/2401,hitting bad0); GL2/signs/
perms preserve, exhaustive 7-orbit classification⇒every n6 crystal vertex.
Random-objective LP maximizes c·p; generic c selects nondegenerate vertex
support15625, not crystal; crystal optimal iff ∃y=W6λ with y_j=c_j on H and
c_j≤y_j off H (normal cone cut by115248 inequalities) ⇒ random Gaussian hits
crystal normal cone only tiny solid angle. Mixtures/KKT: P6 convex; nonlinear
R2/Rphi can dip in principle (Phase37/38 n9 mixtures showed humps only); no
convexity theorem; adjacent-vertex ratio test; no all-n proof; known separate
minima .021955/.296847.

## 5. w5 audit/status
w5 early audit pass:false,audit_complete:false,core_checks_pass:true; recorded
known baselines and flagged lead pairing correction; no Phase41 worker outputs
at audit time. Outputs appeared later; re-audit requested; w5 final status in
w5 outputs at wrap (not confirmed pass here). No LP vertex to audit; local
coset scans no improvement; theory qualitative. w1 setup valid; w2 docs
present; w3 docs present; w4 fallback docs; w1/w4 long runs left running at
wrap. All float64; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no
drop below n6 minima; no finite-only Θ claim.

## 6. Files
`PHASE41_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_LP_setup/`,
`w2_vertex_sampling/`, `w3_P6_theory/`, `w4_local_mixtures/`,
`w5_phase41_audit/`.
