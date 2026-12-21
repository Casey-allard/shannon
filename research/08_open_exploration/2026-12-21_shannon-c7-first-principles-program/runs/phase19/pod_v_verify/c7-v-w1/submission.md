# c7-v-w1 — Phase-19 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 19. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-128. **Write scope:** only
`runs/phase19/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase18_baseline.md`, `submission_phase18_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Bellman contraction

Own `scripts/audit_bellman_poly_phase19.py` → `outputs/bellman_poly_phase19_audit.json`.
rho3=exp(−3Λ_n ln(1/s)−3c), c=.027083737029551.
- H n3 u1: Λ=.254749321037,target=.450037047006, rho3=**.587847182779**;
  root M0=E[Z]=C_full=**.587847182779**, ratio1 exactly; H/H×H all prefixes
  ratio1 (V=1 saturates).
- p1 n1 u1: Λ=.234113180614,rho3=**.609672894707**; max C over
  positive-prob prefix=**1.0**, ratio **1.640223812936**. p1³/p1⁴/p1⁶ paths
  with future deterministic rows x_i=5 have three-step M=1>rho3, positive
  probability ⇒ **V=1 uniform contraction FALSE** even on p1 family.
- Pod E w2 (11 points): max_M_ratio_overall=1.640223812936; V=1 fails
  p1³(1.6402),p1⊗p2(1.3587),p2(1.1521),p*(1.3230),S20(1.1740),
  S62(1.4036),S65(1.4187); H/Hdef/H×H ≤1. Pod E w3/w4 agree.
- **A-operator correction:** `T_A` with C_j iterated gives E_q[∏C_i]=E[Z]≤ρ^n
  controlling **R_rep**, not C_full/R_full; path-probability B-operator
  `T_B` with q_j(Y_j) gives C_full and R_full. Brief's "C_j triples give
  C_full≤ρ^n" misattributed; R_rep route still valid/sufficient if proved.
- No arbitrary-V shortcut: canonical W_A=E[remaining C product], W_B=
  E[remaining path probability] are eigenvalue1 fixed points; scaled V gives
  equality contraction; normalized super-solution terminal≥1 root≤1 is
  equivalent to desired bound. No V/ρ or Bellman LP/SOS solution found;
  no uniform proof; V=1 failure not counterexample to R_rep/R_full.

## 2. Polynomial / SOS / tangent claims

Q_{C0}(p)=1−ln C0−C_full(p)/C0−target(p) ≤ R_full by ln C≤lnC0+C/C0−1,
equality C0=C_full. Own H checks: C_full=.587847183,target=.450037047;
Q(1)=**−.037884229785** (=R1 failure), Q(C_full)=**+.081251211089**=R_full.
Scaled exact Q_correct=m²(1−lnC0)−(m²/C0)B−m ln(1/s)S_a; assignment displayed
formula had normalization typo (Pod S w4/w3 flagged).
- Pod S w2: **NO SOS/moment SDP certificate obtained; no explicit PSD
  matrices, no SDP objective/gap, no proof.** Numeric only on 39 points:
  best minimax C0=.588, min tangent LB **.08125117731055** at H; random P3
  vertices C_full∈[.2982,.3570],R_full∈[.4514,.5757]; all positive.
  Dense degree-2 Gram in343 vars has59,340 monomials before affine
  elimination, not built. Negative Q at C0=1/other C0 does not refute R_full.
- Pod S w1/w3: n3 vertices/mixtures/coset lines Q≥0 at C0_H; common interval
  intersects, best C0=**.404881769889**, minimum sampled Q
  **.00222476113348**; sample-only, no B&B/global certificate, no SOS/proof.
  Pod S w5 tangent audit confirms Q≤R_full, H Q(1) negative, equality at
  C0=C_full, no discrepancy.
- No polynomial identity/SOS/PSD/dual certificate in audited materials; no
  exact rational positivity proof; no R_full/R_J/R2 negative counterexample.

## 3. Carried

R_full valid≤H−L (Phase18; not ordered vsR2 generally); R_J≤R2≤Rφ≤H−L valid;
all sampled positive min H R_J=R_full=.0812512111; no uniform/global proof.
Support-size bound refuted at global H×H n6 (EL2.196965>EH1.488143;
Sgap1.296891>gap.588069). m4 Q_H² best225,no code≥226;
**225≤α(Q_H²)≤299** (θ²299.548039152,θ′=θ no improvement;rowfibre LP321.5625/
MILP dual320 weaker); no α≥260/290/300 or θ-tightness proof. α(Q_H²)=21;
Phase13 exact α:1123=15,0123=14,1122=14,1113=15,1112=15; deg68∈{14,15};
nontight0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2 LB1/16
invalid/correct0; Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried; no new Θ bound.

## 4. Receipts

`outputs/selftest_phase19.json`, `outputs/phase19_claim_audit.json`,
`outputs/bellman_poly_phase19_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
