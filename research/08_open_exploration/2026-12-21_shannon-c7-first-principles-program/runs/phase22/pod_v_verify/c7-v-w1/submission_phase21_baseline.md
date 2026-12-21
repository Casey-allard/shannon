# c7-v-w1 — Phase-21 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 21. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-133. **Write scope:** only
`runs/phase21/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase20_baseline.md`, `submission_phase20_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Handelman/SOS orbit counts and LPs

Own `scripts/audit_handelman_sos_phase21.py` →
`outputs/handelman_sos_phase21_audit.json`.
Group G=F7³⋊signed coordinate perms, order16464; raw monomials degree0..3
[1,343,58,996,6,784,540]=C(343+d−1,d); orbit counts **[1,1,20,564]=586**;
orbit-size sums match raw. Verified.
- w1 restricted41-variable degree≤3 LP (const+20 pair+1 cube+19 ordered
  offdiag; M_train300,rank21,M_test150): **infeasible** HiGHS status2;
  dual extraction failed (`dual_error` matmul 0-dim); no dual/candidate.
- w1 full586 M180 (M_test40,rank137,sv19.06/1.68e−17): **infeasible**
  status2; Farkas min bᵀy=−.0028355548<0,min Aᵀy=−1.73e−18,||y||11.826;
  no candidate.
- w2 degree2 (22 vars,39 samples): **infeasible**; Farkas q·y=−.86952696
  <0,min Mᵀy≈−3.9e−18; sample-only, says nothing degree3.
- w2 full586 M140: A saved140×586,q range[1.2514463,1.2658223],A≥0
  (min9.65e−6),rank137; LP **infeasible** status2; raw Farkas q·y=
  −.0013078849<0,min Aᵀy≈−8.7e−19. Own independent check of saved A,q and
  rounded rational y/1000 (`03_farkas_round.json`,|y|≤1):
  **q·y=−.001223983704<0,min Aᵀy=+1.184395179e−9>0**,max|y|1. This
  validates Farkas for saved numeric sampled system; **not exact rational/
  interval certificate for exact algebraic sample values** (q includes
  π/log numeric; Pod S notes caveat). It numerically rules out direct
  degree≤3 orbit-sum Handelman identity Q=Σc_o S_o,c≥0 on these samples;
  NOT proof Q<0/Q≥0, NOT higher-degree Handelman/SOS/global dual gap.
- Lead M300 full586: HiGHS status4 Unknown/primal Infeasible; unreliable,
  no candidate/verified dual. No feasible c/PSD/certificate outputs.
- w3 SLSQP: from H Q=.002224761133 success; from uniform .8567183635
  success; minp0; no Q<0/counterexample. w5 final pass:true,audit_complete:
  true,discrepancies[] (early false snapshot stale).
No SOS/Handelman certificate or global dual gap; higher-degree Handelman,
SOS/Gram, interval B&B remain open.

## 2. Bellman/R_full/R_rep and carried

No new Bellman/Rfull/Rrep counterexample Phase21; carried corrected Phase20:
mixture 0.8H×H+0.2H2×H2 C_full=.199885639488,R_full=.403201620267/per n
.067200270>cH; previous .11489899/.01914983 retracted. V=1 fails p1
positive prefixes; harmonic LP roots≤1 at cH (H/H×H saturation1); finite-DAG
equivalence only, no universal V/ρ proof. R_full valid≤H−L (not ordered vs
R2 generally); R_J≤R2≤Rφ≤H−L; sampled positive H R_J=R_full=.0812512111,
H×H=.1625024222; no uniform/global proof. Support bound refuted at H×H n6
(EL2.196965>EH1.488143;Sgap1.296891>gap.588069). m4 Q_H² best225,no code≥226;
**225≤α(Q_H²)≤299** (θ²299.548039152,θ′=θ no improvement;rowfibre
LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness proof.
α(Q_H²)=21; Phase13 exact α:1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2
LB1/16 invalid/correct0; Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried; no new Θ bound.

## 3. Receipts

`outputs/selftest_phase21.json`, `outputs/phase21_claim_audit.json`,
`outputs/handelman_sos_phase21_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
