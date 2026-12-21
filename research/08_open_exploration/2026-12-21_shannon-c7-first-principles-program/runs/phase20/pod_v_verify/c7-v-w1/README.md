# c7-v-w1 — Phase-20 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 20 (goal round 19),
shared task-131, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase20/pod_v_verify/c7-v-w1/`; phase0–19 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase19_baseline.md`, `submission_phase19_baseline.md`;
phase19 hash baseline `outputs/phase19_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-20 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**CRITICAL PHASE-20 CORRECTION: the non-product mixture R_full/cap update is
WRONG; corrected R_full=.403201620 (per n .067200270 > c_H).**
Mixture `p=0.8 uniform(H×H)+0.2 uniform(H2×H2)`, H=ker(1,2,3),
H2=ker(1,2,4) per block; support 2401+2401 union overlap49 =4753; normalized.
Own independent recomputation (`outputs/mixture_rfull_audit.json`,
`scripts/audit_certificates_phase20.py`):
- W6 p row mass constant `m=θ^{-6}=.000749899526196` (min/max deviation
  7.6e−19), so p is feasible on the u1 face.
- **C_full = m^{-2} Σ_{x,y} p_x p_y² W_xy² (W_xy²=s^{2a}) =
  .199885639488**. μ=2.049388510089, Λ=.341564751681, target=μln(1/u1)=
  1.206808258269, **R_full=−ln C_full−target=.403201620267**, per n
  **.067200270044 > c_H=.027083737**; R_full−6c_H=+.240699198>0.
- Wrong prior values: Phase19 Pod E w2 mixture row entries appended
  `w1*w2*p6[y]` and `analyze()` multiplied by `p[y]` again ⇒ p_y²W row,
  giving C_full=.26667963/R_full=.11489899; the “new tightest per-n point /
  c_cap=.0191498317” is **retracted/unfounded**. Phase20 peer w2
  `240_mixture_rfull_check.py` then used W once instead of W²:
  C_full=.381298123, R_full=−.2426345 — a **false negative**, not a
  counterexample. Correct formula verified by constant row mass and
  direct K_x= p_yW_xy/m collision sum. H n3 u1 remains the tightest known
  per-n R_full point (.0812512111/3=.0270837370); H×H saturates .1625024222/6.
  Corrected E w1 mixture record: EZ=.1810153742,R_rep=.5023650529 (not own
  recomputed; supplied), C_full=.1998856395,R_full=.4032016203, leaves112945.
  Corrected potential roots at c_H: root_A .711868, root_B .786078 (<1).

**Bellman potentials — finite-DAG harmonic equivalence only; no universal
V/ρ certificate/proof; V≡1 fails at positive-probability prefixes.**
* Finite-DAG fact: canonical `W_A(π)=E[remaining C-product|π]`,
  `W_B(π)=E[remaining path-probability product|π]` are harmonic
  (`T_A W_A=W_A`, `T_B W_B=W_B`, eigenvalue1). `V_rho=W/ρ^{remaining}`
  gives `T V=ρ³ V` exactly, terminal V=1, root
  `e^{−R+cn}` (A: R_rep/E[Z]; B: R_full/C_full). Root≤1 iff R≥cn.
  Any nonnegative super-solution with terminal≥1/root≤1 is equivalent to
  the target bound (min possible root = product/ρ^n). Thus Bellman LP is
  an exact reformulation, not an independent shortcut.
* Current E w1 `bellman_lp.py` (after correction) gives LP min_root =
  harmonic_root and root_slack~0: p1 .8370125904, p1² .7005900764,
  p2 A .8192297677/B .8132252061, H u1 **.9999999999999976≈1**,
  p1³ .5864027146, p1⊗p2 A .6857056300/B .6806797363, uniform n3
  .1313950268, S62 .8591732202, S65 .8434432368, p* .8633163594;
  H×H n6 root≈1.0000000000002; mixture root_B .786078/root_A .711868.
  All tested roots ≤1 at c_H (up to float tolerance at H/H×H saturation).
  An earlier E w1 snapshot had the LP constraint sign reversed and returned
  spurious min_root=0 with negative root_slack; that artifact was fixed
  before final and is not a certificate. No strict universal V/root<1 or
  proof across all global minimizers found.
* E w4 `bellman_roots.json` corrected: min_Rfull_n_known is H n3 u1
  R_full .0812512111/cap .027083737; mixture_search/min_cap best λ=0 H×H
  .162502423/.02708373717; roots_gt1_cH only H×H 1.0000000178 due float
  tolerance (E w1 H root .9999999999999976). No ccap .01915 in current file.
* **E w2 `01_potential_mixture.json` is stale/internally inconsistent:**
  it lists `mix_0.8_H_H2` equal to H×H (C_full .34556431,R_full .16250242),
  not actual mixture (.199885639,.403201620), and still has
  `c_cap_old=.0191498317`; cap_search best H×H .027083737. Do not cite
  its mix value or old cap. Its stale cap explains earlier wrong LP/cap
  framing; corrected E w1/E w4 supersede it.
* V≡1 pointwise contraction false from Phase19: p1 family max M=1>
  ρ³=.609673 ratio1.6402238 at positive-prob prefix; H/H×H saturate;
  no positive-probability cycle/path making R_rep/R_full≤0 found.
  Operators differ: A (C_j collisions) controls E[Z]/R_rep, B (path
  probabilities q_j(Y_j)) controls C_full/R_full. Both valid; no proof.

**SOS / Handelman certificates — none obtained; only sampled polynomial
positivity.**
* Tangent polynomial `Q_{C0}=1−ln C0−C_full/C0−target ≤ R_full` valid,
  cubic on P3; exact normalized formula `m²(1−ln C0)−(1/C0)Σp_xp_y²W²−
  m ln(1/s)Σp_xp_yWa`; C0*=.40488175. H: C_full .587847183,target
  .450037047; Q(1)=−.03788423 (1−C/R1 failure), Q(C0=C_full)=+.08125121
  =R_full. Q_C0 at C0*= .00222474 at H positive (tangent margin, not R_full).
* Pod S w1 `02_handelman_status.json`: **NO actual symmetry-reduced
  SOS/Handelman certificate and no dual gap produced.** Group F7³⋊signed
  coordinate perms order16464; degree≤3 orbit counts [1,1,20,564] →
  586 nonnegative orbit coefficients; equality constraints (G-invariant
  polynomial coefficients in z) NOT assembled; **LP/SDP NOT RUN**, no
  PSD matrices, no solver objective/gap, no dual/separation vector. Full
  nonsymmetric degree3 Handelman basis ~6.8M monomials; 586-orbit target
  still unassembled. Numeric Q_C0*>0 on tested points only; min at H
  .00222473748; no negative; no proof/certificate.
* Pod S w2 sparse Gram: **no SOS/moment SDP solved, no PSD/rational
  certificate or separating dual direction**; sampled 39 candidates all
  L>0, min +.00222473893 at H (at assigned C0* .40488175); degree4 dense
  Gram in343 vars has 59,340 monomials / 1.76e9 dense entries; translation
  reduction only partial; SDP not run. No negative Q.
* Pod S w3: no Q<0 at C0*, min .002224761 at H/p_outer; first directional
  derivative at H +2.5146; no n6 C_full recompute for mixtures; no SDP/
  B&B/dual proof. Pod S w4: symmetry orbits/local margins; p_outer
  isolated nonproduct; no family computed; Q_C0* positive at H/p_outer,
  H→uniform ray increases; no negative direction found. Pod S w5 audit
  PASS true, discrepancies[], confirms Q formula/Q≤R_full/H Q(1) negative,
  equality at C0=C_full, no certificate; only numeric.
* No SOS/PSD/Handelman representation, no exact rational certificate, no
  dual certificate, no B&B bound; no polynomial counterexample found.

**Carried (unchanged):** R_full valid ≤H−L (full-row Rényi-2+Jensen;
not ordered vs R2 generally); R_J≤R2≤Rφ≤H−L valid; tested positive with
H R_J=R_full=.0812512111, H×H .1625024222, mixture corrected .4032016203;
no uniform positivity/Λ proof. Support-size `H(Y|X)≥E L(a)` refuted at
global H×H n6 (EL=2.196964795>EH=1.488143365; Sgap=1.296890701>gap .588069271),
empirical only. m4 Q_H² best verified product225; no code≥226;
**225≤α(Q_H²)≤299** (θ²=299.548039152, θ′=θ no Schrijver improvement;
rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness
proof. α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,1122=14,
1113=15,1112=15; deg68(0112)∈{14,15}; nontight0113=14,0012=10.
α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16 invalid/correct LB0
(Phase11 lower .0908519569864053 valid separately); CE/Fourier refutations
carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase19_baseline.md, submission.md,
│   submission_phase19_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase20.py, audit_phase20_claims.py,
│           audit_certificates_phase20.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase20.json/txt, phase20_claim_audit.json/txt,
    certificates_phase20_audit.json/txt, mixture_rfull_audit.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase19_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Mixture R_full corrected
to .403201620 (per n .067200270 > c_H); old .11489899/.01914983 retracted;
peer W¹ negative .2426 false. Bellman finite-DAG harmonic equivalence only;
current E w1 LP roots=harmonic≤1 at c_H (H/H×H saturation1), V=1 false at
p1 family prefixes, no universal strict V/ρ proof; stale E w2 mix/ccap
ignore. No SOS/Handelman certificate (w1 LP not run/586 orbit vars
unassembled; w2 SDP not solved); sampled Q_C0* positive only; no exact
rational/PSD/dual/B&B proof; no counterexample. Support bound refuted
carried; m4 Q_H² best225/225≤α≤299 carried; α(Q_H²)=21 and Phase13 exact
closures carried; α(C7⁴)=108 never upper; corridor unchanged.
