# c7-v-w1 — Phase-21 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 21 (goal round 20),
shared task-133, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase21/pod_v_verify/c7-v-w1/`; phase0–20 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase20_baseline.md`, `submission_phase20_baseline.md`;
phase20 hash baseline `outputs/phase20_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-21 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Main Phase-21 finding: no SOS/Handelman certificate or global dual gap
exists in the audited outputs; the sampled full 586-orbit degree≤3
Handelman evaluation LP is numerically INFEASIBLE with a rounded rational
Farkas dual. This obstructs the direct degree≤3 orbit-sum Handelman ansatz;
it is NOT a proof Q<0/Q≥0 and NOT an exact rational/interval certificate of
exact algebraic values.**

* **Orbit/monomial counts independently checked**
  (`scripts/audit_handelman_sos_phase21.py` →
  `outputs/handelman_sos_phase21_audit.json`; Pod S w4 data):
  group `G=F7^3⋊(signed coordinate perms)`, order `343·48=16464`.
  Raw monomials degree0..3: `[1,343,58,996,6,784,540]`, exactly
  `C(343+d−1,d)`; orbit counts `[1,1,20,564]`, total **586**; sum of orbit
  sizes per degree matches raw counts. Verified all.
* **w1 restricted 41-variable degree≤3 Handelman LP** (basis const+20 pair
  orbits+1 cube+19 ordered offdiag pair orbits; M_train=300, rank21,
  M_test=150): HiGHS **infeasible** (status2, model_status8); dual
  extraction crashed (`dual_error`: matmul 0-dim), so **no dual/candidate
  from this restricted LP**. Sample-only, not global.
* **w1 full 586-orbit degree≤3 LP** (M_train=180,M_test=40, rank137,
  sv_max19.0567,sv_min1.68e−17): **infeasible** (HiGHS status2). Farkas dual
  y success `min_bTy=−.002835554827<0`, `min_ATy=−1.73e−18` (numeric zero),
  `||y||=11.826`; no feasible c/certificate. Sample-only.
* **w2 degree-2 Handelman orbit LP** (22 orbit vars,39 sampled P3 points):
  **infeasible**; Farkas dual q·y=−.86952695756<0, min Mᵀy≈−3.9e−18;
  explicitly sample-only and says nothing about degree3.
* **w2 full 586-orbit degree≤3 LP** on 140 sample points (`A` saved
  140×586, q range `[1.2514463,1.2658223]`, all q positive, A≥0 with
  min entry9.65e−6, rank137): **infeasible** (HiGHS status2, model_status8).
  Raw Farkas y: q·y=−.001307884884<0, min Aᵀy=−8.67e−19 (numeric zero).
  Own independent verification of saved A,q and **rounded rational
  y/1000** (`03_farkas_round.json`, |y_i|≤1):
  **q·y=−.0012239837042946622<0**, **min Aᵀ y=+1.1843951790732696e−9>0**,
  max|y|=1, A nonnegative,q positive. This validates the Farkas dual for
  the saved numeric sampled system. It is **not an exact rational/interval
  certificate for exact algebraic sample values** (q involves π/log
  numerics; Pod S w2 itself notes this), and it proves only infeasibility
  of `M c=q,c≥0` on these samples, hence numerically rules out a direct
  degree≤3 orbit-sum Handelman identity `Q=Σc_o S_o`, c≥0 on these P3
  samples. It does **not** prove Q<0, Q≥0, or anything about higher-degree
  Handelman/SOS/interval B&B; no global SDP/Handelman dual gap.
* **Lead M300 full586 run:** HiGHS status4 “not recognized/Unknown”
  (primal_status Infeasible), so not a reliable certificate; neither
  candidate nor verified dual. w2/w1 independent runs above supersede for
  audit; no feasible c vector or PSD matrix exists in outputs.
* **No counterexample Q<0:** Pod S w3 SLSQP from H returns Q=.002224761133
  (H), from uniform returns .8567183635 (uniform); both success, minp0,
  no negative; no separating direction/candidate. w5 final audit
  `pass:true, audit_complete:true, discrepancies:[]` confirms no
  certificate/dual/counterexample missing claim; early pass:false snapshot
  was taken before w1/w2 outputs and is stale.
* **No Bellman / R_full / R_rep new counterexample in Phase21:** carried
  corrected Phase20 values. Mixture `0.8H×H+0.2H2×H2` has correct
  C_full=.199885639488,R_full=.403201620267/per n .067200270>cH; prior
  .11489899/.01914983 retracted. Bellman V=1 fails p1 positive prefixes;
  current E w1 harmonic LP roots≤1 at cH (H/H×H saturation1); finite-DAG
  harmonic equivalence only, no universal V/ρ proof. R_full/R_J/R2/Rφ
  valid, sampled positive, no uniform proof; no complete proof.

**Carried (unchanged):** R_full valid ≤H−L (full-row Rényi-2+Jensen;
not ordered vs R2 generally); R_J≤R2≤Rφ≤H−L valid; tested positive H
R_J=R_full=.0812512111, H×H .1625024222, corrected mixture
.4032016203; no uniform positivity/Λ proof. Support-size
`H(Y|X)≥E L(a)` refuted at global H×H n6 (EL=2.196964795>EH=1.488143365;
Sgap=1.296890701>gap .588069271), empirical only. m4 Q_H² best verified
product225; no code≥226; **225≤α(Q_H²)≤299** (θ²=299.548039152, θ′=θ
no Schrijver improvement; rowfibre LP321.5625/MILP dual320 weaker); no
α≥260/290/300 or θ-tightness proof. α(Q_H²)=21 exact; Phase13 m4 exact α:
1123=15,0123=14,1122=14,1113=15,1112=15; deg68(0112)∈{14,15}; nontight
0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16
invalid/correct LB0 (Phase11 lower .0908519569864053 valid separately);
CE/Fourier refutations carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase20_baseline.md, submission.md,
│   submission_phase20_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase21.py, audit_phase21_claims.py,
│           audit_handelman_sos_phase21.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase21.json/txt, phase21_claim_audit.json/txt,
    handelman_sos_phase21_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase20_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Orbit counts
[1,1,20,564]=586 and raw monomial counts verified. No SOS/Handelman
certificate or global dual gap; full586 sampled degree≤3 Handelman system
infeasible numerically (M140 HiGHS infeasible; rounded rational Farkas
y/1000 gives q·y=−.00122398<0,min Aᵀy=+1.1844e−9>0); conditional on saved
numeric A,q only, not exact algebraic proof, not Q<0 and not global
nonnegativity; higher-degree Handelman/SOS open. No feasible c/PSD/dual;
no Q<0 counterexample (SLSQP H/uniform positive); w5 final audit pass.
Bellman/R_full/R_rep carried corrected; no new proof/counterexample;
support bound refuted; m4 Q_H² best225/225≤α≤299 carried; α(Q_H²)=21 and
Phase13 exact closures carried; α(C7⁴)=108 never upper; corridor unchanged.
