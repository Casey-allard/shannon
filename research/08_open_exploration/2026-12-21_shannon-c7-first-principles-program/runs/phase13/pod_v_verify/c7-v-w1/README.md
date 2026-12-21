# c7-v-w1 — Phase-13 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 13 (goal round 12),
shared task-111, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase13/pod_v_verify/c7-v-w1/`; phase0–12 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase12_baseline.md`, `submission_phase12_baseline.md`;
phase12 hash baseline `outputs/phase12_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-13 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Carried exact α(Q_H²)=21 (α(G′)=20 finite relation), no size-22 code;
no Phase-13 counterexample.** Finite only; θ(Q_H)=5.2167527405 unchanged;
no finite promotion to Θ(C7).

**Major exact finite Phase-13 closures: five of six θ-tight m=4 quotient
graphs now have exact α; only theta-tight deg68 `(0,1,1,2)` exact value open (14≤α≤15):**
* (1,1,2,3) deg80: **α=15 exact** (own MILP kOptimal76.76s; Pod L w3 78.3s;
  witness15 independent; prior exact survives, no α(C7⁴)=108 used).
* (0,1,2,3) deg80: **α=14 exact** (own MILP kOptimal181.53s nodes8313;
  Pod L w3 128.27s; witness14 independent).
* (1,1,2,2) deg76: **α=14 exact** (Pod L w3 kOptimal347.38s inc14 ub14.0;
  own graph rebuild/witness verification; no own MILP rerun).
* (1,1,1,3) deg78: **α=15 exact** (Pod L w1 no16 MILP **kInfeasible
  148.37s nodes5629 hasxFalse** ⇒ α≤15; own verified size15 witness ⇒ α≥15).
* (1,1,1,2) deg72: **α=15 exact** (Pod L w1 no16 MILP **kInfeasible
  244.89s nodes26301 hasxFalse** ⇒ α≤15; own verified size15 witness ⇒ α≥15).
* (0,1,1,2) deg68: **OPEN exact value; tightened to 14≤α≤15.** Pod L w1
  no16_0112 MILP **kInfeasible149.0s nodes32594 hasxFalse** and own
  independent MILP **kInfeasible187.14s nodes32594 hasxFalse** ⇒ α≤15;
  lower14 own-verified (deg68_heur and deg68_result witnesses valid).
  `deg68_feas_ge15` kTimeLimit181.2s no result, so exact14 not proved;
  no size15 found. Previous 14≤α≤16 (lift112/theta17) superseded.
* Non-tight: (0,1,1,3) deg74 **α=14 exact** (own MILP kOptimal69.91s;
  Pod L w4 kOptimal120.3s; witness independent). (0,0,1,2) deg62 α=10 exact
  prior (own Phase12 MILP0.3s).
* **α(C7⁴)=108 is NOT exact and NEVER used as upper** (authority only
  108≤α(C7⁴)≤112, Lean114); all exact closures above use own MILP kOptimal
  or no16 infeasibility, no 108 upper. Correct lift upper is m≤16.
* Lifts: size15→105-word code rate3.201085873; size14→98 rate3.146346284,
  both below certified lower3.2588407547; no Θ improvement. Theta-tightness
  Θ(Q_H)=θ(Q_H) remains OPEN for all six; no α(Q_H²)≥300 code.

**m=5 quotient screening:** 2801 lines, 121 bad, 2680 admissible, 14 B4-orbits.
w2 numeric HiGHS theta LP all14 success, target θ(C7)^5/7=57.42037978586719:
**12 theta-tight within ~1e-5** (max diff ~2.6e-11; incl values in audit),
two non-tight `(0,0,0,1,2)` deg188 θ36.517283269 and `(0,0,1,1,3)` deg224
θ54.996518237. Pod S w5 independently verified line enumeration and 9/14
theta LPs; remaining5 worker claim at snapshot; theta values numeric LP,
not exact certificates. ILS independent-set lower bounds only: R00=28,
R01=37,R02=37,R03=36,R04=38,R05=36,R06=37,R07=36,R08=38,R09=36,R10=36,
R11=37,R12=37,R13=37 (independent_check true; Pod V w4 verified conflict-free);
alpha upper floorθ 36/54/57; far below1 ratio (~.63–.77). No exact m5 alpha,
no α(Q_H²), no m5 theta-prime output completed (script only), no proof of
theta-tightness for any of12. 2D structured m6 H3⊕H3 theta target27.21453,
known α=21 exact (carried α(Q_H²)=21), ratio.7716; other 2D quotients θ below
target; no promising candidate; no lift/Θ result.

---

## 2. Audit details / corrections

### m4 alpha closures: own verification and invalid artifacts
`scripts/audit_m4_alpha_phase13.py` → `outputs/m4_alpha_phase13_audit.json`
(own MILPs: (0,1,2,3) kOptimal181.53s nodes8313 inc14 ub14 witness14
independent; (0,1,1,3) kOptimal69.91s nodes3041 inc14 ub13.999999999999822
witness14 independent; (1,1,2,3) kOptimal76.76s nodes3505 inc15 ub15.000000000000036
witness15 independent).
`outputs/m4_alpha_phase13_witness_audit.json` verifies Pod L w3
(0,1,2,3)=14 witness independent in own rebuilt graph, w4 deg74=14 witness
independent, prior (1,1,2,3)=15 witness/status.
`outputs/m4_alpha_phase13_witness2.json` verifies (1,1,2,2)=14 witness
independent in own rebuilt deg76 graph against Pod L w3 kOptimal347.38s.
`outputs/m4_witness15_audit.json` verifies supplied size15 witnesses for
(1,1,1,2) deg72 and (1,1,1,3) deg78 in own rebuilt graphs (conflicts0),
complementing no16 kInfeasible certificates.
* **Invalid early artifacts excluded:** Pod L lead first phase13
  `alpha_1_1_1_3.json` kOptimal size343 all-vertices was due HiGHS duplicate
  sparse matrix entries → empty 0-row model; invalid. Pod L w1 first
  `alpha_1113.json` kOptimal alpha0 witness[] was due addVars lower=−ones,
  upper=zeros (bounds[−1,0]) bug; invalid. Both later corrected/ignored.
* Pod L w1 no16 feasibility model audited: fix x0=1 by vertex transitivity,
  free=non-neighbours, edges x_u+x_v≤1, require sum_free≥15 (total≥16);
  kInfeasible genuine for 1112 (244.9s,nodes26301) and 1113
  (148.4s,nodes5629), has_x false, no timeout. No α(C7⁴) input.
* (1,1,2,2) own MILP not rerun (347s Pod L w3), but model/formulation same
  valid fixed0 graph; witness independently verified and status read.
* deg68: `deg68_result.json` kTimeLimit300.3s alpha_incumbent14 witness valid;
  `deg68_feas_ge15.json` kTimeLimit181.2s size0 no proof. Later
  `no16_0112.json` kInfeasible149.0s nodes32594 hasxFalse and own independent
  `audit_no16_0112_phase13.py` **kInfeasible187.14s nodes32594 hasxFalse**
  (own graph counts68/274/8094 match; lower14 witnesses independently valid)
  ⇒ **14≤α≤15**, exact open. Receipt outputs/no16_0112_audit.json.
* No theta-tightness or Θ(Q_H) proof; finite α values only; no corridor move.

### m5 audit
`scripts/audit_m5_phase13.py` → `outputs/m5_phase13_audit.json`:
14 reps theta list; tight count12; non-tight two values; ILS summary.
Pod S w5 verify_phase13 pass true but full_audit false: independent line
counts and 9/14 theta LPs completed, remaining5 not independently computed;
no discrepancies. θ values are numeric LP to duality gap≤~8e-10, not exact
rational certificates. w2 theta_prime script exists but no output completed
at snapshot. No exact α/α(Q_H²)/θ-tightness proof; no Θ claim.

### Carried corrections (must not revert)
* **α(C7⁴)=108 correction:** authority only 108≤α(C7⁴)≤112 (Lean114);
  108 is lower bound not exact; Phase12 Pod L upper15 claims via108 were
  invalid/retracted (`P12-CORR-ALPHA108`); Phase13 exact values above do not
  use108. Lift upper only m≤16; bare theta17.
* **n=2 B&B correction:** Phase12 reported certified LB1/16 was INVALID
  (aggregated max-seen box bound instead of min over open leaves); correct
  certified LB from that run is **0**. Phase11 rigorous lower
  m₂(s)≥.0908519569864053 remains valid separately. n=2 global optimality
  open; K1 gaps/DNN lower; no new Phase13 n2 claim.
* Exact α(Q_H²)=21 carried from Phase9 (own MILP chain), no Phase13
  counterexample; finite only. CE uniform-positivity refuted (Phase11)
  carried; wildcard Fourier-width refuted (Phase12) carried; no new proof.

---

## 3. Files / receipts

```
c7-v-w1/
├── README.md, README_phase12_baseline.md, submission.md,
│   submission_phase12_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase13.py, audit_phase13_claims.py,
│           audit_m4_alpha_phase13.py, audit_m5_phase13.py,
│           audit_weak_trmi_linear_K.py, audit_weak_trmi_conditional.py,
│           run_all.sh, build_certificates.py, selftest.py,
│           hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase13.json/txt, phase13_claim_audit.json/txt,
    m4_alpha_phase13_audit.json/txt, m4_alpha_phase13_witness_audit.json,
    m4_alpha_phase13_witness2.json, m4_witness15_audit.json,
    no16_0112_audit.json/txt, m5_phase13_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase12_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Phase13
closed exact α for five of six θ-tight m=4 quotients: (1,1,2,3)=15,
(0,1,2,3)=14, (1,1,2,2)=14, (1,1,1,3)=15, (1,1,1,2)=15; non-tight
(0,1,1,3)=14,(0,0,1,2)=10; only deg68 (0,1,1,2) exact value open with tightened 14≤α≤15 (own no16 kInfeasible187.1s). No108
assumption; θ-tightness/Θ(Q_H) open; lifts rate≤3.20109<3.25884.
m5 12/14 theta-tight numeric, ILS lower28–38 only, no exact alpha/theta-prime
proof. α(Q_H²)=21, CE/Fourier refutations, n2 B&B LB0 correction carried;
corridor unchanged.
