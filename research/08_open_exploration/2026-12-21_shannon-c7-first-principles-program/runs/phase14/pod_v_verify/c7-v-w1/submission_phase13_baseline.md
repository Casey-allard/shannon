# c7-v-w1 — Phase-13 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 13. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-111. **Write scope:** only
`runs/phase13/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase12_baseline.md`, `submission_phase12_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried **α(Q_H²)=21 (α(G′)=20 finite relation), no size-22 code; finite
only.** **α(C7⁴)=108 is NOT exact and never used as upper** (authority
108≤α(C7⁴)≤112, Lean114). Phase12 n2 B&B LB1/16 invalid; correct LB from that
run 0; Phase11 lower .0908519569864053 valid separately.

## 1. m=4 quotient exact α closures (five of six θ-tight graphs closed)

Own scripts `audit_m4_alpha_phase13.py` / `audit_no16_0112_phase13.py` →
`outputs/m4_alpha_phase13_audit.json`, `outputs/no16_0112_audit.json`
(own HiGHS fixed-vertex0 MILPs, no α(C7⁴) assumption):
* (1,1,2,3) deg80 **α=15 exact**: own kOptimal76.76s nodes3505 inc15
  ub15.000000000000036 witness15 independent; Pod L w3 78.3s.
* (0,1,2,3) deg80 **α=14 exact**: own kOptimal181.53s nodes8313 inc14 ub14.0
  witness14 independent; Pod L w3 128.27s.
* (0,1,1,3) non-tight deg74 **α=14 exact**: own kOptimal69.91s nodes3041
  inc14 ub13.999999999999822 witness14 independent; Pod L w4 120.3s.
* (1,1,2,2) deg76 **α=14 exact**: Pod L w3 kOptimal347.38s inc14 ub14.0;
  own rebuilt graph/witness verification independent (`m4_alpha_phase13_witness2.json`);
  own MILP not rerun.
* (1,1,1,3) deg78 **α=15 exact**: Pod L w1 no16 feasibility MILP
  kInfeasible148.37s nodes5629 hasxFalse ⇒ α≤15; own verified size15 witness
  (`m4_witness15_audit.json`) ⇒ α≥15.
* (1,1,1,2) deg72 **α=15 exact**: Pod L w1 no16 MILP kInfeasible244.89s
  nodes26301 hasxFalse ⇒ α≤15; own verified size15 witness ⇒ α≥15.
* (0,1,1,2) deg68 **EXACT VALUE OPEN, tightened 14≤α≤15**: Pod L w1
  no16_0112 MILP kInfeasible149.0s nodes32594 hasxFalse; own independent
  MILP kInfeasible187.14s nodes32594 hasxFalse (own counts68/274/8094;
  own-verified lower14 witnesses) ⇒ α≤15, α≥14. deg68_feas_ge15
  kTimeLimit181.2s no result, so exact14 not proved; no size15 found.
* (0,0,1,2) deg62 **α=10 exact** prior own Phase12 MILP0.3s.
* Invalid artifacts flagged/excluded: Pod L lead first alpha_1_1_1_3
  kOptimal343 due duplicate matrix entries→0-row model; Pod L w1 first
  alpha_1113 alpha0 due bounds[−1,0] bug. Later corrected results used.
* Lifts: 15→105 words rate3.201085873, 14→98 rate3.146346284, below certified
  lower3.2588407547; no Θ improvement. θ-tightness Θ(Q_H)=θ(Q_H) OPEN for all
  six; no α(Q_H²)≥300 code. No Θ claim.

## 2. m=5 screening

`audit_m5_phase13.py` → `outputs/m5_phase13_audit.json`.
2801 lines,121 bad,2680 admissible,14 B4-orbits (sizes40,120,120,80,160,160,
240,480,80,80,160,320,160,480). Pod S w2 numeric theta LP all14 success;
target θ(C7)^5/7=57.42037978586719. **12 θ-tight** within ~1e-5 (max diff
~2.6e-11; values in audit); 2 non-tight `(0,0,0,1,2)` deg188 θ36.517283269
and `(0,0,1,1,3)` deg224 θ54.996518237. Pod S w5 audited lines and 9/14
theta LPs independently (pass true, full_audit false; remaining5 worker
claim); theta numeric not exact certificates. No completed m5 theta_prime
output (script only). ILS lower-only independent sets: R00=28,R01=37,R02=37,
R03=36,R04=38,R05=36,R06=37,R07=36,R08=38,R09=36,R10=36,R11=37,R12=37,R13=37
(independent_check true; Pod V w4 conflict-free verified); upper floorθ
36/54/57; far below1; no exact α, no α(Q_H²), no θ-tightness proof. 2D
structured m6 H3⊕H3 θtarget27.21453, α=21 exact carried (α(Q_H²)=21),
ratio.7716; other quotients below target; no promising candidate/lift proof.

## 3. Corrections/carried

* α(C7⁴)=108 NOT exact/never upper; only108≤α≤112, Lean114; lift upper
  m≤16; all exact closures above independent of108.
* Phase12 n2 B&B LB1/16 invalid (max seen vs min open); correct LB0;
  Phase11 rigorous lower .0908519569864053 valid; n2 global open.
* α(Q_H²)=21 exact carried (Phase9 own MILP chain); no Phase13 counterexample;
  finite only. CE uniform-positivity refuted, wildcard Fourier-width refuted
  carried; no new proof of entropy floor/weakTRMI; no new Θ bound.
* No complete proof/equality/strict asymptotic bound found.

## 4. Receipts

`outputs/selftest_phase13.json`, `outputs/phase13_claim_audit.json`,
`outputs/m4_alpha_phase13_audit.json`, `outputs/m4_alpha_phase13_witness_audit.json`,
`outputs/m4_alpha_phase13_witness2.json`, `outputs/m4_witness15_audit.json`,
`outputs/m5_phase13_audit.json`, `outputs/hashes.json`, `outputs/check_hashes.txt`.
Hash manifest mirrored in `submission.json`.
