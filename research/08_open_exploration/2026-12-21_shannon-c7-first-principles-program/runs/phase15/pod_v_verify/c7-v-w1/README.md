# c7-v-w1 — Phase-15 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 15 (goal round 14),
shared task-116, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase15/pod_v_verify/c7-v-w1/`; phase0–14 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase14_baseline.md`, `submission_phase14_baseline.md`;
phase14 hash baseline `outputs/phase14_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-15 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

**MAJOR PHASE-15 AUDIT RESULT: the support-size bound
`H(Y|X)≥E[L(a)]` (hence `H−L≥Sgap`) is FALSE — refuted in general and at the
exact global minimizer H×H n=6 at u1. Sgap is empirical only, NOT a lower
bound on entropy gap.**
* Correct direction: for fixed (X,a), Y has at most `C(n,a)2^a` states, so
  `H(Y|X,a)≤E[L(a)]` (**upper** bound); `H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a)`
  gives no `E L(a)` lower bound. Own synthetic counterexample: X constant,
  `a` uniform on {0,1,2}, Y deterministic given a (n=3): H(Y|X)=ln3=1.098612
  `< E L=(0+ln6+ln12)/3=1.425555`.
* **Exact global counterexample H×H n6 u1** (product of two global H
  minimizers, hence global at u1): q_a={0:.555398574,3:.379704209,
  6:.064897217}; μ=1.528495926, target=μln(1/u1)=.900074094;
  `E L(a)=2.196964795` (L0=0,L3=ln20+3ln2=5.075174,L6=6ln2=4.158883);
  `H(Y|X)=2·EH(H)=1.488143365`; **EH−EL=−.708821430<0**.
  Sgap=EL−target=**1.296890701** while actual gap H−L=2·.294034635=
  **.588069271** ⇒ `H−L≥Sgap` false at this global minimizer.
  Pod E w5 independently flagged `HxH_n6_u1`; Pod E PHASE15_RESULTS now
  retracts Sgap as a bound. Own tensor-factorization audit receipt
  `outputs/support_bound_phase15_audit.json`.
* `Sgap≥κμ` (κ=ln2−ln(1/u1)=.104284574798) is valid algebra about Sgap only;
  Sgap values are positive empirically (own p1 +.0244143935 minimal, H u1
  +.0796992739, uniform n1 +.0548586442, p2 +.1938273555, etc match lead) but
  cannot pull back to H−L without EH≥EL, which fails at H×H. No uniform Λ
  lower bound proved (min known Λ=.129620369 at p* n3 s=.6); no negative Sgap
  among candidates; no proof.
* **R_phi positivity itself is NOT refuted by H×H** (H×H Rφ=+.304981326>0,
  true gap .588069271>0). Phase14 Rφ results stand as tested-positive,
  unproved uniformly; no Rφ≤0 counterexample found; R2 positive on tested
  points (min +.08125121 at H u1) unproved; R1 (1−C) negative at H
  (−.03788423); per-coordinate deterministic adjacent obstruction. No new
  lower-bound proof.
* **m4 Q_H² code claims carried unchanged from Phase14:** best verified
  product 15×15=225; no code ≥226 found by Pod S; bounds
  `225≤α(Q_H²)≤299` (θ²=299.548039152, θ′=θ no Schrijver improvement;
  rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 claim; no
  α(Q_H²)≥248 record; no θ-tightness proof. `α(Q_H²)=21` exact carried; no
  Phase13 alpha claims changed; α(C7⁴)=108 NEVER upper (authority
  `108≤α(C7⁴)≤112`, Lean114).

---

## 2. Audit details / receipts

`scripts/audit_support_bound_phase15.py` → `outputs/support_bound_phase15_audit.json`.
Own values (natural logs; q from W/m):
| point | μ=E[a] | E L(a) | target | Sgap | EH=H(Y\|X) | EH−EL | gap H−L |
|---|---:|---:|---:|---:|---:|---:|---:|
| p1 n1 u1 | .234113 | .162275 | .137860 | +.02441439 | .466236 | +.303962 | .328376 |
| p2 n2 u1 | .388068 | .422346 | .228519 | +.19382736 | .676529 | +.254183 | .448010 |
| p1² n2 u1 | .468226 | .573118 | .275721 | +.29739719 | .932473 | +.359355 | .656752 |
| p1³ n3 u1 | .702340 | 1.077782 | .413581 | +.66420057 | 1.398709 | +.320927 | .985128 |
| p1⊗p2 n3 u1 | .622181 | .923353 | .366379 | +.55697400 | 1.142766 | +.219412 | .776386 |
| H n3 u1 | .764248 | .529736 | .450037 | +.07969927 | .744072 | +.214335 | .294035 |
| H n3 s=.6 | .905028 | .627318 | .462311 | +.16500610 | .821384 | +.194066 | .359072 |
| uniform n1 | .526048 | .364628 | .309770 | +.05485864 | 1.056418 | +.691790 | .746648 |
| uniform n2 | 1.052095 | 1.074890 | .619539 | +.45535031 | 2.112836 | +1.037946 | 1.493297 |
| uniform n3 | 1.578143 | 1.915608 | .929309 | +.98629901 | 3.169254 | +1.253646 | 2.239945 |
| **H×H n6 u1** | **1.528496** | **2.19696479** | **.90007409** | **+1.29689070** | **1.48814336** | **−.70882143** | **.58806927** |

(a-distributions in audit JSON). Sgap≥κμ holds on all tested rows and is
sharp at p1/H u1/uniform n1 (a∈{0,n} a.s., s=u1); but κ=ln2−ln(1/u1)=
.1042845748; min known Λ=.129620369 at p* n3 s=.6 (μ=.388861); no uniform
Λ0>0 lower bound proved. Pod E w2 80 candidates all Sgap>0, min p1
+.0244143935; w4 23 candidates all positive; no negative Sgap; no tiny Λ.
Pod E w5 PTC audit PASS but reports support_bound_violations
['HxH_n6_u1']; PHASE15_RESULTS corrected header retracts bound and labels
Sgap empirical diagnostic. Pod V w2 own counterexample synthetic agrees.
No actual Rφ≤0 found (Phase14: 76+21 points positive; R2 min .08125121;
R1 negative at H). Rφ H×H=.304981326; true gap positive; entropy/weakTRMI
remain unproved, not refuted.

**m4 Q_H²:** carried Phase14 (see baseline README); Phase15 no new code
claim; own earlier verification product225 zero conflicts, lift11025;
Pod S no ≥226; θ/θ′/rowfibre bounds as above; no proof.

## 3. Carried corrections (never revert)

α(C7⁴)=108 NOT exact/never upper; authority108≤α≤112,Lean114; lift upper
m≤16. Phase13 exact m4 α: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,
(1,1,1,3)=15,(1,1,1,2)=15; deg68 (0,1,1,2)∈{14,15}; non-tight
(0,1,1,3)=14,(0,0,1,2)=10. α(Q_H²)=21 exact finite. Phase12 n2 B&B LB1/16
invalid; correct LB0; Phase11 lower .0908519569864053 valid separately;
n2 global open. CE uniform-positivity refuted (Phase11), Fourier-width
refuted (Phase12) carried; no new Θ bound.

## 4. Files / receipts

```
c7-v-w1/
├── README.md, README_phase14_baseline.md, submission.md,
│   submission_phase14_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase15.py, audit_phase15_claims.py,
│           audit_support_bound_phase15.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase15.json/txt, phase15_claim_audit.json/txt,
    support_bound_phase15_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase14_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Support-size bound
H(Y|X)≥EL is **FALSE at exact global minimizer H×H n6 u1** (EL=2.196965 >
EH=1.488143; Sgap=1.296891 > actual gap=.588069); Sgap empirical only,
retracted as bound by Pod E; Sgap≥κμ algebra valid but not lower bound;
no uniform Λ proof. R_phi positivity unproved/no negative counterexample;
R2/R1 failures and per-coordinate obstruction carried. m4 Q_H² best225,
no≥226, 225≤α≤299, no theta-tightness proof. α(Q_H²)=21 and Phase13 m4
exact closures carried; α(C7⁴)=108 never upper; corridor unchanged.
