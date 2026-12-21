# c7-v-w1 — Phase-15 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 15. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-116. **Write scope:** only
`runs/phase15/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase14_baseline.md`, `submission_phase14_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Support-size bound REFUTED; Sgap empirical only

Own `scripts/audit_support_bound_phase15.py` →
`outputs/support_bound_phase15_audit.json`.
Correct direction: `H(Y|X,a)≤E[L(a)]` (support at most C(n,a)2^a gives an
UPPER bound), not lower; `H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a)` gives no EL
lower bound.
* Synthetic general counterexample: X constant, a uniform{0,1,2}, Y
  deterministic given a (n=3): H(Y|X)=ln3=1.098612 < EL=1.425555.
* **Exact global counterexample H×H n6 u1** (global product of H): q_a
  {0:.555398574,3:.379704209,6:.064897217}; μ=1.528495926; target=
  .900074094; EL=**2.196964795**; EH=2·.744071682=**1.488143365**;
  EH−EL=**−.708821430**; Sgap=**1.296890701** > actual gap=2·.294034635=
  **.588069271** ⇒ H−L≥Sgap FALSE. Pod E w5 independently flags
  HxH_n6_u1; Pod E PHASE15_RESULTS retracts bound; labels Sgap empirical.
* Sgap values own/lead: p1 +.0244143935 (min), p2 +.1938273555, p1²
  +.2973971874, p1³ +.6642005707, p1⊗p2 +.5569739992, H u1 +.0796992739,
  H s=.6 +.1650061017, uniform n1 +.0548586442, n2 +.4553503134, n3
  +.9862990081; H×H +1.2968907009; all positive but
  H−L≥Sgap invalid at H×H. Sgap≥κμ (κ=.104284574798) valid algebra about
  Sgap only; equality p1/H u1/uniform n1; no uniform Λ0 proof (min known
  Λ=.129620369 at p* s=.6); no negative Sgap found; no uniform proof.
* R_phi positivity itself NOT refuted at H×H (Rφ=+.304981326>0, gap>0);
  Phase14 no Rφ≤0 among tested points; no uniform proof. R2 positive min
  +.08125121 at H; R1 negative at H −.03788423; deterministic-adjacent
  per-coordinate obstruction carried. No new entropy proof/counterexample
  to true gap or weak TRMI.

## 2. m4 Q_H² codes (carried; no Phase15 new claim)

Own Phase14 audit verified product225 zero conflicts/lift11025; Pod S no
code≥226; bounds **225≤α(Q_H²)≤299** (θ²=299.548039152; θ′=θ no Schrijver
improvement; rowfibre LP321.5625/MILP dual320 weaker). No α≥260/290/300
claim, no α(Q_H²)≥248 record, no theta-tightness proof/counterexample.
Carried α(Q_H²)=21 exact; Phase13 m4 exact α: 1123=15,0123=14,1122=14,
1113=15,1112=15; deg68(0112)∈{14,15}; non-tight0113=14,0012=10. No108 use.

## 3. Carried corrections

Phase12 n2 B&B LB1/16 invalid; correct LB0; Phase11 lower
.0908519569864053 valid separately; n2 global open. CE uniform-positivity
refuted Phase11; wildcard Fourier-width refuted Phase12; no new proof/new
Θ bound. No complete proof/equality/strict asymptotic bound found.

## 4. Receipts

`outputs/selftest_phase15.json`, `outputs/phase15_claim_audit.json`,
`outputs/support_bound_phase15_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
