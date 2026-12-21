# c7-v-w1 — Phase-11 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 11. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-103. **Write scope:** only
`runs/phase11/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase10_baseline.md`, `submission_phase10_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Carried exact α(Q_H²)=21 (α(G′)=20 finite relation), no size-22 code;
finite only; no Phase-11 counterexample.**

## 1. CE bound: uniform-positivity target refuted; inequality valid

Own `scripts/audit_ce_phase11.py` → `outputs/ce_phase11_audit.json`.
At u1 uniform on F7³ is exact global minimizer (W PSD; row sum 7/θ;
W^⊗3p=θ^-3 1; Wp=m1): H=ln343=5.8377304472; L=3lnθ=3.59778566274;
H−L=2.23994478443>0. M_bin=Σp h_bin(p_x/m)−nΛln(1/s)=
**.339058823407−.929309178658=−.590250355251**; c=−.196750118417<0.
CE inequality 2.23994≥−.59025 still holds; negative lower bound. Uniform n2
−.08683245115, n4−1.03921421129, n5−1.43594052453; p1⁴−.02290663792;
H×H−.213078; H³−.671861 negative (Pod E values agree). **Target
M_bin≥cn for all global minimizers is false for every c>0**; corrects
Phase-10 "positive at all known candidates". No counterexample to actual
entropy gap H−L>0 or weak TRMI at these points; no proof of either.
Pod S w2 negative CE at n3 face vertices (max-atom−.01113, random−.04212)
while H/collision pass; Pod S w5 audit PASS with discrepancy noting negative
uniform/cosets.

## 2. Exact n2 u1 max-atom/entropy bound; n2 global status

* **Exact algebraic:** p∈P2 at u1 ⇒ Wp=θ^-2 1; t=θ²p ⇒ Wt=1, t≥0, diag1
  nonneg ⇒ t_x≤1 ⇒ **p_x≤θ^-2=.0908519722822** exactly. Entropy fill
  k=11,r=.0006283048955 ⇒ **H≥2.40164893935209>L2=2.39852377516012**
  (margin+.0031251642). But (17/16)L2=2.54843151111 not reached
  (gap−.14678257); collision/Rényi-2 target open; finite n2,u1 only; no
  uniform c/all-n/window proof; no Θ implication.
* **n2 nonproduct KKT only local:** Pod A exact rational KKT at s=.56,.58,.60
  supports21/20/20, exact positive p, zero on-support residual, positive
  off-support slack, λ_min W tangent>0. Own Fraction check m2<m1² strictly
  at all three (eq. diffs~7.4e-5,4.77e-4,9.49e-4). But global open: K1 lower
  .09108036/.09195460/.09276517 gaps8.26e-5/3.11e-4/4.92e-4; K1_certified
  false; DNN lower .09085197 below; SOS K1 s=.56 infeasible; no new global
  cert within1e-6. No certified-global nonproduct minimizer proof or global
  counterexample. DNN rational artifact incomplete at snapshot, and DNN
  lower<candidate anyway.
* Pod E/S/A no proof/counterexample for entropy floor/collision/weakTRMI;
  conditional weakTRMI intervals consistent all upper<θ; boundary
  β≤.093411091947; linear-K ratio≥.0817265571; ratio→0 impossible linear;
  nonlinear open. Carried α(Q_H²)=21 valid.

## 3. Receipts

`outputs/selftest_phase11.json`, `outputs/phase11_claim_audit.json`,
`outputs/ce_phase11_audit.json`, `outputs/n2_phase11_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
