# c7-v-w1 — Phase-6 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 6. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-83. **Write scope:** only
`runs/phase6/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase5_baseline.md`, `submission_phase5_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried finite **21≤α(Q_H²)≤22** (Phase 4 audited); no Phase-6 proof
α≤21 or 22-set. Major exact falsifications: **TRMI(1/8) false at boundary
s=u1,n=3**; **H3 with C≤5/4 rigorously false**.

## 1. Boundary TRMI counterexample — independently verified

Pod E / w2: n=3, s=u1=1/(2cos(π/7)), u=u1 root u³−2u²−u+1=0,
H={x1+2x2+3x3=0 mod7}, |H|=49, p uniform 1/49 on H.
Own exact Q(u) arithmetic (`scripts/audit_boundary_trmi_counterexample.py`):
**(W_{u1}^{⊗3}p)_x=θ^-3 for ALL 343 x∈Z7³** (one distinct value, bad0).
W_{u1}=I+u1A(C7) PSD (λmin0), W=W^{⊗3} PSD; p^TWp=m and Wp=m·1 ⇒ p is
exact global minimizer. 90-digit Decimal: H=ln49=3.89182029811;
m=0.0273842934215; Δ=0.0980115451235; E_q[a]=0.7642479631112;
I_q=3.1477486157345; **nΔ/I_q=0.0934110919470<1/8**;
8nΔ−I_q=−0.79547153277<0. RENYI(3/2): D32=3.2740858587355,
8nΔ/D32=0.718453084145<1 fails. Δ<lnθ/8 and H<9/8·3lnθ.
Receipt `outputs/boundary_trmi_counterexample_audit.json` (matches w2
receipt 71_face_counterexample_exact.txt).
⇒ **TRMI(1/8) is false on the closed window [u1,3/5]**; any all-n TRMI
proof must restrict to interior s>u1 or exclude boundary face. No Θ(C7)
upper bound from the counterexample; TRMI conditional route cannot be
established as stated.

## 2. Pod S rational ρ₂(Q) dual certificates — H3 C≤5/4 false

Own audit `scripts/audit_rho2_certificates.py` →
`outputs/rho2_certificate_audit.json`:
* w1 cert (D=100000, 25 blocks): exact Fraction LDL^T all blocks PD (min
  pivot≈10.162315), trig rational intervals valid, residual intervals
  exactly reproduced, **U_hi=4.062881587604917<4.0987803**,
  (5/4)U²<21, C_lower=21/U²≈1.272187033>5/4. **PASS** ⇒ H3 with C≤5/4
  impossible.
* w4 independent cert (D=100000, shift2): all25 shifted blocks exact PD
  (min pivot≈0.6666658), recomputed U_hi=4.012217591308461 matches stored,
  (5/4)U²≈20.12236<21. Stronger: C≥21/U²≈1.304518791>θ(Q)/4≈
  1.304188688 and C·U≥21/U≈5.234013>θ(Q), so no H3 admissible constant
  can yield F2(Q)<θ(Q). No Θ(C7)/Θ(Q_H) bound; only H3 route dead.
(w1 alone gives C>5/4 rigorously; w4 supplies stronger consequence.)

## 3. Pod T symmetric Krawczyk40 — four new exact Q≥4 seals

Own exact-rational Fraction interval audit (`audit_krawczyk40_phase6.py`;
center den1e6, exact F0/J, B den1e8, r=1e-6; swap01 A=B=M, 40 distinct
rows cover all64 by exact symmetry): **E77_0** margin≈2.81823918e-7;
**E77_10**≈2.38317741e-7; **E77_11**≈7.66570861e-8; **E77_24**≈
7.93874188e-8; all strict K(X)⊂int(X) ⇒ Q(T)≥4. Receipts
`outputs/krawczyk40_phase6_exact_audit.json` (E77_24), backups
`krawczyk40_phase6_E77_0.json`, `krawczyk40_phase6_E77_10_11.json`.
E77_6 no rank40; E77_13,16,28,F567 numeric-only. Cumulative exact E77
seals: 0,2,7,8,9,10,11,17,20,24,30 (11/15); remaining 6,13,16,28 + F567.
No Q(T)=3/Q~<θ/new H<θ.

## 4. Pod L completion flag invalid; α(Q²) interval unchanged

w3 `m22_resume_final.json completed:true` is false: same JSON last_status is
HiGHS time limit status1; script sets `completed=(res.status!=0 or
res.x is None)`. Its own test_remaining found a new sum22 binary m (hist
{0:27,1:22}) after known76; w4 found orbits80/81. Therefore no proof
α≤21; **21≤α(Q_H²)≤22** carried from Phase4 remains rigorous. Reported to
Pod L/lead. No 22-set witness found.

## 5. Other status

Pod A: topk-product conjecture searches no counterexample (P_top7 huge>1;
N7 P=128); no subtheta G_p upper, no Theta change; phase5 block-pinching
lower-bound caveat retained (arbitrary unequal-rank orthogonal projection
pinching numerically false; block-structured variant not re-proved here).
Pod E KKT/stationary scans: boundary counterexample above; no all-n proof
or new interior global counterexample seen. Pod L w2/other no strict
multiplicative bound. No complete proof/equality/strict bound.

## 6. Receipts

`outputs/selftest_phase6.json`, `outputs/phase6_claim_audit.json`,
`outputs/krawczyk40_phase6_exact_audit.json`, `outputs/rho2_certificate_audit.json`,
`outputs/boundary_trmi_counterexample_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.
