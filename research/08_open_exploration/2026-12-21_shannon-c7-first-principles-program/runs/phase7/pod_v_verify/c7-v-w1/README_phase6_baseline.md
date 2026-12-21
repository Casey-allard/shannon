# c7-v-w1 — Phase-6 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 6 (goal round 5), shared task-83,
tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase6/pod_v_verify/c7-v-w1/`; phase0–5 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs: `README_phase5_baseline.md`, `submission_phase5_baseline.md`;
phase5 hash baseline `outputs/phase5_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-6 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic upper bound
`Θ(Q_H)<θ(Q_H)`. Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

Carried rigorous finite interval **21 ≤ α(Q_H²) ≤ 22** (Phase 4 audited).
Phase-6 Pod L's w3 `m22_resume_final.json completed:true` is **INVALID**
(HiGHS timeout misclassified as completion; a new 22-pattern orbit was found
by its own `test_remaining`; w4 found further orbits). No 22-set witness and
no complete α≤21 proof; interval remains [21,22].

**Major Phase-6 exact falsifications (independently verified):**
1. **TRMI(1/8) is FALSE at the boundary s=u1, n=3** — exact global
   minimizer p=uniform on H={x1+2x2+3x3=0 mod7}, Wp=θ^-3·1 in Q(u), TRMI
   ratio 0.09341109<1/8; RENYI(3/2) also fails. Thus no all-n TRMI(1/8)
   theorem can hold on the closed window [u1,3/5]; only interior s>u1 could
   be considered. No Θ(C7) bound follows.
2. **H3 with C≤5/4 is rigorously FALSE** — via Pod S's exact rational
   dual certificates for ρ₂(Q) (w1 U_hi=4.0628815876; w4 U_hi=4.0122175913);
   w4 U implies C≥21/U²≈1.304518791 > θ(Q)/4≈1.304188688 and C·U≥21/U≈
   5.234013>θ(Q), so the H3→F2(Q)<θ(Q) route is dead. No Θ(Q_H) bound follows.

**New exact Q~ seals:** Pod T symmetric Krawczyk40 accepted for **E77_0,
E77_10, E77_11, E77_24**; with earlier accepted tensors, 11 of 15 hard 77
escape candidates are now exact sealed (E77_0,2,7,8,9,10,11,17,20,24,30).
Remaining certificate-less: E77_6, E77_13, E77_16, E77_28, F567_O34_allones.
No Q(T)=3, no Q~<θ, no new H<θ.

---

## 2. Independent audits and receipts

### 2.1 TRMI boundary counterexample (Pod E / w2)
`scripts/audit_boundary_trmi_counterexample.py` — own exact field
Q(u), u=u1 root u³−2u²−u+1=0; own enumeration of H (|H|49), all x∈Z7³:
exact `(W_{u1}^{⊗3}p)_x = θ^-3` for all343 x (bad0, one distinct value).
W_{u1}=I+u1A(C7) PSD (λmin0), W PSD; p^TWp=m and Wp=m·1 ⇒
q^TWq−m=(q−p)^TW(q−p)≥0 ⇒ exact global minimizer. 90-digit Decimal:
H=ln49=3.89182029811; m=0.0273842934215; Δ=0.0980115451235;
E_q[a]=0.7642479631112; I_q=3.1477486157345;
**nΔ/I_q=0.0934110919470<1/8**, 8nΔ−I_q=−0.79547153277<0;
D32=3.2740858587355, 8nΔ/D32=0.718453084145<1 (RENYI fails);
Δ<lnθ/8 (0.09801<0.14991), H<9/8·3lnθ. Matches w2 receipt
`runs/phase6/pod_v_verify/c7-v-w2/outputs/71_face_counterexample_exact.txt`.
Receipt: `outputs/boundary_trmi_counterexample_audit.json`.
Conclusion: **TRMI(1/8) false at boundary**; conditional Θ≤3.3093664483
TRMI route cannot be established over the closed window; no direct Θ bound.

### 2.2 Pod S rational ρ₂(Q) dual certificates and H3
`scripts/audit_rho2_certificates.py` — own exact Fraction LDL^T PSD checks
and exact rational trig-enclosure/dual-bound recomputation:
* w1 certificate: D=100000, 25 blocks (13+24×24) all exact PD (min LDL pivot
  10.162315); trig cos/sin enclosures valid via polynomial-sign and
  sin-square inequalities; all residual intervals reproduced exactly;
  **U_hi=4.062881587604917 <4.0987803**, (5/4)U²<21, C_lower=21/U²≈
  1.2721870331>5/4. ⇒ **H3 with C≤5/4 contradicts α(Q²)≥21**.
* w4 independent certificate (D=100000, shift2, separate block rebuild):
  all25 shifted integer blocks exact PD (min pivot≈0.6666658); recomputed
  U_hi=4.012217591308461 matches stored; (5/4)U²≈20.12236<21. Stronger:
  C≥21/U²≈1.304518791 > θ(Q)/4≈1.304188688, and C·U≥21/U≈5.234013>θ(Q);
  so no H3 constant admissible with Q's n=2 bound can give F2(Q)<θ(Q).
Receipt: `outputs/rho2_certificate_audit.json`. No Θ(C7)/Θ(Q_H) bound;
only H3 route eliminated. (w1 alone suffices for C>5/4; w4 certificate
supplies stronger consequence.)

### 2.3 Pod T symmetric Krawczyk40 (general maps A=B=M, swap symmetry)
Pod T w3 `p6_krawczyk40_all.json`: T invariant under swap pair (0,1);
maps[0]=maps[1]=M, remaining C; 56 vars; 40 distinct rows cover all64 by
exact swap symmetry. Own exact-rational Fraction interval audit
(`scripts/audit_krawczyk40_phase6.py`): center den1e6, exact F0/J, B den1e8,
exact interval J(X), strict K(X)⊂int(X):

| tensor | exact min margin | radius |
| :--- | ---: | ---: |
| E77_0 | 2.818239176955363e-7 | 1e-6 |
| E77_10 | 2.3831774050962228e-7 | 1e-6 |
| E77_11 | 7.665708610264802e-8 | 1e-6 |
| E77_24 | 7.93874187594596e-8 | 1e-6 |

All four ⇒ real (A,B,C) with (A⊗B⊗C)T=D4 ⇒ **Q(T)≥4**. E77_6 has
NO_RANK40 symmetric point; E77_13,16,28,F567 still numeric-only pending.
Receipts: `outputs/krawczyk40_phase6_exact_audit.json` (E77_24 current),
backups `krawczyk40_phase6_E77_0.json`, `krawczyk40_phase6_E77_10_11.json`.
Carried earlier exact seals: E77_8,9,17,20,30 via Krawczyk64; block-ansatz
certificates P3rec6/8/9/10/11/13/15, E77_2,E77_7,coordblock_p3_23_ones.
Remaining hard set: E77_6, E77_13, E77_16, E77_28, F567_O34_allones.

### 2.4 Pod L α(Q_H²) enumeration — invalid completion flag
w3 `m22_resume_final.json`: `completed:true`, num_orbits76, all_lifts_false
true, **but `last_status` is HiGHS status1 Time limit**, and script sets
`completed:(res.status!=0 or res.x is None)` — timeout misclassified as
completion. Its own `test_remaining_log.txt` immediately found a new binary
m = [1,0,0,0,0,0,1,0,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,1,0,1,1,1,1,1,0,0,0,0,1,0,0,0,0,1,1,0,1,1,0,1,0,0]
(sum22, hist{0:27,1:22}) not among known76; w4 reached orbits80/81.
Reported to Pod L; no proof α≤21. Rigorous interval **21≤α(Q²)≤22**
carried from Phase 4 (0/1 support-orbit + hom UNSAT audit).
No new exact value/witness.

### 2.5 Other Phase-6 status
* Pod A topk-product conjecture searches (d=2..4, block-circulant/general)
  find no counterexample (P_top7 values huge >1; N7 P=128); no subtheta G_p
  upper witness; G_p≥B(p) lower-bound/pinching caveat from Phase 5 retained
  (arbitrary unequal-rank orthogonal projection pinching is numerically
  false; block-structured version not re-proved here). No Theta change.
* Pod E beyond boundary: KKT/stationary class and u1 face searches, local
  KKT scans; boundary counterexample above refutes closed-window TRMI; no
  all-n proof or new global in-window (s>u1) counterexample seen; no Theta
  improvement.
* Pod T w1/w5 symmetric/Krawczyk audits, w4 extend screens read; no further
  new exact certificate beyond E77_0,10,11,24 pending w3 scan.

---

## 3. Files

```
c7-v-w1/
├── README.md, README_phase5_baseline.md, submission.md,
│   submission_phase5_baseline.md, submission.json
├── shannon_calib/                 copied exact harness
├── scripts/ selftest_phase6.py, audit_phase6_claims.py,
│           audit_krawczyk40_phase6.py, audit_rho2_certificates.py,
│           audit_boundary_trmi_counterexample.py, run_all.sh,
│           build_certificates.py, selftest.py, hash_manifest.py, check_hashes.py
├── certificates/, data/
└── outputs/
    ├── selftest_phase6.json/txt, phase6_claim_audit.json/txt
    ├── krawczyk40_phase6_exact_audit.json/txt (+E77_0, E77_10_11 backups)
    ├── rho2_certificate_audit.json/txt
    ├── boundary_trmi_counterexample_audit.json/txt
    ├── phase5_hashes_baseline.json, build_certificates.txt,
    │   selftest.json/txt, hashes.json, check_hashes.txt
```

**Final:** no complete proof, no equality, no strict asymptotic bound.
TRMI(1/8) closed-window refuted at boundary (verified exact minimizer);
H3 with C≤5/4 rigorously false (w1 cert), w4 cert kills F2(Q)<θQ route;
Q_H² interval stays [21,22]; 4 more symmetric Krawczyk40 Q≥4 seals accepted.
