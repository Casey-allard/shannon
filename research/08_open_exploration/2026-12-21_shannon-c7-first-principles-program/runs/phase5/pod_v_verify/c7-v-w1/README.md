# c7-v-w1 — Phase-5 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 5 (goal round 4), shared task-77,
tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase5/pod_v_verify/c7-v-w1/`; phase0–4 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs copied: `README_phase4_baseline.md`,
`submission_phase4_baseline.md`; phase-4 hash baseline in
`outputs/phase4_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict asymptotic
bound Θ(Q_H)<θ(Q_H). Corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried rigorous finite α(Q_H²) interval from Phase 4 (fully audited in
phase-4 baseline): **21 ≤ α(Q_H²) ≤ 22**, exact open in {21,22}. Phase-5 Pod L
found no 22-set and no complete proof of α≤21; interval unchanged.
Theta-tightness of Q_H remains OPEN.

Phase-5 new independently verified exact results:

* **E77_17_rank(7,7,7)_sz32 Krawczyk64 accepted:** own exact-rational Fraction
  interval verification on all 64 equations gives strict K(X)⊂int(X) with
  min exact margin **≈2.183927373258343e-7** (r=1/500000, Bden1e8, center
  den1e6; r=1e-6 attempt failed, r=5e-7 passes). Hence Q(T)≥4 for E77_17.
  Combined with phase-4 accepted E77_8,E77_9,E77_20,E77_30, **five hard 77
  escape tensors have Q(T)≥4 accepted computer-assisted exact**.
* **All 11 Pod T w2 A=B block-ansatz rational certificates independently
  verified exactly over Q** by own contraction: previous 8 (P3rec6, P3rec8,
  P3rec10, P3rec11, P3rec13, P3rec15, E77_2, coordblock_p3_23_ones) plus new
  **P3rec9 (mode [0,1,2]), E77_7 ([0,2,1]), E77_17 ([0,1,2])**; A=B block
  rows, rational C rows; (A⊗B⊗C)T=D4 exactly; all valid. Remaining hard
  certificate-less set per w2 (9): E77_0,E77_6,E77_10,E77_11,E77_13,E77_16,
  E77_24,E77_28,F567_O34_allones — numeric-only. No Q(T)=3, no Q~<θ, no new H.
* **Carried baseline re-verified:** all 8 Q_H α=4, ω=8, counts
  [1,49,539,1372,735,0], λ_min=−1−3y mult6, exact θ(Q_H)=θ³/7 in Q(y);
  G_p N7 d=2 clique baseline (p=1/200≈3.512151>θ, p=1/2≈4.949747>θ).

---

## 2. Audits of nontrivial Phase-5 claims

### Pod S H3 incompatibility — arithmetic exact, upper bound only numerical
`w5_h3_verify/outputs/h3_cert.json` computes with exact Fractions
`21/r_upper² ≈1.3082015799 > θ(Q)/4≈1.3041886882` for
`r_upper=4.006566105809835`, and concludes any H3 constant C≥1.30820, so the
Phase-4 `C<1.3041887`/`C=5/4` route is dead. **Audit qualification:** the
arithmetic is correct, and α(Q²)≥21 is exact, **but r_upper=4.0065661058 comes
from a numerical SDP dual** (CLARABEL/SCS, min eigenvalue ~8.24e-6, stationarity
residual ~0.00656), not from an exact rational PSD certificate or interval
eigenvalue proof. Hence the incompatibility is **rigorous only conditionally on
ρ₂(Q)≤4.0065661058**; it is numerical evidence, not an exact proof that H3
cannot have C<θ(Q)/4. If ρ₂(Q)=4 exactly, the forced lower is 21/16=1.3125.
H3 itself remains open; no Θ(C7) or Θ(Q_H) bound is proved. `w3_h3_upper` gives
a dimensional pair bound/formulas (read; no new exact strict Q separation).
No new spectral point <θ(Q_H) in audited Pod S outputs.

### Pod A G_p — no subtheta witness; pinching caveat
* Phase-5 outputs remain **lower-bound** work: lead closed-form
  `B(p)=2^{p-1}(5+2^p)` (from partition pinching on 7 blocks with component
  additivity and G_p(K2)=2^p), threshold p≈0.1238182 where B(p)≥θ(C7); numeric
  DP values and pinching tests recorded. This raises the proved lower-bound
  range for G_p(C7) (e.g. p≥0.123818) but is **not an upper bound**: no
  G_p<θ witness, no subtheta matrix, no proof G_p≥θ for all p in (0,1), no
  improvement to Θ(C7). N7 baseline remains G_p≤3.5·2^p>θ.
* **Important audit finding:** w5 `pinching_dp_verify.json` tests the stated
  inequality for *arbitrary unequal-rank orthogonal projections* and reports
  violations: p=0.01 max ratio 2.217, p=0.05 1.521, p=0.10 1.085 (`all_valid:
  false`). So the **general arbitrary-projection pinching inequality as worded
  is false**. The lead's closed-form/DP bound uses block-diagonal pinching on
  block matrices (each class selects whole d×d blocks); lead/w5 numeric tests
  of that block-structured version show 0 violations (2000 trials) and the DP
  reproduces lead's threshold. We did not independently prove the block-
  structured pinching theorem here; the lower-bound improvement should be
  cited only with the block-structured theorem/proof, never as the false
  arbitrary-projection statement. No subtheta claim depends on it.

### Pod L α(Q_H²) — no new exact value
Phase-5 ILS searches (`q2_ils_s11..14` TL300, seed20) produced no result yet;
w1/w5 tested 22-supports: one binary support UNSAT for hom; `sample_patterns22`
several sample supports UNSAT (nodes23–101); `search22.json` tested 272 of
3388 candidate supports, found=false, edge count112–120; `orbits22.json`
groups 3381 candidates into12 Aut orbit reps. No claim of α≤21 is established
(all 22 row-fibre integer patterns incl. rows m_x≥2 must be excluded, not
just binary 22-supports). No 22-set witness found. **Carried interval remains
21≤α(Q_H²)≤22**; exact open. No new strict multiplicative bound; θ(G') SDP
still unsolved.

### Pod E / Pod T / other
* Pod E: stationary/KKT tests n=1 exact local classes, n=2/n=3 local KKT scans,
  exact rational KKT checks and candidate TRMI/RENYI margins reported; no
  all-n proof of TRMI/RENYI and no certified-global in-window counterexample
  seen in audited outputs. EOH stays out of scope. No Θ improvement.
* Pod T p5 extra rank search: no further rank64 besides E77_17; P3rec9/E77_7
  exact via block certs, not Krawczyk. Remaining nine no exact cert; no
  Q(T)=3 or Q~<θ.
* Pod L w2 consolidation: no new strict multiplicative bound below θ(Q_H),
  theta(G') block SDP not solved.

---

## 3. Receipts / files

```
c7-v-w1/
├── README.md, README_phase4_baseline.md, submission.md,
│   submission_phase4_baseline.md, submission.json
├── shannon_calib/                 copied phase-4 exact harness
├── scripts/ selftest_phase5.py, audit_phase5_claims.py,
│           audit_krawczyk64_exact.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py
├── certificates/, data/
└── outputs/
    ├── selftest_phase5.json/txt
    ├── phase5_claim_audit.json/txt
    ├── krawczyk64_exact_audit.json/txt        E77_17 exact-rational ACCEPT
    ├── phase5_block_cert_audit.json           11 block certs exact verified
    ├── phase4_hashes_baseline.json, build_certificates.txt,
    │   selftest.json/txt, hashes.json, check_hashes.txt
```

**Final:** no complete proof, no equality/strict asymptotic bound. New exact:
E77_17 Q≥4 exact-rational, 11 block-ansatz Q≥4 exact over Q; five E77 tensors
total exact sealed. Carried finite α(Q_H²)∈{21,22}. H3 "C=5/4 dead" is at best
conditional on a numerical ρ₂ upper bound; pinching claim needs the block-
structured (not arbitrary-projection) statement; G_p subtheta remains open.
