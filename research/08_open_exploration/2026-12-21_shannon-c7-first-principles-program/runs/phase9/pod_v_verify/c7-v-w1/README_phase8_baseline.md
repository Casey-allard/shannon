# c7-v-w1 — Phase-8 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 8 (goal round 7), shared task-91,
tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase8/pod_v_verify/c7-v-w1/`; phase0–7 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase7_baseline.md`, `submission_phase7_baseline.md`;
phase7 hash baseline `outputs/phase7_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-8 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

Phase-8 focus status:
* **Entropy floor H≥(2/3)n ln7 and H≥(17/16)L_n for window global minimizers
  remain UNPROVED; no in-window counterexample found.** All 10 in-window
  candidates tested (incl. u1 hyperplane/H deformation equality, S62, S65,
  p*, S20, exact n=1) satisfy both; only the two certified-global crystals
  outside the window (s=.7,.8) fail, as expected. Pod E w1 README “UNPROVED”,
  w2 “negative-coverage”, w4 “partial / negative counterexample search”;
  Pod S w3 face sampling no violation. No proof in audited outputs.
* **Weak-TRMI positive β remains UNPROVED; no ratio→0 counterexample.**
  Rigorous conditional integration intervals for β=1/16,1/32,.05,.09,.081732,
  .005 all give conditional Θ upper <θ (conditional on unproved TRMI(β));
  boundary hyperplane caps β≤.093411091947. Linear-K family has exact
  identities, rate k≤n/3, ratio≥0.0817265571>0 (Phase-7 proof carried).
* **α(Q_H²) stays rigorously 21≤α≤22; no 22-set and no valid α≤21 proof.**
  Phase-8 Pod L: w1 `p8_highs_result.json` status `HighsModelStatus.kTimeLimit`
  (time180.2s, nodes3590, cuts11748, has_x=false); w4 split runs time limits;
  w5 2.24M SA steps/MILP samples found 0 new feasible patterns, known90 all
  UNSAT; known enumeration incomplete. Carried interval [21,22].

---

## 2. Independent audit of entropy/conditional claims

`scripts/audit_entropy_floor_phase8.py` → `outputs/entropy_floor_phase8_audit.json`.

### Rigorous conditional integration (Pod E w1 phase8 output)
Pod E `rigorous_conditional_integration.json` gives interval enclosures of
`I=∫x_β/s ds` and conditional Θ bounds for β:
| β | Pod E I interval | Pod E conditional Θ upper | own point I/value inside? |
| ---: | :--- | ---: | :--- |
| 1/16 | [0.0010612941,0.0010619013] | 3.3141480544 | yes (I=.0010616068) |
| 1/32 | [0.0004614926,0.0004617375] | 3.3161364819 | yes |
| .05 | [0.0008097565,0.0008102081] | 3.3149817923 | yes (I=.0008099892) |
| .09 | [0.0016608723,0.0016618655] | 3.3121615592 | yes |
| .081732 | [0.0014743699,0.0014752410] | 3.3127793430 | yes |
| .005 | [5.52864e-5,5.53117e-5] | 3.3174837906 | yes (I=5.52995e-5) |

For all six, our independent point estimate lies inside Pod E's I interval and
between Pod E's conditional theorem lower/upper Θ bounds; upper<θ. This
verifies consistency/rigor of the conditional intervals, **not** TRMI(β).
Our own conditional audit (`audit_weak_trmi_conditional.py`) matches values:
1/8→3.3093664483; 1/16→3.3141470181; .05→3.3149810207; .005→3.3174837470;
.001→3.3176369970. Boundary hyperplane caps β≤.093411091947.

### Entropy floor candidate checks
Pod E w1 `entropy_floor_candidate.json`: 12 rows, **10 in-window rows all
hold H≥(17/16)L_n and H≥(2/3)n ln7**; minimum margin 4.44e-16 at u1
hyperplane/H deformation equality; only `n2 crystal outside s=.7/.8` fail
(margins -0.1128/-0.1270). Pod E w4 `entropy_gap_table`: tightest H−(17/16)L
margin +.06917303 at u1 hyperplane; H−(2/3)nln7 min0; no in-window failure.
Pod E w2 face search n1/n2/n3 sampled points: 0 violations (n1 minH1.5276,
n2 minH2.9010, n3 minH3.8918); Pod S w3 face sampling n1 best1.5276,n2
best2.8465; no H below target. Pod E w4 global n3 search: H≈4.35–4.37,
margins to target +.43–+.48; no violation. No proof of either floor exists.

### Face dimensions / weak-TRMI
Pod S w5 `face_cert.json`: n=2 rank24=5²−1, kernel dim25=7²−5²+1, affine dim24;
n=3 rank124=5³−1, kernel219=7³−5³+1, affine218. Own audit confirms these
match the exact character-count formulas here: characters indexed by B^n\{0}
(|B|=5) are distinct and linearly independent on F7^n ⇒ rank5^n−1, kernel
dim7^n−5^n+1, affine face dim7^n−5^n. This is exact dimension bookkeeping;
analytic bound H≥n lnθ is weaker than target H≥(2/3)n ln7; no entropy-floor
proof. Phase-7 linear-K bound/ratios carried unchanged.

---

## 3. α(Q_H²) Phase-8 evidence (no exact value)

* Pod L w1 `outputs/p8_highs_result.json`: status `HighsModelStatus.kTimeLimit`,
  time180.2s, nodes3590, primal/dual status0, has_x=false, cuts11748. No
  α≤21 proof.
* w4 `m0eq1_test.json` (90 reps, cuts10646) and `split_k.json` k=0/k=1 both
  HiGHS time limits; reported found_m all-zero vectors are artifacts of no
  incumbent/timeout, not feasible solutions (not cited).
* w5 `p8_summary.txt`: known90 orbits (23912 raw Aut images), collected171
  patterns all covered; 2.24M SA steps found0 new feasible patterns; MILP
  random sampling 5 patterns all in raw90 and all lifts UNSAT; no SAT lift.
* w3 compiled binary searches / x0 limited logs yielded no completed claim;
  raw/binary outputs empty at snapshot. Interval carried **21≤α(Q_H²)≤22**;
  no 22-set witness, no valid exact21 proof. Exact value open.

---

## 4. Receipts / files

```
c7-v-w1/
├── README.md, README_phase7_baseline.md, submission.md,
│   submission_phase7_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase8.py, audit_phase8_claims.py,
│           audit_entropy_floor_phase8.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py
└── outputs/ selftest_phase8.json/txt, phase8_claim_audit.json/txt,
    entropy_floor_phase8_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase7_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Entropy-floor
lemmas UNPROVED with no in-window counterexample; positive weak-TRMI β
UNPROVED, conditional integration intervals consistent and all <θ, boundary
caps β≤.093411091947, linear-K ratio→0 impossible; α(Q_H²) remains [21,22]
with only timeout-based no-result solvers in Phase 8. Corridor unchanged.
