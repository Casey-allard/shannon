# c7-v-w1 — Phase-8 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 8. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-91. **Write scope:** only
`runs/phase8/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase7_baseline.md`, `submission_phase7_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried **21≤α(Q_H²)≤22**; theta-tightness OPEN.

## 1. Entropy-floor / weak-TRMI audit

* **Entropy floors H≥(2/3)n ln7 and H≥(17/16)L_n for window global minimizers
  remain UNPROVED; no in-window counterexample found.** Pod E w1
  `entropy_floor_candidate.json`: 10 in-window rows all hold, min margin
  4.44e-16 at u1 hyperplane/H deformation equality; only outside-window
  crystals s=.7/.8 fail (as expected). Pod E w2 face search 0 violations
  (n1 minH1.5276, n2 minH2.9010, n3 minH3.8918); Pod E w4 entropy gaps:
  tightest H−(17/16)L +.069173 at u1 hyperplane, H−(2/3)nln7 min0, global n3
  search margins +.43–.48; Pod S w3 sampling no violation (n1 best1.5276,n2
  best2.8465). No proof in audited READMEs/outputs.
* **Rigorous conditional integration values consistent and conditional only.**
  Pod E w1 `rigorous_conditional_integration.json` intervals: β=1/16
  I[0.0010612941,0.0010619013] UB3.3141480544; 1/32 UB3.3161364819;
  .05 UB3.3149817923; .09 UB3.3121615592; .081732 UB3.3127793430;
  .005 UB3.3174837906; all upper<θ. Own point integrals lie inside all six
  intervals and between theorem lower/upper bounds. Own conditional audit:
  1/8→3.3093664483; 1/16→3.3141470181; .05→3.3149810207; .005→3.3174837470;
  .001→3.3176369970. Boundary caps β≤.093411091947. No positive-β proof.
* **Linear K family carried:** Wp=θ^{-n}1 exact; k≤n/3 polynomial bound;
  ratio≥0.0817265571>0; ratio→0 impossible for linear K, nonlinear open.
* Pod S w5 face cert ranks/dims independently match exact character counts:
  n2 rank24=5²−1,kernel25,affine24; n3 rank124,kernel219,affine218.
  Analytic H≥nlnθ weaker than target; exact dimension only.

## 2. α(Q_H²) / Pod L

* w1 `p8_highs_result.json`: HighsModelStatus.kTimeLimit, time180.2s,
  nodes3590, cuts11748, has_x=false — no α≤21 proof.
* w4 m0eq1/split_k runs all kTimeLimit; found_m all-zero artifacts not
  feasible; not cited. w5 2.24M SA steps found0 new feasible patterns;
  MILP random samples all in raw90 and all lifts UNSAT; no SAT lift.
* w3 binary searches no completed claim; no new exact orbit enumeration.
* Carried rigorous **21≤α(Q_H²)≤22**; exact open; no 22-set witness and no
  valid exact21 proof.

## 3. Receipts

`outputs/selftest_phase8.json`, `outputs/phase8_claim_audit.json`,
`outputs/entropy_floor_phase8_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.
