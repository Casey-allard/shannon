# Phase 86 synthesis — n12 D153 holds; no n33 propagation

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-86 ledger: 39 candidate entries, **0 solution claims**.

## n12 D153 holds

Current n12 record: exact Decimal180
`.559088280289615205663072590188940904…`, rank4, piv [0,1,2,3],
D153, hitting all 2,400 nonzero words.

- Pod E w2 exhaustive single-column replacements: 28,812 vectors
  screened, 1,498 sign-quotient classes; 0 strict improvements (5 ties).
  Over 138,165 proposals / 128,915 evals in SA/ILS/evolution/order runs,
  best was baseline.
- Pod E w1 exhaustive single-column replacements: 3,009+3,009+3,075
  feasible evals, 0 strict improvements.
- Pod E w3: 290/290 checks pass; 504 exact probes none better; exact
  12! subset DP proves identity is a global R_phi optimum (25,920
  optimal orders).
- Pod S w1/w4: 28,080 proposals / 11,532 rank-4 candidates and 1,626
  full-kernel evals, no lower.
- Pod S w2/w3: exhaustive structural/order/gauge probes no lower.
- Pod V w5: 728 distinct RREFs audited; 91 near-band were exact ties,
  29 higher; 0 strictly lower, 0 invalid.

Three apparent improvements were refuted: two float-low/biased candidates
were exact Decimal ties (one with a different D set but identical weight
enumerator, hence identical entropy metrics), and a flagged n33
propagation was a truncation comparison on unchanged baseline n12.
No n12 lower means n33 = n21 D7721 ⊕ n12 remains `1.5059860904577344`.
No R_phi≤0 and no negative R2; R_phi remains the sole positive entropy
relaxation.
