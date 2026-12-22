# Phase 85 synthesis — n15 D563 holds; no n30/n36 propagation

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-85 ledger: 39 candidate entries, **0 solution claims**.

## n15 D563 holds

Current n15 record: `R_phi=.6874849560509863193…`, rank5,
piv [0,1,2,5,9], D563, hitting all 16,806 nonzero words.

- Pod E w1 exhaustive single-column replacements: 17,748 feasible
  hitting evals across all 15 columns, no improvement; its top raw float
  `.6874849560509859` was 4.2e−16 below baseline only by rounding.
  Independent Decimal100 audit gives candidate `…6327` vs baseline
  `…6325`, i.e. `+2e−109` **above** baseline — exact tie, not a record.
- Pod E w2 exhaustive sign-quotient sweep: 8,881 reps, no improvement.
- Pod E w3: baseline 102/102, guidance 55/55, probes 30/30; final
  propagation check 53/53 pass.
- Pod S w1/w4: partial/complete structural runs (20,080 proposals,
  8,559 rank5 candidates; 750 independent full evals) no lower.
- Pod S w2/w3: order searches identity best; all valid structural
  probes worse, gauges exact ties.
- Pod V w5: 148 distinct RREFs audited; 73 near-band all exact Decimal
  ties; 0 strictly lower, 0 invalid.

No n15 improvement means n30 = n15² `1.3749699121019736` and n36 = n21
D7721 ⊕ n15 `1.6343827662191055` are unchanged; n45 does not use n15.
No R_phi≤0 and no negative R2; R_phi remains the sole live positive
entropy relaxation.
