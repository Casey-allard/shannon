# c7-pod-e — Phase 30 lead (n15 5D hitting-plane search: R2/R_phi positive; best n15 R2 .0370378667, Rphi .7775326458; no n15 improvement over n9 minima)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-158` · **Phase:** 30 (goal round 29)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-158; created phase-30 dir + `PHASE30_BRIEF.md`; reactivated
   same five workers for n15 5D hitting K search and D-trie evaluation.
2. w2 268 n15 hitting 5D K (8 direct-sum bases+160 triangular shears
   n9shear⊕K6/K*+100 random shears K6⊕K6⊕line; D363–507): no R2≤0/no Rphi≤0.
   Min R2 `+.037037866742` at direct K*⊕n9shear D429 (Rphi .8446261533);
   w2 min Rphi `+.808879819899` at K*⊕K*⊕line D363 (superseded). min R_J
   −.041220690059; min R_full −.693963327863 shear_lead_lead_20.
3. w4 311 shears/335 hits/320 rows around5 bases: min R2 `.037037866742`
   K*+n9best; overall n15 min Rphi `+.777532645768` at
   n12(K*+2lines)+line_sh26 D363 (R2 .283953109013,Rfull .177593433246);
   negative lists empty. w1/w5 MITM D-trie direct sums verified
   (K6⊕n9shear .196544232/.845251625; K*⊕n9shear .037037867/.844626153;
   K6⊕K6⊕L3 .461758157/.810130764; K*⊕K*⊕L3 .142745427/.808879819;
   Hline^5 .406256055/.762453315); H−L 10ln7−15lnθ=1.470173176852.
4. w3 PG(4,7) theory/upper-block shears; direct sums positive; mechanism R2
   fragile .00629/Rphi robust .42968, dimension not monotone. Compared n9
   shear R2 .006290758767/Rphi .429682791: **n15 best R2 .0370378667 > n9
   .00629076; n15 best Rphi .777532646 > n9 .42968279; no n15 improvement.**
5. Synthesized `PHASE30_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase30_summary.json`.

## Outcome

- **n15 search: no R2/Rphi≤0; all positive; R_J/R_full negative relaxations
  only; no improvement over n9; coverage limited; no all-n proof.**
- Missing R2/Rphi≥c n or true gap; no invalid support-E L; no unconditional
  Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase30_summary.json`.
Root: `PHASE30_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE30_BRIEF.md`.
