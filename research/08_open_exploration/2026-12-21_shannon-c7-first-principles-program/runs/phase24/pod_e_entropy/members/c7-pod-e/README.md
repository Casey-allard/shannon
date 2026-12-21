# c7-pod-e — Phase 24 lead (B1 positive wider P2 samples, new min .1703205; no counterexample; no exact proof/SOS/interval cert)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-141` · **Phase:** 24 (goal round 23)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-141; created phase-24 dir + `PHASE24_BRIEF.md`; reactivated
   same five workers to prove B1≥0 on P2 dim24 or find counterexample.
2. Collected wider P2 search: w2 1488 points no B1≤0, **new min B1
   `.1703205175864` at LP_1 support25** (below prior `.17877708`, 22 points
   below prior); w4 800 LP vertices min `.171582641566` V125; w1 900 vertices
   min `.1725107027`; w3 250 vertices min `.180068997`. p2 remains sampled min
   B2/R_J `.2261146694/.2346965315`, B1 `.1810922014`.
3. All B1≤B2≤R_J verified; B1 fails H n3/H×H (not P2); p2 not B1 min but min
   B2/R_J. B1 new minima positive.
4. w3 rational B1 formula and 198/198 concave-like vertex segments empirical,
   no concavity theorem/full vertex enumeration; w5 flagged earlier w3 fixed-p2
   EC-duplication bug (B1 .292036566), w3 corrected output to p2 B1 .181092201;
   w5/w2/w4 values unaffected. No rational/algebraic SOS/Handelman/interval
   B&B/dual certificate; no counterexample.
5. Synthesized `PHASE24_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase24_summary.json`.

## Outcome

- **B1 positive on all wider P2 samples; new min `.1703205`; no B1≤0; no
  certified counterexample. p2 still sampled min B2/R_J.**
- **No exact proof B1≥0 on P2; no SOS/interval/concavity proof; vertex
  enumeration incomplete.** Missing exact proof/counterexample; even P2 proof
  not global H/all-n. If uniform R_J≥c n (or B2/B1) proved ⇒ positive weak
  TRMI and conditional Θ<θ; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase24_summary.json`.
Root: `PHASE24_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE24_BRIEF.md`.
