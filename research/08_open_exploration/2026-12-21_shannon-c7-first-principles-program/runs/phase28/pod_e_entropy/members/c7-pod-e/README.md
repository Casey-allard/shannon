# c7-pod-e — Phase 28 lead (n9 3D hitting-plane scan: R2/R_phi positive; min R2 .0168677, min Rphi .4326827; R_J/R_full negative again)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-152` · **Phase:** 28 (goal round 27)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-152; created phase-28 dir + `PHASE28_BRIEF.md`; reactivated
   same five workers to search 3D hitting K≤F7^9 and compute R2/R_phi via D-trie.
2. w2 scanned 5064 hitting 3D K (64 direct-sum reps+5000 greedy random covers):
   no R2≤0/no Rphi≤0; min R2 `+.01686774718` greedy_3113, min Rphi
   `+.43268273728` greedy_430. R_full≤0 on3604 min−.077177145; R_J≤0 on5 min
   −.000315682 (same min-R2 plane); relaxations only; H−L .882103906>0.
3. w1 D-trie exact verified n6 K/K*, n9 direct sums K6+L3 .271504684/
   .481310714; K*+L3 .111998319/.480685241; L3³ .243753633/.457471989; all
   positive; H−L `6ln7−9lnθ=.882103906111`.
4. w4 12 independent random 3D hitting planes: R2 .135556655–.529991174, Rphi
   .451954401–.760472522, all positive; Rfull negative11/12. w3 120000 trials
   found 24 indecomposable hitting K, min R2 .154401/min Rphi .470683, PG(2,7)
   covering theory; no violations. w5 PTC report **PASS 3/3**, docs present; independently verified direct sums/H−L, audited w2/w4; no R2/Rphi≤0.
5. Synthesized `PHASE28_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase28_summary.json`.

## Outcome

- **R2/R_phi remain positive on all tested n9/n6 crystals; minima n9 R2
  .0168677 (below n6 .0219554), Rphi .4326827 (n6 min .296847). No
  R2/R_phi≤0 counterexample. R_J/R_full negative possible relaxations only,
  not H−L/TRMI.** No all-n proof; missing R2/Rphi≥c n or true gap. If uniform
  R2 or Rphi≥c n proved ⇒ conditional Θ<θ; no unconditional Theta bound;
  corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase28_summary.json`.
Root: `PHASE28_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE28_BRIEF.md`.
