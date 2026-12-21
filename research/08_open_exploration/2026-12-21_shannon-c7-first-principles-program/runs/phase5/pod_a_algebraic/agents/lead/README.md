# c7-pod-a (lead) — Phase 5

**Task:** shared task-75 (`solve-p5-a`), tree-6be26c8968d658d3.
**Scope:** G_p(C7) for p<0.6162986961.

## Lead contributions
- `scripts/gp_pinching_dp2.py` → `outputs/gp_pinching_dp2.json`: DP over all
  induced subgraphs of C7 using partition pinching `k^{p-1}`, component
  additivity `G_p(G⊔H)=G_p(G)+G_p(H)`, bases `G_p(independent_m)=m`,
  `G_p(K2)=2^p`, block identity `|S|^p`, α; reproduces lead value and
  threshold p*≈0.123818.
- `scripts/gp_partition_bound_closed.py` → `outputs/gp_partition_bound_closed.json`:
  explicit closed form `G_p(C7)≥B(p)=2^{p−1}(5+2^p)` from partition
  `{0,2,4,5}|{1,3,6}`; solves `B(p*)=θ` ⇔
  `p*=log₂((√(25+8θ)−5)/2)=0.12381820485186351…`; numeric pinching validation
  2000 random unequal-rank projections, 0 violations.
- Integration of worker results: `PHASE5_RESULTS.md`, `PHASE5_BLOCKER.md`,
  `PHASE5_LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`.
