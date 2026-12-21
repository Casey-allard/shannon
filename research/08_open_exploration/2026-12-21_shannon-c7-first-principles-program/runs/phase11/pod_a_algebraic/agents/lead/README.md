# c7-pod-a (lead) — Phase 11

**Task:** shared task-102 (`solve-p11-a`), tree-6be26c8968d658d3.
**Scope:** exact n=2 global certification / entropy-gap attack.

## Lead contributions
- `scripts/phase11_gap_summary.py` → `outputs/phase11_gap_summary.json`:
  compiles exact rational n=2 KKT candidates (w1/w2/w4) and DNN/K1 lower
  bounds (w2/w4), reports gaps: .56 gap(K1)=8.2635e−5, .58=3.1079e−4,
  .60=4.9190e−4; DNN gaps .56=3.110e−4, .58=1.413e−3, .60=2.406e−3.
- Integration of w1–w5 results into `PHASE11_RESULTS.md`,
  `PHASE11_BLOCKER.md`, `PHASE11_LEDGER.md`, `ROSTER.json`,
  `POD_REPORT.md/json`.
