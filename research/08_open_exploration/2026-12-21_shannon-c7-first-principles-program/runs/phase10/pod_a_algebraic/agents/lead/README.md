# c7-pod-a (lead) — Phase 10

**Task:** shared task-98 (`solve-p10-a`), tree-6be26c8968d658d3.
**Scope:** independent entropy-gap / weak-TRMI attack.

## Lead contributions
- `scripts/entropy_n1.py` → `outputs/entropy_n1.json`: multistart softmax
  L-BFGS for n=1 global minimizers over s∈[u1,.6]; entropy H, L1, c=H−L1,
  gap17=H−(17/16)L1, norm², H2, Λ, ratio; all c≈.33–.42, gap17>0. Confirms
  w2's exact p1 branch; found other u1 P_1 minimizers with higher H.
- `scripts/entropy_n2.py` → `outputs/entropy_n2.json`: multistart n=2
  softmax L-BFGS; confirms non-product minimizers with m2<m1² for s>u1 and
  c/n≈.17–.26; all gap17>0. Caution: a local n2 minimum at s=.6 has lower
  entropy c≈.173 but higher energy m≈.093264>w2 exact KKT candidate
  .09325707 — not a global minimizer; only global minimizers count.
- Integration of w1–w5 results into PHASE10_RESULTS.md,
  PHASE10_BLOCKER.md, PHASE10_LEDGER.md, ROSTER.json, POD_REPORT.md/json.
