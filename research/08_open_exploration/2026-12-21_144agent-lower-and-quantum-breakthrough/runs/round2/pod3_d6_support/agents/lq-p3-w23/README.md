# lq-p3-w23 — Round-2 R2-4 kill memo and d6 feasibility arithmetic

Pod 3 Round-2 reallocation, shared task `task-31`, tree
`tree-cf3b9aaf4be9b9c1`; write scope only this directory. No searches, no git,
no installs, no subagents.

## Deliverables

| file | contents |
|---|---|
| `ROUND2_KILL_MEMO.md` | concise R2-4 structural kill memo + exact thresholds/products + candidate comparison |
| `round2_kill_checks.py` | deterministic exact-integer script (Decimal only for display roots) |
| `round2_kill_results.json` | captured exact output; thresholds d=1..16, d6 arithmetic, products, candidate verification, kill ledger |
| `submission.json` | evidence-contract summary |

## Run

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w23
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error round2_kill_checks.py
```

## Summary

- Exact thresholds: d5 **368**, d6 **1198**, d10 **135,093**, d12 **1,434,689**
  (full d=1..16 table in results; both `M−1` fails and `M` beats checked).
- d6 base: M1120 root `3.2225747786… < B`, exact
  `1120·10^96 < 32588407547461085^6`; **78** codewords below M1198.
  M1197 root `3.2584847420… < B`; M1198 root `3.2589382857… > B`.
- Products: `368²=135,424 > 135,093` at d10; `1198²=1,435,204 > 1,434,689`
  at d12 (note 1198² lives at d12, not d10); `367²=134,689` and
  `1120²=1,254,400` are below threshold.
- Sub-baseline closure: exact integer multiplication
  `∏(M_i 10^{16d_i}) < B_NUM^D`; product rate ≤ max factor rate. Twists,
  torus equivalence and independent-base blow-ups are size-neutral/product-
  bounded; general-base blow-up small exact kills recorded, crude 3.5>B
  ceiling explicitly flagged not a universal kill.
- Observed Round-2 candidates at script time: M1119, M1120, Pod1 START M1120;
  all verified by two exact methods; best M1120, **not** a baseline beat, 78
  below threshold. No M>1120 candidate existed yet.
- No new record witness; no closed bucket 1–37 proposed/revived.
