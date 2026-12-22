# Pod E — Phase 47 brief (goal round 46): optimize R_phi over orders/edits/shears/swaps from n12 R2-negative witnesses (Rphi .631/.658); seek below n9 .429682791149 or ≤0

**Phase 47 · task-209 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase47/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Context / start witnesses

Phase46: R2 positivity refuted at n12; R_phi remains positive and is now the live target. Baselines: n9 R2 `.006290758767`, **Rphi `.429682791149`**; prior best n12 Rphi `.573899143626`; Phase46 best Rphi from D171 SA/hill `.587187057785` (still above n9). Negative-R2 witnesses:
- **Witness A** (swap cols6↔11 of D171; given in PHASE46_SYNTHESIS original order): K `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`; rank4,bad0/2400,D171; R2 `−.091654324888`, Rphi `+.631184166760`, RJ `−.154220326134`, Rfull `−.200704186987`. Equivalent RREF/order in Phase46 outputs (runs/phase46/pod_e_entropy/members/c7-e-w2/outputs/02_verify_neg.json etc): RREF rows [[1,0,1,4,2,1,0,0,2,1,0,2],[0,1,2,2,3,5,0,0,6,5,0,6],[0,0,0,0,0,0,1,0,0,5,3,4],[0,0,0,0,0,0,0,1,5,1,0,4]] with order [0,1,2,3,4,5,11,7,8,9,10,6].
- **Witness B** (edit D171 row4 col7 old0→5): base D171 K `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]` original order; rank4,D149,bad0; R2 `−.012314902275`, Rphi `+.658238108061`, RJ `−.053207557049`, Rfull `−.096185111771`. Phase46 outputs include third negative D149 hillclimb R2 `−.019005533140` (Pod V) — locate in prior runs if useful.
- D171 base K lines `[4,5,0,5,2,1,1,3,4,4,0,0],...`; best Phase46 Rphi `.587187` at D171 base after hill order swaps (see phase46 w4/w2 outputs for exact order/rows). Verify witnesses using correct evaluator before optimizing.

## Task

**Optimize R_phi** (not R2) over coordinate permutations/orders, single-entry and multi-entry edits, swaps, shears (triangular/row/column/generator), local hillclimb/SA/tabu around Witness A/B and nearby crystals; every candidate verify rank4 (or intended rank) and hitting all2400 nonzero F7^4? n12 codewords (K≤F7^12, rank4 →2401 vectors,2400 nonzero), D-trie and R2/Rphi/RJ/Rfull. **Seek Rphi below n9 `.429682791149` or Rphi≤0.** Also report R2 if negative found. No approximate minima as claims; report best rows/orders/values/coverage/timing.

## Tasks

1. **w1:** load/verify witnesses A/B; all66 swaps and all288 single-entry edits from each, optimizing Rphi; coordinate hillclimb for Rphi; report best rows/orders/Rphi/R2/D/coverage/timing.
2. **w2:** independent SA/tabu/multi-start Rphi optimization over permutations+edits+swaps around A/B and D171 base; report best candidates/coverage.
3. **w3:** theory R_phi formula/order dependence vs R2; effects of negative-R2 witness mechanism; lower bound/positivity; relation to n9 target; structural obstruction or mechanism; no overclaim.
4. **w4:** independent aggressive combined order/edit/shear/local search optimizing Rphi; seek below n9 or≤0; report minima/coverage.
5. **w5:** PTC audit: independent witnesses A/B values rank/hitting/D/R2/Rphi; best candidates recompute; deterministic PASS/FAIL.

## Deliverables

Root `PHASE47_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
