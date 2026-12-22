# Pod E — Phase 59 brief (goal round 58): COMPLETE ALL 117649 F7^6 n21 shears from n18 record n9C1² (.859365582298), evaluating R_phi; chunked background workers to completion, NO PARTIAL; seek below n18 record or counterexample

**Phase 59 · task-236 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase59/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Task — must finish all117649, not partial

Phase53 partial: w1 parallel8-worker computed only2500/58825 canonical rows in38.1s before being killed; projected full~900s. **This round run the full scan to completion** using background/chunked workers, checkpoints/resume, no premature kill. Phase53 w1 scripts/outputs `runs/phase53/pod_e_entropy/members/c7-e-w1/scripts/n21_shear_scan.py` (and outputs) are the starting implementation; Phase53 w2 `runs/phase53/.../c7-e-w2/scripts` has DP evaluator (single-core~0.66–0.82s/eval; too slow naively; optimize/parallelize if possible). w1's multiprocessing chunk scan reached ~66 canonical rows/s (8 cores); full58825 canonical ~15 min; block/split/cache to finish. Do NOT stop after time slice: persist rows/progress, resume from checkpoint in next invocation, and wait for all chunks.

Construction (verified Phase53): Base1 n18 n9C1² K rows block diag of n9 C1 K=`[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` (rank6,D1681,R2 .522902975303,Rphi .859365582298). n21 shears s∈F7^6=117649: K21 rows i=1..6 `[K18_i | s_i w]` plus `[0^18|L]`, L=(1,2,3), V=(1,1,6), w=3^{-1}V=(5,5,2). s=0 product K18⊕line gives n21 old record D5043,Rphi1.011856245252 (above n18 record .859365582298). Symmetry s↔−s maps Rphi equal (Phase53 verified5 pairs maxdiff1.8e−15) ⇒ **58825 canonical classes**: s=0 + (117649−1)/2. Every shear rank7/hitting all823542 nonzero codewords (structural; sample brute).
- **Goal:** evaluate exact R_phi/R2 (and D optionally) for ALL117649 (or all58825 canonical plus symmetric completion) from Base1; verify s=0 D5043/Rphi1.011856245252/R2.604154186392; report exact full min/max, best s/D/Rphi/R2, histogram, count below n18 record `.859365582298` and below n9 `.429682791149` and Rphi≤0; seek below n18 record or counterexample. Also check Base2 n18 shear-best D1551 only if time after Base1.
- Known Phase53 D/trie enumeration (Base1): D21 range4723–9873,268 distinct; min4723 s=((3,5,0),(3,5,0)),max9873 s=((0,0,3),(0,0,3)); Z21 constant7.832192218161; D only not Rphi. No Rphi values except s=0/partials.

## Tasks

1. **w1:** run full Base1 canonical58825 (s↔−s, or117649) to completion via background chunked multiprocessing with checkpoint/resume; exact Rphi/R2; verify s=0; report full min/max/best s/D/hist/count below n18/n9/≤0; NO PARTIAL as final.
2. **w2:** independent full scan to completion using optimized/vectorized DP/parallel approach; verify count117649/58825 and s=0; report full best/hist/timing; if genuinely too slow, deliver maximum completed coverage with checkpoint evidence and coordinate; aim completion.
3. **w3:** theory full117649 family/D/Rphi bounds/possible lowering; no overclaim.
4. **w4:** independent systematic verification scan/sample/hash of full results, best candidates recompute, orders/local if time; seek below n18/n9/≤0.
5. **w5:** PTC audit full coverage/completeness evidence, dumps, best candidates exact recompute; PASS/FAIL after full scan completes.

## Deliverables

Root `PHASE59_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
