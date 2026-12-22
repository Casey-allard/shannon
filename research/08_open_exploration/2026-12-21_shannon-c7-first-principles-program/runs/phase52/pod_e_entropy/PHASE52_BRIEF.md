# Pod E — Phase 52 brief (goal round 51): scan all 16807 F7^5 effective shears extending n15 D141⊕line record to n18; evaluate R_phi; seek below n18 .859365582298 or below n9 .429682791149 or ≤0

**Phase 52 · task-224 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase52/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Context / construction

- New verified n15 Rphi record `.721743971163` = D141-optimized K12 (rank4,D141,Rphi `.569253308209`) ⊕ hitting line L3 (Rphi `.152490662954`), K15 rank5,bad0/16806,D423,R2 `.422840446770`,RJ `.349594441602`,Rfull `.033949361750`. K15 rows from Phase51 w5: `[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]`. n18 current Rphi record `.859365582298` = n9C1² direct square (D1681,rank6,bad0/117648,R2 `.522902975303`,RJ `.405259146275`,Rfull `−.094288885041`). n15record⊕line product Rphi `.874234634117`,R2 `.504091657859`,D=3*423=1269 — higher than current n18 record.
- **n18 shear extension:** likely K18={(v,φ(v)):v∈K15}⊕{(0,tL)}, L=(1,2,3) hitting, V=(1,1,6)∈L⊥ box, φ linear K15→F7³ represented φ_i=s_i w for i=1..5 (w=3^{-1}V=(5,5,2)), s∈F7^5 ⇒ **7^5=16807 effective shears**; plus row6 `[0^15|L]`; at s=0 D=3·D423=1269, product value. Verify against prior phase/extension conventions (Phase51 n15 used rank4→s∈F7^4=2401; n18 rank5→F7^5=16807). Also consider all hitting lines / order variants if time.
- Each shear: rank6/hitting all n18 nonzero codewords (7^6−1=117648), exact D-trie/D size z, Rphi/R2/RJ/Rfull. Need efficient vectorized/incremental evaluator; 16807 candidates feasible if trie reuse/optimized Python/numpy (~seconds–minutes). Verify s=0 and known values before full scan.

**Task:** scan all16807 F7^5 effective shears from n15 D141⊕line record to n18; evaluate R_phi; **seek below n18 `.859365582298` or below n9 `.429682791149` or ≤0**. Report best/shear s/D/values, histogram/coverage/timing; order variants or other lines if feasible; no approximate claimed minima; no unconditional Theta.

## Tasks

1. **w1:** locate/verify n15 K15 and F7^5 shear construction; efficient full16807 scan exact Rphi/R2/D; verify s=0 product and known records; seek below n18/n9/≤0; report.
2. **w2:** independent full16807 scan (different evaluator) from K15; exact Rphi; seek below n18/n9/≤0; report best/coverage/timing.
3. **w3:** theory n18 shear family/7^5, D/trie/kernel effects, order/additivity, bounds/lowering mechanism; relation n18 record .859365582298/n9; no overclaim.
4. **w4:** independent full scan plus order variants/best shear local search; seek below n18/n9/≤0; report.
5. **w5:** PTC audit independent K15/n18 known records, best shear full D/Rphi recompute; PASS/FAIL.

## Deliverables

Root `PHASE52_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
