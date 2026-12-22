# Pod E — Phase 53 brief (goal round 52): extend n18 R_phi records (n9C1² .859365582298 and n18 shear best .866100712550) to n21 by all117649 F7^6 effective shears (or best feasible systematic scan); evaluate R_phi; seek below n21 record1.011856245252 / n9 .429682791149 / ≤0

**Phase 53 · task-227 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase53/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Context / construction

n21 = n18 rank6 K plus hitting line L=(1,2,3) dim1 ⇒ rank7 K≤F7^21; effective rank-1 shear parameters s∈F7^6 (117649), K21 rows `[K18_i | s_i w]` i=1..6 plus `[0^18|L]`, w=3^{-1}V=(5,5,2), V=(1,1,6)∈L⊥ box; s=0 gives direct product K18⊕L3. Verify against Phase52 n18 shear scripts/keystones (`runs/phase52/pod_e_entropy/members/c7-e-w2/scripts`, w1), adapting F7^5→F7^6.
- **Base1 n18 n9C1² record** Rphi `.859365582298` (D1681,rank6, n9C1 rows from Phase51/52 outputs/PHASE49; direct square). Extending by line s=0 gives n21 **current record `.859365582298+.152490662954=1.011856245252`** (D=3*1681=5043, rank7, R2 `.604154186392`), the 2×n9C1+line record.
- **Base2 n18 shear best** Rphi `.8661007125504785` at D1551 (n15 D141⊕line extended by s=(0,0,0,0,5)/(0,0,0,0,2); R2 `.513544025631`, R22 .4598486 other). Rows locate in phase52 w1/w2 outputs. Extending by line s=0 product Rphi `.8661007125504785+.152490662954=1.018591375504` > current n21 record; scanning s∈F7^6 may lower.
- n9 Rphi `.429682791149`; seek below n21 record `1.011856245252`, below n9 or Rphi≤0. Also try order variants/local if time.
- Full117649 scan feasible with efficient exact D-trie DP/parallel; s↔−s symmetry gives 58825 canonical classes if exact symmetry valid (verify); Phase52 full16807 took ~111s with6 workers; n21 per eval may be heavier (D ~thousands, codewords7^21=558545864083284007→actually rank7 nonzero7^7−1=823542 hitting check structural). "or best feasible systematic scan" if wallclock prevents full117649; report count/coverage/range honestly.

## Tasks

1. **w1:** locate bases; implement/adapt efficient exact n21 shear evaluator; full117649 (or best systematic) scan from Base1 n9C1²; verify s0 record 1.011856245252; seek below record/n9/≤0; report best s/D/Rphi/R2/coverage/timing.
2. **w2:** independent full/systematic scan from Base2 n18 shear-best D1551 (and Base1 if time); verify D/s0; seek below n21 record/n9/≤0; report.
3. **w3:** theory F7^6 shear family,117649/symmetry, D/trie/kernel/order effects, bounds/lowering; no overclaim.
4. **w4:** independent systematic/full scan both bases + order/local; seek below record/n9/≤0; report.
5. **w5:** PTC audit independent bases/n21 record s0/best candidates rank7/hitting823542/D/Rphi; PASS/FAIL.

## Deliverables

Root `PHASE53_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
