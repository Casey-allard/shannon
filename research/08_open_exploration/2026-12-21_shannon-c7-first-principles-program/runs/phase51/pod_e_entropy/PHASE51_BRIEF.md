# Pod E — Phase 51 brief (goal round 50): extend n12 D141 Rphi record and n9/n12 best planes to n15 via shears/lines (343 etc) and n18 via twists; evaluate R_phi; seek below current n15 .72638980658 / n18 .859365582298 or below n9 .429682791149 / ≤0

**Phase 51 · task-221 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase51/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Context / records

- n9 Rphi-min C1 `.429682791149` (D41); n12 Rphi record `.569253308209` (D141), rows from Phase47; n12 R2-negative witnesses D171/D149; n15 current Rphi low `.726389806580` = n12bestRphi⊕line (product; Phase49 coverage correction; product n12D141⊕L3), prior `.726530195`; n18 current `.859365582298` = n9C1² direct square; n21 `1.011856245252`; n6 `.296847404346`. n9bestR2 `.006290758767`/Rphi `.516431574789`. Phase50 correction: 5 distinct n9 bases×343=1715 unique n12 shears (sixth label duplicated C1), not2058.
- Extension patterns (locate prior phase44/45/47/49 scripts for D141 rows, n15 products, n18 twists, shear/twist definitions and verified values):
  - n15 likely from n12 K (rank4) plus line L3 dim1 (rank5) with shear parameters (343 etc) over F7: e.g. K15 rows `[K12_i | s_i w]` plus `[0^12|L]`, s∈F7^3 or F7^4; or n9 base+2 lines. Reproduce known product n12D141⊕L3 value `.72638980658` first; verify rank5/hitting (n15 codewords7^5=16807, nonzero16806) and D-trie/Rphi.
  - n18 = rank6 K≤F7^18; current n9C1² (direct square, support/normal product) Rphi `.859365582298`; twists may shear/twist blocks from n12D141⊕n6/best or n9². Locate prior phase44 n18 twist construction (e.g. 341 twists/off-diagonal maps) and extend.
- Need exact Rphi/R2/RJ/Rfull/D for candidates; verify known records before scan.

## Task

Extend n12 D141 Rphi record and n9/n12 best planes to n15 via shears/lines (all343 etc) and n18 via twists; evaluate R_phi; **seek below current n15 `.726389806580` / n18 `.859365582298` or below n9 `.429682791149` / ≤0**. Also scan other n9/n12 best planes (n9bestR2, orbit5/6, n12 D141, n12 negative-R2 witnesses) as base/factor; record coverage/timing; no approximate claimed minima; no unconditional Theta.

## Tasks

1. **w1:** locate/verify n12 D141 rows and n15 shear/line extension construction; scan all343 etc n15 shears/lines from D141 + n9 best bases; exact Rphi/R2/D; seek below n15 record/n9/≤0; report.
2. **w2:** independent n15 shear scans from n12 D141/n9 best planes and n18 twist scans from n9C1²/D141+n6; exact evaluation; seek below n15 .72638980658/n18 .859365582298 or n9/≤0; report.
3. **w3:** theory n15 line/shear extension, n18 twist structure; D/trie/additivity/order; possible lower bound/drop mechanism; relation to records; no overclaim.
4. **w4:** independent aggressive n15 shears/lines + n18 twists/orders/local moves; verify rank/hitting; seek below targets; report.
5. **w5:** PTC audit independent known n15/n18 records, best candidates rank/hitting/D/Rphi; PASS/FAIL.

## Deliverables

Root `PHASE51_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
