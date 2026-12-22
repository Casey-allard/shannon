# Pod E — Phase 65 brief (goal round 64): global stochastic/anneal/evolution over rank5 hitting K≤F7^15 starting from n12 D153⊕line and mutations; evaluate R_phi; seek below .711578943243 or ≤0

**Phase 65 · task-254 · timeline tree-6be26c8968d658d3.** Roster roles w1 search, w2 independent search/order, w3 theory/verify, w5 PTC audit. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase65/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Starting point (verified Phase63)

n12 D153 newest RREF rows (rank4):
`[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]` (D153,Rphi .559088280290,R2 .334066366978,RJ .251794567453,Rfull−.144404680290).
Pad with 3 zeros; add line L=(1,2,3) as 5th row: `K15_0 = [row0..3 |0,0,0]` plus `[0^12 |1,2,3]`. Rank5,D=153*3=459,hitting bad0/16807 total (16806 nonzero),Rphi `.7115789432432664–.7115789432695`,R2 `.4153175780676195`,RJ `.3330457785412735`,Rfull `−.0631534692015512`,H−L1.4701731768522617. Beats old n15 D141×line .721743971163. Task: search general rank5 K≤F7^15, **not restricted to shears/extensions**, for Rphi below `.711578943243` or ≤0.

## Search design

Space Gr(5,15)(F7), K rows 5×15 RREF; hitting = every nonzero of 7^5−1=16806 codewords hits box (bad0); rank5. Exact evaluator reuse prior n15 code: `runs/phase51/pod_e_entropy/members/c7-e-w1/scripts/n15_shear_scan.py` plus entropy_lib/phi_collision; or phase53/54/63 w5 harness; exact φ(C) two-level, D-trie. Order matters for Rphi (prefix); coordinate permutations preserve hitting/rank and D relabeled but change sequential Rphi/R2/RJ; optimize order separately (swaps/SA).
Mutations: single/multi-entry edits in RREF/generator then re-RREF; row replacement/recombination/crossover between parents; column shear/swaps; coordinate permutations/insertions/reversals; structured seeds (D153⊕line and variants/products) + random repaired starts. Reject/repair rank<5/hitting violations. Evolutionary population with elitism/diversity/archive + simulated annealing/tabu multi-start; alternating subspace and order moves. Exact high precision (avoid φ-grid offsets ~e−6; evaluate best exact). Substantial budget: many thousands of proposals/valid candidates, multiple restarts; checkpoint archive best rows/permutation/D/hitting proof. Seek below record or≤0; any new best must be exact validated rank5/hitting bad0/16806/D/Rphi/R2. Stochastic search not global proof; report honest budget/coverage.

## Deliverables

Root `PHASE65_RESULTS.md/json`,`BLOCKER.md`,`LEDGER.md`,`ROSTER.json`,`POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/. w1/w2/w3/w5 files.
