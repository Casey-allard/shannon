# Pod E — Phase 60 brief (goal round 59): global stochastic/evolutionary search over general rank4 hitting K≤F7^12 (NOT restricted to shears/extensions) minimizing R_phi; seek below .569253308209 or ≤0; validate hitting/D

**Phase 60 · task-239 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase60/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Setup

n12 rank4 K≤F7^12 (4×12 generator rows, row space size7^4=2401,2400 nonzero codewords). Hitting: all2400 nonzero codewords hit the required box; bad=0. Reuse prior exact n12 evaluators/validators: Phase51 w1/w4/w5 scripts (`runs/phase51/pod_e_entropy/members/...`), Phase46/47/48 tools; `trie_eval`, D-trie zero-syndrome size D, φ(C) exact two-level, prefix/entropy formula Rphi=Σ Eφ(C_i)−target, R2=ΣE[−lnC_i]−target, RJ,Rfull. Known n12 R_phi record `R=569253308209` at D141 rank4 (optimized order; D141 row-space/plane). D141 optimized-order rows: `[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]` (Phase51). Base identity order D141 Rphi .573899; D141 optimized .569253308209 (D141,R2 .341589235681, target etc). Other known: n12 D171 negative-R2 witness Rphi .631184, D149 R2-negative Rphi .658238; n9 C1 .429682791149; n6 Rphi min .296847404346. Goal below n12 record `.569253308209` or Rphi≤0; any new best must be independently validated rank4, hitting bad=0/brute all2400 codewords, exact D and Rphi/R2.

**General search (NOT just n12→n15 shear/extension):** optimize over arbitrary rank4 subspaces K≤F7^12 and coordinate orders. GL4(F7) row operations leave row space/hitting/Rphi invariant (Rphi uses codewords Kx,x∈F7^4? Order of K rows? Rphi from trie states depends on row-space coordinate projections, invariant under row basis change; verify). Canonicalize to RREF (may need coordinate column permutations). Search moves/spaces: mutate/change columns/entries of RREF, replace one row/column, combine parents (crossover) then re-RREF; coordinate permutations/swaps/insertion; simulated annealing/tabu/restarts; evolutionary population with diversity/elitism; targeted neighborhoods around D141/D149/D171 and products; order optimization for each subspace (coordinate swaps etc). Maintain/reject hitting violations; repair. Report exact search budget/population/generations/evaluations/restarts/best archive paths, not just one run. Stochastic search cannot prove global minimality; report honestly if no improvement. Do not stop after tiny sample; aim substantial diverse search. No arbitrary quit; deliver best validated candidate(s) and evidence.

## Tasks

1. **w1:** build/reuse fast exact n12 evaluator+validator; evolutionary algorithm (population/crossover/mutation/RREF/order moves) over general rank4 hitting K; substantial generations/restarts; seek below .569253308209/≤0; archive best candidates/rows/D/hitting proof; report.
2. **w2:** independent stochastic/evolutionary search (different encoding/moves: simulated annealing/tabu/RREF column mutations/order swaps); validate best; seek below record/≤0; report budget/best.
3. **w3:** theory canonical RREF/GL4 invariance, coordinate order, hitting constraint geometry/neighborhoods, search-space/density guidance; no overclaim.
4. **w4:** independent evolutionary/targeted search around known D141/D149/D171 and general random RREFs; validate best candidates hitting/D/Rphi; seek below/≤0.
5. **w5:** PTC audit independent rank4/hitting brute2400/D/Rphi recompute of any claimed candidate/new best; PASS/FAIL.

## Deliverables

Root `PHASE60_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
