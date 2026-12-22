# Pod E — Phase 39 brief (goal round 38): general 7D hitting K≤F7^21 via greedy/random column covers + local moves; evaluate R2/Rphi

**Program:** Shannon C7 first-principles program · **Phase:** 39 (goal round 38)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-185` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase39/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**Build general 7D hitting subspaces `K≤F7^21`** via **greedy/random column
covers** and **local Grassmannian/hitting-preserving moves**; evaluate R2/Rphi
via MITM D-trie; **seek below n9 `.006290758767`/`.429682791149` or ≤0**.
Deliver PHASE39_RESULTS/blocker/ledger. No unconditional Theta claim; EOH
out of scope.

## Setup / baselines

- K 7x21 over F7, dim7, hitting{3,4}: every nonzero k∈F7^7 (823542 vectors;
  PG(6,7)137257 points) has some coordinate i with ℓ_i(k)=k·col_i∈{3,4}.
  Equivalent K∩{0,±1,±2}^21={0}, K⊂A21; K⊥ size7^14=678,223,072,849;
  uniform K⊥ exact P21 u1 minimizer; H−L `14ln7−21lnθ=2.058242447593`.
- n21 best known: w2 Phase36 min R2 `+.050201623218` at
  n9best+2×n6R2min (D4719; Rphi1.171275675) and w1 n12best+n9best same;
  min Rphi `+1.011856245252` at 2×n9 Rphimin+line D5043 (R2 .604154186).
  Direct sums positive; shears limited. n9 best R2 `.006290758767`/Rphi
  `.429682791149` remain global tested minima; no R2/Rphi≤0 anywhere.
- General K construction: 21 columns ℓ_i∈(F7^7)* cover 823542 nonzero
  vectors. Random iid columns: per-vector coverage (1−(5/7)^21)≈.9997;
  expected uncovered ≈823542*(5/7)^21≈233 → use greedy set cover/repair/
  local search on uncovered mask. Bitmask over823542 vectors (Python int
  100KB/column) or per-vector incremental counts; coordinate/row ops basis
  change GL(7,7) no K change; hitting must test all vectors.
- Local moves on 7D K: RREF pivot/free-entry edits, column swaps/perms,
  generator row replacement, triangular upper-block shears, random column
  cover replacement; preserve/recover hitting.

## Phase-39 tasks

1. **w1:** implement efficient hitting test (823542 vectors, bitsets) and
   greedy/random column-cover construction of general 7D hitting K; extend
   n21 MITM10+11 D-trie to arbitrary K (row law/translation invariance);
   verify direct-sum baselines; report constructed Ks/coverage/timing.
2. **w2:** construct multiple general 7D hitting K via greedy/random covers
   and local Grassmannian moves; evaluate R2/Rphi via MITM D-trie; seek below
   n9 or ≤0; report bases/columns/R2/Rphi/D/coverage.
3. **w3:** theory: random/greedy covering probabilities/expected uncovered
   823542*(5/7)^21; hitting-preserving move classes; RREF geometry; why
   general K might lower R2; no obstruction proof; no overclaim.
4. **w4:** independent general construction/local search: greedy set cover
   repair, local moves/shears/swaps, optimize R2/Rphi; seek drop/≤0; report
   minima/coverage.
5. **w5:** PTC audit: independent hitting/D-trie of best Ks, audit w1–w4
   constructions/values/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE39_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
