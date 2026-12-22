# c7-e-w1 — Phase 39: 7D hitting-cover construction and arbitrary-K n21 D-trie (partial/honest)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 39 (`task-185`) |
| Target | Efficient hitting test over823542 nonzero F7^7 vectors; greedy/random column-cover construction of general7D hitting K; extend n21 MITM10+11 D-trie to arbitrary K; verify direct-sum baselines |
| Status | **PARTIAL: no complete general 7D hitting K constructed.** Efficient count-based hitting test/cover machinery implemented; greedy cover from fixed identity basis leaves88/78124 uncovered after14 columns (`~3.05 s` incl vector generation); local-swap repair reaches18 then stalls; simulated annealing 30k iterations best **10 uncovered** (`44.75 s` total). Rank7 guaranteed (first7 identity columns), but not yet a hitting K. Arbitrary-K n21 MITM10+11 evaluator already supports any input K and Phase36 direct-sum baselines remain verified. No n21 R2/Rphi evaluation of a new general K; no drop/negative; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase38.md](README_phase38.md), [README_phase36.md](README_phase36.md).
Natural logs.

---

## 0. Outcome in one screen

1. **Efficient hitting test (counts over all823542 nonzero F7^7 vectors):**
   precompute `V` (`823542×7` int8, generation `~0.54 s`); for a column
   `ℓ∈F7^7`, `dot=V@ℓ mod7`, coverage `∈{3,4}`; sum over21 columns gives
   counts per vector; uncovered=`count==0`. A row-space basis change GL(7,7)
   can put any7 independent columns into identity form, so WLOG
   `K=[I_7 | A]` with14 arbitrary columns `A`.
   After the7 identity columns, uncovered set is exactly
   `U0={a∈{0,1,2,5,6}^7\{0}}`, size `5^7−1=78124`; only the14 remaining
   columns need cover U0.
2. **Greedy random column cover:** candidate pool500 random nonzero columns
   per step; select column maximizing newly covered vectors of current U;
   update U. 14 steps leave **88 uncovered**; total wall including vector
   generation/greedy `3.05 s`. (Per-step remaining counts from prototype:
   `78124→55780→38822→26330→16506→11352→7062→4836→3176→2036→1218→780→410→228→88`.)
3. **Repair attempts:**
   - single-column swap search maximizing reduction on critical set
     (uncovered + newly-singletons) reduced88→18 in2 swaps, then no
     improving single swap from random pool2000 (stalled due many
     singly-covered vectors).
   - simulated annealing 30,000 proposals (replace one of14 random columns
     with random nonzero column; accept uncovered-count changes with cooling
     `T=2.0→.05`): best **10 uncovered**; total run `44.75 s`, best columns
     recorded. Rank7 is guaranteed by the first7 identity columns, but
     **hitting is not yet complete** (10 nonzero coefficient vectors remain
     uncovered).
4. **Constructed partial columns `A` (14×7) after SA best (10 uncovered):**
   ```
   [5,6,1,6,6,6,1], [2,2,3,6,2,2,2], [6,5,2,5,5,5,2],
   [4,5,2,5,5,5,1], [6,4,2,4,4,4,6], [2,6,3,6,6,6,1],
   [6,2,6,4,2,2,2], [3,2,3,5,2,2,1], [2,4,4,6,4,4,3],
   [2,2,1,6,2,2,1], [1,1,1,1,1,4,5], [2,1,2,5,1,1,1],
   [6,2,3,4,2,2,4], [6,4,2,4,4,4,4].
   ```
   `K=[I_7|A]` rows are in `outputs/hitting_cover_partial.json`; current
   uncovered count10; columns are componentwise mod7. Greedy-only columns
   not saved (state overwritten); SA best is saved.
5. **Arbitrary-K n21 MITM:** `scripts/trie21.py` from Phase36 already accepts
   any7×21 K (split10+11, syndromes F7^7 base7, trie DP). It verifies
   hitting over all823542 words and D size. Our incomplete K cannot be
   evaluated as hitting; no new n21 R2/Rphi value. Phase36 direct-sum
   baselines copied/verified (`outputs/trie21.json`):
   n12best⊕n9best D4719 `R2=.050201623218,Rphi=1.171275675179`; n9best²⊕L3
   D4563 `.093832728623/1.185353812532`; K*³⊕L3 D3993
   `.173492535014/1.137074398372`; K6³⊕L3 D6591
   `.652011630167/1.138950814632`; n12star⊕n9best D4719
   `.067784974717/1.172820731735`. All positive; no new K results.
6. **Honest status:** greedy/random cover machinery and local repair work but
   did not close the last10 uncovered vectors within time; no complete
   general hitting K generated in w1. No R2/Rphi evaluation/search on new K;
   no drop/negative claim. No proof; no unconditional Theta claim; EOH out
   of scope.

---

## 1. Cost/coverage details

- Vector set V generation `0.54 s`; greedy candidate pool500 plus14 steps
  `3.05 s` total; initial U0 `78124`.
- Greedy leftover88; swap repair best18; SA 30000 iterations total `44.75 s`,
  best10 uncovered (at iteration11296 under current cooling run it reached10,
  final best10). No hitting yet.
- Row rank7 guaranteed by identity columns; all columns nonzero.
- If completed, hitting test would be 21 column dot-products over V; MITM
  D-trie n21 cost `.67–1.19 s` per candidate as in Phase36.

---

## 2. Reproduction / artifacts

Artifacts: `outputs/hitting_cover_partial.json` (best partial columns/K,
coverage counts/timing); copied `scripts/trie21.py` and `outputs/trie21.json`
(arbitrary-K MITM + baseline verification). Prototype cover code was run in
transcript; not saved as standalone script due time; data recorded in JSON.
From member directory pinned python/CUDA used; no pycache/network/installs/git;
writes only this member directory.

---

## 3. Handoff to lead

- Honest partial: greedy cover leaves88/78124 uncovered; swap18; SA best10
  after30k (`44.75 s`); rank7 guaranteed but **not hitting**; columns saved in
  output JSON. No complete general7D hitting K; no new n21 R2/Rphi.
- Arbitrary-K MITM n21 evaluator ready (`scripts/trie21.py`) and Phase36
  direct-sum baselines verified; no drop/negative; no unconditional Theta
  claim.
