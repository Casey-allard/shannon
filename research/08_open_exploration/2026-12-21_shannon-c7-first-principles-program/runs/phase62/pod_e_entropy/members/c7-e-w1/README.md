# c7-e-w1 — Phase 62: deepest D153 baseline verified; long order-SA and subspace evolution complete, no improvement over `.559088280290`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 62 (`task-245`) |
| Target | Verify newest D153 baseline `.559088280290`; longer multi-start anneal/evolution/broad neighborhoods+order; exact Rphi/D; seek below `.559088280290` or≤0; substantial completed budget/restarts; checkpoint/archive; report counts/best |
| Status | **COMPLETE normally, wall35.04s: baseline verified exact; all66 swaps and all288 edits exact (no Rphi lower; best R2 seen `.330688728568` positive at edit row1col2 0→2,D123,Rphi `.579516792910`); 12×2500 order-SA restarts all best baseline; subspace multi-start SA/evolution completed exact-budget1400 unique new subspaces (cache incl baseline1401,2 chains,5060 proposals, hits1506) and top6 subspaces order-refined, none better. Best overall remains newest D153 baseline `Rphi .5590882802896151`, D153,R2 `.334066366978965`,RJ `.251794567452628`,Rfull `−.14440468029020348`, trie check_hit true/rank4. No below-record Rphi; no Rphi≤0/R2≤0. Finite stochastic search; no global optimality proof; no unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase61.md](README_phase61.md), [README_phase60.md](README_phase60.md).
Natural logs; exact `trie21.trie_eval`/two-level φ (no φ-grid).

---

## 0. Baseline verified

Newest D153 RREF (order0..11):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
- rank4, hitting all2400 nonzero codewords **bad0**, `trie_eval(check_hit=True)` true.
- **D153**, **Rphi `.5590882802896151`**, **R2 `.33406636697896497`**,
  RJ `.25179456745262785`, Rfull `−.14440468029020348`,
  H−L `1.1761385414818086`, Ea `4.029036883450888`,
  target `2.3725491578988067`, Cfull `.10772813676838934`,
  Z `3.241831803464918`.
- Matches PHASE61_SYNTHESIS `.559088280290`; fresh row space distinct
  from Phase60 D153 base (weight histogram differs).

---

## 1. All66 swaps and all288 edits (completed exact)

- **All66 coordinate swaps** (fast exact group-DP order evaluator;
  identity vs trie diff `8.9e−16`; wall `.06 s`):
  - best Rphi `.559088280289616` at swap(2,6),
    order `[0,1,6,3,4,5,2,7,8,9,10,11]` — **ties baseline**;
  - worst Rphi `.9376333358052555`; **0 below baseline**;
  - best R2 `.134423450457150` at swap(2,9),
    order `[0,1,9,3,4,5,6,7,8,2,10,11]`, Rphi `.624879261513054`.
- **All288 single-entry edits** (exact trie_eval; wall `.84 s`):
  - rankfail0, hittingfail165, **feasible123**, unique rowspaces123;
  - below-baseline Rphi count **0**;
  - best Rphi tie `.5590882802896151` at row0 col0 1→6,
    D153,R2 `.3340663669789645`;
  - **best R2 seen `.3306887285682856`** at row1 col2 0→2, **D123**,
    Rphi `.579516792910169`, RJ `.280343164981439`,
    Rfull `.054371498063692`; lowers R2 but raises Rphi (positive R2).

---

## 2. Long multi-start order-SA

- 12 random-permutation restarts × 2500 iterations = **30,000 order-SA
  evaluations** (total order evaluations incl swaps/refine **37,297**);
  wall `20.03 s`.
- Moves: swap, insertion, reversal; temperature T0=.03→2e−5 geometric;
  exact `FastEV` group DP on exact D offsets.
- Every restart's best Rphi `.559088280289616`; best order is identity
  `[0..11]` baseline. **No order improves Rphi**; baseline already
  extremely stable under all tested permutations/SA.

---

## 3. Subspace multi-start SA / evolution (completed budget)

- Exact-evaluation budget `max_sub_exact=1400` new RREF hitting subspaces
  including baseline cache1401; **reached**; chains completed **2 of
  planned10** (search intentionally stopped when exact budget hit, normal
  completion, not interruption). Total proposals **5,060**:
  - chain0: 3500 proposals, hits1048, accepted170, best `.5590882802896151`;
  - chain1: 1560 proposals, hits458, accepted80, stopped at budget,
    best `.5590882802896151`.
- Moves on general rank4 RREF subspaces: single/multi-entry edits,
  column replacement, row replacement, row crossover with baseline;
  hitting check all2400 words; exact `trie_eval` for every new feasible
  unique rowspace; cache of1401 records.
- All top20 subspaces have D153 and Rphi `.5590882802896151`; no
  subspace with lower Rphi found. Mutations around the new D153 basin
  produce equivalent/higher values only.
- Top6 subspaces (including baseline) order-refined with identity +2 short
  SA restarts each (600 iters); all final best in `.5590882802896155–.616`
  (baseline identity). No lower order/subspace.

---

## 4. Budgets, best, artifacts

- **Completed counts:** all66 swaps; all288 edits (rankfail0, hitfail165,
  feasible123); order-SA12×2500; total order evals37,297; subspace
  proposals5,060; subspace exact unique incl baseline1,401; chains2;
  top6 subspaces refined; **wall35.04 s**; process completed normally
  (`DONE wall35.04 ...` in `outputs/deep_run.log`).
- **Best overall:** D153 baseline
  **Rphi `.5590882802896151`**, R2 `.33406636697896497`,
  RJ `.25179456745262785`, Rfull `−.14440468029020348`, D153, rank4,
  hitting bad0/2400, `trie_eval(check_hit=True)` true.
- **Best R2 seen:** `.3306887285682856` (edit row1 col2 0→2,D123,
  Rphi `.579516792910169`) — positive, not lower Rphi.
- **vs record:** improvement0; `below_record=False`; **no Rphi below
  `.5590882802896151`**; **no Rphi≤0**, no R2≤0; positive above n9
  `.429682791149`.
- Artifacts: `outputs/n12_deep_search.json` (full baseline, swaps rows,
  edits rows, order-SA restart histories, subspace chains/history/top20,
  refined top6, budgets, status complete, SHA-256
  `a48b38cd0810cb798844adbada2402d58de2d82c0700954c849e2e88b02efec1`);
  `outputs/n12_deep_progress.json`; `outputs/deep_run.log`;
  `scripts/n12_d153_deep_search.py`; copied `trie21.py`,
  `phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git;
  writes only member directory.

**Limits:** finite stochastic local/evolutionary search with exact budget
1400 unique subspaces and orderSA12×2500; not exhaustive over S12 or
Grassmannian Gr(4,12); no global minimality proof; no Rphi≤0; no
unconditional Theta claim; EOH out of scope.

---

## 5. Handoff to lead

- Verified newest D153 baseline exact: rank4,bad0/2400,D153,Rphi
  `.5590882802896151`,R2 `.334066366978965`,RJ `.251794567452628`,
  Rfull `−.14440468029020348`.
- All66 swaps: tie `.559088280289616`,0 below; best R2 `.134423450457`;
  all288 edits: rankfail0,hitfail165,feasible123,0 below Rphi; best R2
  **`.3306887285682856`** positive at row1col2 0→2,D123,Rphi
  `.579516792910169`.
- OrderSA12×2500 (30k evals, total37,297): all best baseline identity;
  no order improvement. Subspace SA/evolution: exact budget1400 reached,
  chains2, proposals5060, exact unique incl baseline1401; top subspaces
  all D153 Rphi baseline; top6 order-refined no lower. Wall35.04s.
  Best overall unchanged `.5590882802896151`; no below-record/Rphi≤0/
  R2≤0; no proof; no unconditional Theta claim.
