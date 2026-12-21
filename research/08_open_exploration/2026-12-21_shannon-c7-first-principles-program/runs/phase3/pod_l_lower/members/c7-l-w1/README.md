# c7-l-w1 — Phase 3: exact search for alpha(Q_H^2)

**Task task-64, Pod L.** Target: decide `alpha(Q_H^2)` for
`Q=Q_(1,2,3)` (`Q=Cay(Z7^2,S)`, `|S|=26`; `Q^2` Cayley on `Z7^4` with
`T=(S∪{0})^2\{0}`, `|T|=728`, 2401 vertices, 728-regular). All results finite.

## Bounds obtained

```
21 <= alpha(Q^2) <= 23.
```

* **Lower bound 21 (new, verified).** A 21-point independent set in `Q^2`
  was found by a compiled C++ bitset iterated local search on the reduced
  conflict graph `G'` (1672 vertices, 444588 edges = non-neighbours of 0),
  size 20 in `G'` plus the fixed vertex 0. The set is saved in
  `outputs/q2_21set.json` and independently re-verified from scratch
  (`scripts/verify_q2_21.py`, `outputs/verify_q2_21.txt`): 21 distinct
  points, all pairwise non-conflicting in `Q^2`. It improves the Phase-2
  verified lower bound 20.
* **Consequences of the 21-set** (all independently checked):
  - lifting to `C7^6` gives **1029 words**, verified pairwise conflict-free;
    rate `1029^(1/6) = 3.177380523663` (improves Phase-2 980-word lift
    `3.151648`, still below global record `3.2588407547`);
  - `alpha(Q^3) >= 21*4 = 84` verified product (21-set × independent 4-set),
    rate `84^(1/3) = 4.379519139888`;
  - all-n product family `W_2^k` gives `Theta(Q) >= sqrt(21) =
    4.582575694956`; gap to `theta(Q)=5.216754752740535` is
    `0.634179057785` (Phase-2 was `sqrt(20)=4.472135955`).
* **Upper bound 24 (own proof) and 23 (Pod V, lead reproduced).**
  - Own proof (`scripts/verify_upper24.py`, `outputs/q2_upper24_proof.txt`):
    the orbit of one 8-clique of `Q` under `Aut(Q)` (order 294) has 49
    distinct 8-cliques; every vertex lies in exactly 8 of them. For any
    independent set `W⊂Q^2` and any clique `C` of `Q`, the set
    `Y_C={y: exists x in C, (x,y) in W}` is independent in `Q` (two selected
    in `C` with equal/adjacent y-coordinates would conflict), so
    `sum_{x in C,y} z_{xy} = |Y_C| <= alpha(Q)=4`. Summing over the 49
    cliques counts every selected pair exactly 8 times:
    `8|W| <= 49*4 = 196`, hence `|W| <= 24.5` and, integrally, `<= 24`.
  - Pod V upgraded this by an integer row-fibre ILP over all 1379 maximal
    cliques: **`alpha(Q^2) <= 23`** (lead reproduced; recorded as external
    corroboration). The final rigorous interval is therefore **[21,23]**.
* **Exact `alpha(Q^2)` was NOT proved** in this round. No valid optimum
  certificate beyond the interval above was obtained.

## Exact-search attempts (honest status)

* **C++ bitset maximum-clique branch-and-bound**
  (`scripts/maxclique_bb.cpp`, BBMC-style greedy colouring, degree reorder,
  0 fixed; complement `H` on 1672 vertices, 952368 edges): run with the
  19-clique seed (total 20), time limit 110 s CPU; **timed out without
  proving optimality or improving the upper bound** (`outputs/q2_bb_log.txt`;
  no exact value claimed).
* **Reduced ILP with 49 row/col clique-cover cuts**
  (`scripts/solve_q2_ilp.py`): 1672 binary variables, 444588 conflict-edge
  rows + 49 row + 49 column clique constraints (RHS `4-1_{0∈C}` after fixing
  0), 444687 rows / 917600 nonzeros, valid objective cut `sum >= 20`;
  LP relaxation of the row cuts is `<=24.5`. It **did not complete** in
  ~3 min wall under load and was stopped; no optimum/dual bound is cited
  (`outputs/q2_ilp.txt/.json`).
* **C++ ILS**: initial 60 s run found `G'` size 20 (total 21) at 55.25 s
  after 22.3M iterations (`outputs/q2_ils_cpp.json/.txt`,
  `outputs/q2_ils_cpp_log.txt`); a second longer run (180 s CPU budget with
  the 21-set warm start) was stopped at wall timeout without improving it
  (`outputs/q2_ils_cpp_long*.json/.txt`).
* All compiled binaries (`maxclique_bb.bin`, `ils_q2.bin`) were deleted;
  large intermediate edge lists (`q2_sub_complement_edges.txt`,
  `q2_sub_conflict_edges.txt`) were removed (regenerated in seconds by
  `scripts/export_q2_graph.py`). No pycache/binaries remain.

## Files

* `scripts/qh_common.py`, `export_q2_graph.py`
  -> `outputs/q2_meta.json`, `outputs/export_q2_graph.txt`;
  `scripts/verify_q2_21.py` -> `outputs/q2_21set.json`,
  `outputs/verify_q2_21.txt/.json`.
* `scripts/qh_cliques.py` -> `outputs/qh_cliques_aut.json/.txt`;
  `scripts/verify_upper24.py` -> `outputs/q2_upper24_proof.txt`,
  `outputs/verify_upper24.txt`.
* Exact search: `scripts/maxclique_bb.cpp`, `scripts/ils_q2.cpp`,
  `scripts/solve_q2_ilp.py`; outputs as listed above.
* Status: `alpha(Q^2) in [21,23]`, exact open; `alpha(Q^3) >= 84`;
  `Theta(Q) in [sqrt(21), 5.216754752741]`, all-n family rate `sqrt(21)`
  strictly below `theta(Q)`.
