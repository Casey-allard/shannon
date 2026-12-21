# qd-p3-w05 — Round 2: giant c≤2 cavity / multi-point swap MILP (d=10)

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod:** `pod3_d10_push` (all 24 agents on d=10), **seat:** `d10`, agent `qd-p3-w05`
- **Write scope:** this directory only (round 1 is read-only input).
  No git, no installs, no new agents, no protected paths.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`,
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (numpy 2.5.4, scipy 1.18.1 / HiGHS).
- **Status:** `completed_no_improvement` — no witness M > 134753 produced; no baseline beat.

## Headline result

**No improved witness and no positive-gain cavity set was found.** All exact
sub-problems below have optimum 0. The only unsolved part is one 75,333-cell
component of the B×B interior, where every tested heuristic/window returned
objective 0 and the LP relaxation gives the weak upper bound 20,928.5.

Round-1 inputs (read-only): seed d10 M=134705; round-2 verified best d10
M=134753 (canonical PS). Target to beat baseline: **M ≥ 135093** (+340 over
134753, +388 over 134705).

Context: for the maximal seed M=134705, the profit-MILP over the round-1
coupled c≤2 cavity pool is
`max Σ_u x_u − Σ_s y_s` s.t. `x_u ≤ y_s` for blockers s of cell u,
`x_u + x_v ≤ 1` for conflicts, x,y binary, where A = selected outside cells
(blocker count ≤2), R = union of their blockers, net gain = |A| − |R|.
Round 1 had already shown all k≤3 swaps non-positive (exhaustive) and solved
all small components of the outside-of-giant pool.

## 1. Exact small components of the round-1 c≤2 coupled graph — all 0

`r2_small_milp.py` solves the exact profit MILP on all **1,331 small
components** (sizes 1, 2, 3, 16, 22, 30; 3,251 cells) of the round-1 graph
`cavity_graph_c2.npz` / `cavity_pool_c2.npz`.

```text
small components: 1331 solved, 0 failed
small-component optimum histogram: {0: 1331}
sum of small-component optima: 0
small components with positive optimum: 0
```

So the exact optimum over the whole c≤2 pool **outside** the 158,690-cell giant
component is 0.

Giant statistics recomputed: 158,690 cells = 4,893 c=1 + 153,797 c=2;
102,172 distinct blockers; blocker degree mean 3.06, max 21; c2 blocker-pair
graph E=153,797, V=100,892 (E−V=52,905). Block-origin classification of the
giant cells (from the 7 Gao blocks) shows the giant is

```text
('BxB','BxB') 150641   ('BxB',) 2069   ('X0_R',) 1404  ('R_X0',) 1404
('X0_R','X0_R') 1360   ('R_X0','R_X0') 1360
('X0_R','XV_PH') 76    ('R_X0','PV_XV') 76  ('BxB','PV_XV') 64
('R_X0','PH_XH') 60    ('X0_R','XH_PV') 60  ('BxB','XH_PV') 46
('PH_XH','XH_PV') 16   ('PV_XV',) 8  ('XV_PH',) 8
('PV_XV','PV_XV') 8    ('XV_PH','XV_PH') 8  ('BxB','X0_R') 8
('PV_XV','XH_PV') 8    ('BxB','R_X0') 4  ('R_X0','XH_PV') 2
```

i.e. B×B-interior subpool (152,710 cells) ∪ auxiliary-only subpool (5,858)
∪ 122 mixed interface cells. All 1,331 round-1 small components are
`('BxB','BxB')` cells (3,251).

## 2. Auxiliary-only subpool of the giant — exact optimum 0

`r2_block_subpools.py --blocks aux --time-limit 180`:
S = {R_X0, PH_XH, PV_XV, X0_R, XH_PV, XV_PH}; **5,858 cells, 2,908 blockers,
27,296 rows, 18,404 conflict edges**; HiGHS status Optimal:

```text
obj 0.0  gap 0.0  dual bound 0.0   (1.5 s)
selected 1505 cells with 1505 blockers => net gain 0
```

So the exact optimum over all auxiliary-block-only cells of the giant is 0.

## 3. B×B-interior subpool splits into 335 components; 334 are exact optimum 0

`r2_bb_components.py` builds connected components of the B×B subpool
(152,710 cells = 2,069 c=1 + 150,641 c=2; 99,244 blockers; 551,052 internal
conflict edges) using conflict edges + shared blockers:

```text
BxB components: 335
largest: [75333, 1593, 1557, 1200, 1200, 1200, 1200, 1200, 1130, 207 x 315, 172 x 11]
exact profit MILPs solved: 334, skipped 1 (the 75,333 giant), non-optimal 0
component optimum histogram: {0: 334}   sum of solved component optima: 0
```

All 334 components of size ≤1,593 were solved to proven optimality (HiGHS
status 0) with optimum **0**; together they contain 77,377 cells. The only
unsolved B×B part is the single **75,333-cell** component.

## 4. The 75,333-cell B×B giant component

Structure (`r2_bb_giant.npz` extracted/analyzed):

- 1,017 c=1 + 74,316 c=2 cells; **33,485 blockers**; **357,170 internal
  conflict edges**.
- Geometry: it is a structured **183 × 183 blocker sub-grid**: 183 distinct
  first-coords (= 183 distinct second-coords, both subsets of the d5 Gao set
  B), each grid row/col has ~183 blockers, 204 (172/360/376) cells per
  row-fiber / column-fiber; blockers share exactly one coordinate (row-type
  cells or column-type cells; c1 cells on 1,011 blockers).

### 4a. LP relaxation (exact)

`r2_bb_giant_milp.py --lp-only` (model 75,333 + 33,485 = 108,818 variables,
506,819 rows, 1,013,638 nnz):

```text
LP status 0 (Optimal), LP max profit = 20928.5   (HiGHS, 39 s)
LP solution: 74,990 variables at 0.5, 343 at 0 (no other fractional values)
```

So `0 ≤ OPT(giant) ≤ 20,928.5` is the only proven bound interval; the LP
relaxation is highly fractional and x carries no rounding signal. LP vector
saved in `r2_bb_giant_lp.npz`.

### 4b. Full MILP: no result (honest)

`r2_bb_giant_milp.py --time-limit 240` was launched on the full component.
HiGHS did **not** honor the 240 s wall limit during its root/presolve work;
the process was killed after 13m24s with no printed incumbent and no saved
output (`r2_bb_giant_milp_stdout.txt` only records termination; buffered
stdout was empty). **No exact MILP value, incumbent, or dual bound from the
full model is claimed.**

### 4c. Exact per-row and per-column fiber MILPs — 366/366 optimum 0

`r2_rowcol_milp.py`: for each of the 183 row fibers and 183 column fibers,
solve the exact profit MILP restricted to that fiber's cells plus the c=1
private cells attached to its blockers (each ~200-400 cells, ~180 blockers).

```text
done; histogram of optima: {-0.0: 366}
positive groups: 0
```

### 4d. Targeted window MILPs — 180 windows solved, all optimum 0

`r2_window_milp.py`: a window W is a blocker subset; subpool = cells with all
blockers in W; exact profit MILP per window. Families: random row subsets and
column subsets (k=4,6,8,12,16,24), random row×col rectangles, coordinate-value
windows (`rowcoord_k=v`, `colcoord_k=v`), closed blocker-graph neighborhoods
of the 40 highest-degree blockers (depth 1,2), random 30-blocker subsets.
272 tests; 180 solved exactly (others skipped: nc>6000 or empty); every
solved window gave status Optimal with objective **0**:

```text
windows solved 180 optimum histogram: {-0.0: 180}
positive windows: 0
```

### 4e. Heuristics: randomized investment-greedy and LP-guided rounding

- `r2_profit_greedy.py` (investment-greedy: free additions + cost-1/2
  investments; 1 restart in 60 s, `r2_profit_greedy_r1.json`): best profit
  **0** (`|A|=0`; the trajectory never exceeded 0).
- `r2_lp_round.py` (LP-guided randomized rounding: 167 order/threshold/noise
  trials + hill-climb): best score **0**, `|A|=0`
  (`r2_lp_round_out.json`).

**Conclusion for the c≤2 giant:** exact optimum = **0** on all subpools that
were solved (small round-1 components, aux-only, 334 B×B components, all 366
row/col fibers, 180 windows); the remaining 75,333-cell component has
`0 ≤ OPT ≤ 20,928.5` with best feasible objective found **0** (trivial).
No multi-point positive-gain swap was found in the c≤2 cavity.

## 5. The 4 open size-358 coset allowed masks — no refill found

`r2_refill_358.py`: rows 482, 594, 632, 726 of round-1 `coset_allowed.npz`
(the four size-358 fibers, u = R = the four private centres; allowed set size
14,566 each). Independent-set LNS in C7^5[A_u] starting from the 358-point
fiber (destroy/refill + force-add moves; ~7,650–7,875 iterations per coset in
45 s, 4 runs):

```text
row 482: best 358, conflicts 0, 7657 iters
row 594: best 358, conflicts 0, 7654 iters
row 632: best 358, conflicts 0, 7875 iters
row 726: best 358, conflicts 0, 7730 iters
```

No independent set larger than the current fiber was found; exact optimum is
not proven (best known lower bound 358). Because no single-coset gain exists,
coupled exchanges among the four cosets were not pursued further.

**Bug audit (round 2):** a first run of `r2_refill_358.py` reported invalid
sets of size ~9,500 with 1.4M conflict incidences. Cause: on a rejected
destroy/refill trial the revert code decremented `cnt` for trial additions
that had never been applied to the live state, corrupting the conflict counts.
The buggy runs were deleted/overwritten; the revert was fixed and the four
clean runs above are the only reported results (all verified 0 conflicts, all
in allowed). No invalid artifact remains in this directory.

## Commands (from this directory)

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_small_milp.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_block_subpools.py --blocks aux --time-limit 180 --out r2_subpool_aux.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_bb_components.py --time-limit 30 --out r2_bb_components_out.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_bb_giant_milp.py --lp-only --out r2_bb_giant_lp.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_rowcol_milp.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_window_milp.py --seconds 300 --per-milp 12 --out r2_window_milp_out.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_profit_greedy.py --seconds 60 --rng 1 --out r2_profit_greedy_r1.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_lp_round.py --seconds 60 --rng 1 --out r2_lp_round_out.json
for row in 482 594 632 726; do CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_refill_358.py --row $row --seconds 45 --rng $row; done
```

(`r2_bb_giant.npz` was extracted by the inline analysis of the B×B giant
component; `r2_bb_giant_milp.py --lp-only` reads it.)

## Verification / honesty statement

- **No improved witness was produced**: no new witness JSON, no pinned-verifier
  run needed; `witness_path` is `null`. Best valid d=10 remains the prior
  **M=134753** (sibling w02 canonical-PS witness); M=134705 seed unchanged.
- All exact claims are HiGHS MILP optimal results (status 0) or exact integer
  counts from captured stdout and saved JSON. The giant component is **not**
  solved to optimality; LP upper bound 20,928.5; best feasible objective found
  is 0. Global α(C7^⊠10) not claimed.
- No retracted/invalid artifact from round 1 (M=135002/M=135036 mask-bug
  artifacts) is used or revived.

## Key files

`r2_small_milp.py/out`, `r2_block_subpools.py`, `r2_subpool_aux.json`,
`r2_bb_components.py/out`, `r2_bb_giant.npz`, `r2_bb_giant_milp.py`,
`r2_bb_giant_lp.json/.npz`, `r2_rowcol_milp.py/out`,
`r2_window_milp.py/out`, `r2_profit_greedy.py/_r1.json`,
`r2_lp_round.py/_out.json`, `r2_refill_358.py`,
`r2_refill358_row{482,594,632,726}.json`, captured `*_stdout.txt` logs.
