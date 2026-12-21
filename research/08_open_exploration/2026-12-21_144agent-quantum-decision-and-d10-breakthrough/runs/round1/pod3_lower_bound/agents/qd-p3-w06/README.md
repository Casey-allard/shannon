# qd-p3-w06 — fiber/slice-decomposed exact optimization of the d10 witness

- Agent: `qd-p3-w06` (Pod 3 `pod3_lower_bound`, seat d10 / 6 of 12).
- Campaign: `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough`.
- Write scope: this directory only (`.../agents/qd-p3-w06/`). No git, no installs, no new agents, no writes outside.
- Environment for every run: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- Input seed: `seeds/d10_M134705.json` (sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`), d=10, M=134705.
  Exact baseline comparison: `134705*10^160 > 32588407547461085^10` is **False** (388 short of d10 threshold **135093**; below the prior-PS recovery M=134753 too).

## Status (honest)

**No new or improved witness was produced by this seat; best valid M remains the seed 134705 at d=10 (root 3.25790466561505627..., below the certified baseline).**
Pinned verifier on the seed: accepted, `ok=true`, `beats_certified_baseline=false` (`outputs/verify_seed_d10_M134705.json`).
All results below are exact combinatorial/MILP/flow computations or explicitly bounded heuristics. The exact local optimum of one allowed subgraph (mask 14566, 4 cosets, fiber 358) is **left open**; all other first-5 fibers are exact.

## Exact commands run

```text
cd runs/round1/pod3_lower_bound/agents/qd-p3-w06
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/fiber_analysis.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/mis_search.py --time 12 --seed 1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_highs.py --layer first5 --time 150
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/one_removal_scan.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/max_closure.py
# pinned seed verification (from campaign root):
cd ../../../../..   # i.e. campaign root
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness seeds/d10_M134705.json --json-out <agent>/outputs/verify_seed_d10_M134705.json
```

`scripts/local_highs.py --only 1/2` bounded tests did not finish HiGHS presolve inside the time budget (see Limitations).

## 1. Exact fiber/slice census (`scripts/fiber_analysis.py`, `outputs/fiber_analysis.json`, `outputs/fiber_struct_*.json`)

Partition Z7^10 by the first 5 (resp. last 5) coordinates into 16807 cosets of Z7^5.
For each occupied coset c, the fiber F_c is the set of second-layer positions; independence of the
whole 134705-point seed follows from (i) every F_c independent in C7^5 and (ii) cross-independence of
F_c, F_c' for every confusable coset pair (all other coset pairs are automatically separated in the
first 5 coordinates). Both were checked pairwise in exact integer arithmetic.

| quantity | first-5 fibers | last-5 fibers |
|---|---:|---:|
| occupied cosets | 738 | 738 |
| distinct fiber sets / classes | 5 | 5 |
| class sizes x #cosets | 363x363, 4x358, 9x4, 4x9, 358x4 | 363x363, 4x358, 4x9, 9x4, 358x4 |
| confusable pairs among occupied cosets | 1352 | 1352 |
| bad cross-independence pairs | 0 | 0 |
| occupied coset degree distribution | {2:36,3:270,4:353,5:68,6:7,7:4} | same |
| unoccupied cosets with nonempty allowed set | 0 | 0 |
| allowed-set size histogram over occupied cosets | 4:18, 8:349, 13:4, 14566:4, 15401:27, 15867:336 | 4:18, 8:349, 10:4, 14787:4, 15401:29, 15867:334 |

So the seed is **maximal** (0 single-point/addable cosets), confirming the lead's whole-coset bitset
result. Exact `alpha(allowed(c))` for the small allowed sets equals the current fiber size for every
small coset (see §2) — no single-fiber gain anywhere.

For an occupied coset c:
`allowed(c) = Z7^5 \ union_{c' in N(c), c' != c} N[F_{c'}]` (closed neighborhood `N` in C7^5).
Only 7 distinct allowed masks occur over all 738 first-5 cosets.

### First-5 large allowed masks (blocked sets identified exactly)

| mask bits | #cosets | current fiber | blocked set | geometry |
|---:|---:|---:|---|---|
| 15867 | 336 | 363 | 940 cells | `N[R]`, R = P_H = 4 private-pair centres, an independent 4-set |
| 15401 | 27 | 363 | 1406 cells | `N[R] union N[Q]` (R independent 4-set, Q = PV 4 points) |
| 14566 | 4 | 358 | 2241 cells | `N[N9] union N[Q]` (N9 = 9-point class-2 fiber, independent 9-set) |

Consequences (exact): for any independent Y inside `allowed(15867)` or `allowed(15401)`, `Y union R`
is independent in C7^5, so `|Y| <= alpha(C7^5)-4`; the current fiber B = I\R (363) attains this
relative to the d5 seed I (367). For `allowed(14566)`, `Y union N9` is independent, so
`|Y| <= alpha(C7^5)-9` and the fiber 358 attains the analogous value. (This ties single-fiber gains
to improving alpha(C7^5) beyond 367; no claim alpha(C7^5)=367 is proven here.)

## 2. Exact local per-fiber optima

Small allowed sets (first-5 and last-5), solved by exhaustive branch-and-bound over the induced
subgraph (`outputs/exact_local_optima_small.json`):

| layer | allowed bits | fiber size | #cosets | exact MIS | gain |
|---|---:|---:|---:|---:|---:|
| first5 | 4 | 4 | 18 | 4 | 0 |
| first5 | 8 | 4 | 349 | 4 | 0 |
| first5 | 13 | 9 | 4 | 9 | 0 |
| last5 | 4 | 4 | 18 | 4 | 0 |
| last5 | 8 | 4 | 349 | 4 | 0 |
| last5 | 10 | 9 | 4 | 9 | 0 |

Large masks, first-5:

- **mask 15867 (336 cosets, fiber 363): exact alpha = 363.**
  HiGHS 1.16.1 MILP: 15867 binary variables, 1842555 pairwise-conflict rows
  (`x_u+x_v<=1` for every confusable pair inside allowed), warm-started from the seed fiber.
  Result: **Status Optimal, Primal bound -363, Dual bound -363, Gap 0%**, presolve reduced
  (1842555 rows, 15867 cols) to empty. Captured in `outputs/local_highs_first5_mask0.log` (two identical runs: `outputs/local_highs_first5.log`).
  (The solver printed the Optimal report; collecting the JSON return hung in teardown and was
  killed, so the log is the captured evidence.)
- **mask 15401 (27 cosets, fiber 363): exact alpha = 363.**
  `allowed_15401 subset allowed_15867`, and the current 363-point fiber lies inside allowed_15401;
  hence `363 <= alpha(15401) <= alpha(15867) = 363`.
- **mask 14566 (4 cosets, fiber 358): exact open; `358 <= alpha <= alpha(C7^5)-9`.**
  HiGHS presolve on this 14566-vertex MIS did not finish in bounded runs (killed after minutes, no
  incumbent improvement). Heuristics never beat 358 (below). So all 336+27=363 first-5 cosets with
  fiber 363 are provably locked; the 4 cosets with fiber 358 may improve only up to the
  d5-limited bound (gain above 358 would require an independent set of size >=368 in C7^5
  containing the 9-set N9).

Large masks, last-5: allowed sizes 15867 (334), 15401 (29), 14787 (4). Not MILP-solved within the
round (time); the same structure (blocked = closed neighborhoods of small fibers) and the same
heuristics found no positive refill. Small last-5 masks are exact as above.

### Heuristic MIS on the three large first-5 masks (`scripts/mis_search.py`, `scripts/mis_heur.py`)

- Random-order greedy restarts (10-12 s): best independent sets 296 / 296 / 285 on masks
  15867 / 15401 / 14566 (valid lower bounds, far below the incumbent fibers 363/363/358).
- LNS from the seed fiber (drop random 2-30% of the fiber, greedy refill, bounded tabu 1-swap):
  never improved 363 / 363 / 358.
- Exhaustive 1-for-2 swap check from the seed fiber: cells outside F with exactly one blocker in F:
  3 / 1 / 0 respectively; no blocker has an independent pair of such cells; no +1 gain.
  The fibers are deeply maximal: distribution of blocker counts of outside-allowed cells is
  concentrated at 3-7 (`outputs/final_summary.json` / console log).

## 3. Fiber column generation / master relaxations

A column is `(coset c, independent set A subset allowed(c))`; columns `(c,A)`, `(c',A')` are
compatible iff c,c' non-confusable or A,A' cross-independent. The seed's 738 first-5 columns are
pairwise compatible with total 134705.

### 3a. Maximum-closure min-cut relaxation (`scripts/max_closure.py`, `outputs/max_closure.json`)

Optimistic model of removing non-big columns to "free" big cosets: freeing a fiber-363 coset gives
profit 4 (optimistically raising it to 367), freeing a fiber-358 coset gives profit 9, and removing a
column costs its fiber size; freeing requires removing *all* its confusable neighbours. Solving the
max-weight closure by s-t min-cut (scipy `maximum_flow`, integer capacities):

- all classes: total profit 1488, maxflow 1488, **max closure net gain 0**;
- class-0 freed by class-1+class-3 only: net gain 0;
- class-4 freed by class-2+class-3 only: net gain 0.

So even this relaxation (assuming alpha(C7^5)>=367 and no compatibility losses) has no positive
removal/free move.

### 3b. Exhaustive single-column destroy-and-repair (`scripts/one_removal_scan.py`, `outputs/one_removal_scan.json`)

For each of the 738 occupied first-5 cosets c: remove its column, recompute allowed sets for the 243
cosets in the 3^5 box around c (the only affected cosets), and compare exact MIS against current
sizes (exact branch-and-bound for all allowed sets with <=16 bits). **0 positive deltas.**

Only two distinct "new large allowed masks" arise; both are again complements of closed
neighborhoods of an independent blocker set S (closure == blocked checked exactly, S independent
checked exactly):

| new mask bits | occurrences | trigger | blocker S | bound |
|---:|---:|---|---|---|
| 15867 | 1 | remove class-0 c=(5,3,1,0,5) (fiber 363), opens unoccupied (5,3,0,0,5) | independent 4-set (union of two class-1 fibers) | `alpha <= alpha(C7^5)-4`; gain needs a 364-set here, i.e. an independent 368-set in C7^5 containing S |
| 14299 | 6 | 2x remove class-0 (cost 363) opening an unoccupied coset; 4x remove class-4 (cost 358) opening its class-2 neighbor (fiber 9) | independent 13-set (union of 5 neighbor fibers) | `alpha <= alpha(C7^5)-13`; class-0 case needs `alpha(14299)>=364` (=> `alpha(C7^5)>=377`); class-4 case needs `alpha(14299)>=368` (=> `alpha(C7^5)>=381`) |

Thus with the natural `alpha(C7^5)<=367` expectation neither new mask can beat any removed column;
unconditionally both are rigorously bounded by `alpha(C7^5)-4` / `alpha(C7^5)-13` and no positive
move was found.

No full master MILP over the 16807-coset column universe was solved; the two exact/relaxation
master computations above plus the exact per-fiber MILPs are the completed reduced master results.

## 4. Retraction note (external)

Lead `qd-pod3` provisionally reported a 6550-point cavity at coset 262 of the PS witness M=134753
(yielding M=135002). This seat's independent check of that coset found its closed neighborhood
covered the entire space; the lead then traced this to a 2-D bitmask bug
(`forbidden[W-1] &= mask_last` indexing a row rather than the last word column). The lead retracted
the cavity: the M=134753 canonical-PS witness is also maximal (0 addable points), pinned verifier
rejected the provisional witness (conflict pair). No cavity work was used in any result here.
All bitmask code in this seat uses Python ints/boolean masks without that indexing pattern.

## 5. Limitations / honest labels

- Exact: fiber counts, independence/cross-independence, maximality, small-mask MIS, mask-15867 MILP
  optimum (`363`) as a solver-certified ILP optimum (HiGHS 1.16.1 float64 MIP, presolve proof,
  Optimal status reported), subset bound for mask 15401, closure min-cut, blocker-set bounds for new
  masks.
- Open: exact `alpha(14566)` (fiber 358, 4 cosets) and exact local optima of the three large last-5
  masks; no proof that all multi-column master moves are non-improving.
- Heuristic (bounded, not proofs): random greedy / LNS / 1-for-2 on large masks all returned no
  improvement over the current fibers.
- No witness beating 134705 was found; no baseline-beating witness exists in this seat's work.

## 6. Files

- `submission.json`, `README.md`, `outputs/final_summary.json`.
- `scripts/z7lib.py`, `fiber_analysis.py`, `mis_heur.py`, `mis_search.py`, `local_milp.py`,
  `local_highs.py`, `local_highs_mask0_partial.py`, `one_removal_scan.py`, `max_closure.py`.
- `outputs/fiber_analysis.json`, `fiber_struct_first5.json`, `fiber_struct_last5.json`,
  `exact_local_optima_small.json`, `local_highs_first5_mask0.log`, `local_highs_first5.log`,
  `one_removal_scan.json`, `max_closure.json`,
  `mis_search_first5_s1.json`, `verify_seed_d10_M134705.json` (+ stdout/stderr/exit).
