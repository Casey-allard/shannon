# qd-p3-w21 — Round 2: heuristic global / exact-repair local search around d=10 M=134753

**Agent:** `qd-p3-w21` (Pod 3, Round 2 `pod3_d10_push`; all-Pod d=10 reallocation).
**Write scope:** this directory only; round1 and other agents read-only.
**Environment:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, no git, no new agents.
**Status:** completed bounded heuristic/exact-local-search round; **no witness > 134753 found; no baseline beat**.

## Headline result (honest)

| item | value |
|---|---|
| input witness (read-only) | `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json` |
| input sha256 | `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94` |
| best M found | **134,753** (unchanged; threshold 135,093; short by 340) |
| new witness >134753 | **none** (`witness_path: null`; `witnesses/` intentionally empty) |
| beats certified baseline 3.2588407547461085 | **No** (134753^(1/10)=3.25802073729324 < B) |
| verification | input is the round1 pinned-verified canonical-PS witness; every state we accepted was checked by our exact 5+5 coset checker (`d10lib.Fibers.exact_independent`), final states of all 8 ILS chains true |

No message to lead/pod was needed for a new record (none exists).

## 1. Exact structure and blocker census of M=134753 (`d10lib.py`, `blocker_census.py`)

The witness has the exact 5+5 coset/fiber decomposition (first-5-coordinate prefixes `x in Z7^5`, fibers `Y_x subset Z7^5`):

- 710 nonempty prefixes; fiber-size histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
- exact coset independence check: intra-fiber pairwise + cross-fiber dilated-mask disjointness, all exact integer/boolean.
- **full blocker census over all Z7^10 cells** via exact integer 5D box sums accumulated into a `16807 x 16807` int16 matrix:
  - point blocker counts are exactly 1 for all 134,753 points;
  - sum of blocker incidences = `7,957,029,897 = 134753 * 3^10` exact;
  - **0 addable cells** (maximal); **max blockers 121**;
  - outside-cell blocker histogram starts: `f=1: 5,184; f=2: 144,958; f=3: 999,611; f=4: 2,132,478; f=5: 2,550,360; f=6: 3,199,203; ...` (`outputs/summary.json`, `outputs/blocker_census.json`).

## 2. Exhaustive swap-neighbourhood local optimality of 134753 (`exact_low_swap.py`)

- **All 1-swaps exact:** all 5,184 private neighbours belong to 5,152 blockers
  (multiplicity `{1:5120, 2:32}`); the 32 two-private groups are mutually
  conflicting pairs, so exact alpha of every freed private pool = 1. **0 gains.**
- **All 2-swaps exact:** all 144,958 blocker-2 cells give 136,469 distinct
  blocker pairs; exact independent-set alpha of the complete freed pool
  `T=R ∪ private(R) ∪ pair_cells(R)` equals 2 for every one of the 136,469 pairs
  (12,399 had |T|>3 and were solved by exact branch-and-bound; the rest are
  trivial ties). **max alpha = 2, 0 gains.** Pairs without any blocker-2 cell
  free at most one private neighbour per deleted point and cannot exceed 2 by
  the private-pair argument. Thus **134753 is exactly 1-opt and 2-opt** in the
  point-swap sense (exact local optimum of the full radius-2 swap family).

## 3. Block-mutation / coset-fiber refill search (`coset_refill_search.py`)

For each of the 710 occupied cosets `x`, the exact allowed mask `A_x` consists of
cells not blocked by other fibers (`outputs/coset_small_exact.json`):

- allowed-size histogram: `{8:45, 16:290, 28:3, 43:5, 11619:5, 12531:3, 14123:44, 14414:29, 14636:56, 14981:198, 16807:32}`.
- **343 small cosets (allowed <=43 cells): exact MIS solved** for every one:
  `alpha(A_x) = current fiber size` in **all 343** (gain histogram `{0:343}`); 0 gains.
- **known 367-code translations inside large allowed masks:** 5D FFT cyclic
  correlation of the canonical-PS d5 367-code and the campaign d5 367-code over
  all 16,807 translations, for all 367 large cosets. Full fits occur **only**
  in the 32 cosets already of size 367 whose allowed mask is the full Z7^5
  (neutral replacement; 64 entries = 32 cosets x 2 codes, shift 0); **no fit in
  any coset whose current fiber is <367** -> no replacement gain.
- **heuristic MIS on sampled large allowed masks:** randomized min-degree greedy
  + 1-swap/2-for-1 local search on 14 sampled large cosets (2 per
  `(fiber_size, allowed_size)` group): best sizes 239–254, all far below the
  current 341/348/359/367 (max gain -101, no positive gain).
- Block mutation therefore gives no improvement on this witness.

## 4. Multi-start tabu/plateau ILS with drop/refill + exact repair (`ils_d10.py`)

Implemented on the exact 5+5 fiber state:
- Target move: sample low-blocker outside cells from the exact census
  (`k=1..4` arrays; weights 0.05/0.40/0.35/0.20), compute their blocker sets in
  the current code, delete the union `R` (kmax 22; multi-cell cavities), compute
  the exact freed pool `T` over all candidates whose current blockers are in `R`
  (exact dilated-mask blocking test), then solve maximum independent set on `T`
  exactly (branch-and-bound for `|T|<=70`, HiGHS MILP otherwise; all 480 solves
  here were exact B&B).
- Replace `R` by the optimal independent `I`: gain accepted; equal-size
  independent sets on the plateau accepted with a tabu tenure on newly added
  points (0.8 rejection probability for undoing tabu points); otherwise restore.
- 8 independent chains x 60 iterations = **480 exact-repair iterations**
  (`outputs/ils_seed1..8.json`, `logs/ils_seed*.log`): **0 gains**, total 23
  accepted neutral plateau moves, all 480 solver statuses `bb_exact`, every
  chain's final state passed the exact coset independence check, best M remains
  134,753. (`ils_test_s1.json` is a 5-iteration timing smoke test.)

## 5. Exact commands (from this directory)

```bash
cd scripts
# exact fiber/blocker census
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error blocker_census.py
# exhaustive 1-swap and 2-swap local optimality
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exact_low_swap.py
# save low-blocker cell arrays for ILS
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error save_low_cells.py
# block/fiber refill search (small exact + FFT + heuristic large)
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error coset_refill_search.py
# multi-start tabu/plateau ILS (8 seeds in parallel)
for s in 1 2 3 4 5 6 7 8; do CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ils_d10.py --iters 60 --seed $s --kmax 22 --time 110 --out ils_seed${s}.json & done; wait
```

All scripts use pinned Python only; no compiled binaries were left in the repo.

## 6. Artifacts and limitations

- `scripts/`: `d10lib.py`, `blocker_census.py`, `exact_low_swap.py`,
  `save_low_cells.py`, `coset_refill_search.py`, `ils_d10.py`.
- `outputs/`: `summary.json`, `blocker_census.json`, `exact_low_swap.json`,
  `exact_low_swap_k1.json`, `coset_small_exact.json`, `ils_seed1..8.json`,
  `low_cells_k1_4.npz`.
- `logs/`: all captured stdout/stderr.
- **Limitations:** exact local optimality is proved only for point swap radius
  <=2 and for single-coset refills with allowed<=43 / known 367-code
  translations; block heuristic MIS on large masks was sampled (14 cosets, 2
  restarts) and weak; ILS is a bounded randomized search (8 chains x60 moves),
  not a global optimality proof. No d5 367 / d6 1120 K5-Bragg polishing was run;
  no baseline-beating or M>134753 witness was produced.
