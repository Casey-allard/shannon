# c7-l-w5 — Phase 13: strong bitset search for 15/16-sets in six m=4 quotient graphs

Worker `c7-l-w5`, Pod L, Phase 13. Read Phase-12 outputs/methods. Wrote only
under this member directory; no git/installs/subagents/binaries; Python
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** Six 343-vertex quotient graphs `Q_H=C7^4/H` for independent lines
`H∈F7^4`: `(1,1,1,3),(1,1,1,2),(0,1,2,3),(1,1,2,2),(0,1,1,2),(0,1,1,3)`.
Search for 16-sets (or 15 where only 14 was known) with strong bitset
ILS/tabu; verify witnesses exactly; assist B&B upper proofs. **Outcome:**
no 16-set found; recovered/confirmed **15-sets in two** of the six
(`(1,1,1,3)` and `(1,1,1,2)`), best 14 in the other four. Do not assume
`α(C7^4)=108`.

## 1. Search and verified witnesses

`scripts/p13_search.py`, `outputs/p13_search.json`, `outputs/p13_search.log`,
`outputs/p13_witness_{0..5}.json`, `outputs/p13_m15_*.json`:

- **Strong bitset search per graph:** 120 random greedy seeds, `(1→2)`-swap
  improvement, plateau 1-swaps, ruin-and-recreate (`r=1..8`) for 8 s;
  broad recovery 1500 random greedy+improve seeds per graph; exhaustive
  `(2→3)`-swap attempts on new bests. All witnesses verified exactly pairwise
  conflict-free in the exact Cayley graph.
- **Verified best independent sets:**

| `H` | `θ(Q_H)` | best size | lift in C7⁴ | lift rate |
|---|---:|---:|---:|---:|
| `(1,1,1,3)` | 17.307456 | **15** (recovered in B&B seeding/expansion) | 105 verified | 3.201085873 |
| `(1,1,1,2)` | 17.307456 | **15** | 105 verified | 3.201085873 |
| `(0,1,2,3)` | 17.307456 | 14 | 98 verified | 3.146346284 |
| `(1,1,2,2)` | 17.307456 | 14 | 98 verified | 3.146346284 |
| `(0,1,1,2)` | 17.180196 | 14 | 98 verified | 3.146346284 |
| `(0,1,1,3)` | 15.367025 | 14 | 98 verified | 3.146346284 |

  (Phase-12 also has a 15-set for `(1,1,2,3)`, outside this six-graph list.)
- **No 16-set found in any of the six graphs.** Theta upper bounds alone
  (not using `α(C7^4)=108`): `α≤17` for five graphs, `α≤15` for
  `(0,1,1,3)`.

## 2. Exact B&B upper attempts

- Time-limited maximum-clique branch-and-bound on `complement(Q_H)` (bitset
  greedy-colouring bound, budgets 2 s per graph + 12 s for `(1,1,1,3)`):
  **all runs timed out; no upper proof completed**. It found the 15-set for
  `(1,1,1,3)` during seeding/expansion and lower bounds 13–15 for others;
  these are lower bounds only, not upper certificates.
- Exact upper bounds remain `θ(Q_H)` (17.307/17.180/15.367); no exact
  `α(Q_H)` proved here.

## 3. Lifts to C7⁴ (no α(C7⁴)=108 assumption)

- Size-`m` independent set lifts to union of `H`-cosets, a `7m`-word code in
  `C7⁴`; all lifts verified pairwise conflict-free: **105** words for the two
  15-sets, **98** words for the 14-sets. Rates 3.201085873 / 3.146346284,
  below certified C7 lower bound 3.2588407547; no corridor movement.
- A hypothetical 16-set would lift to 112 words in C7⁴; no such witness found.
  No claim is made about whether 112 words is impossible (α(C7⁴)=108 not
  assumed).

## 4. Files / reproduce

- `scripts/p13_search.py` → `outputs/p13_search.{json,log}`,
  `outputs/p13_witness_{0..5}.json`, `outputs/p13_m15_{0,1}.json`
  (also phase-12 `outputs/m4_witness_1.json` for `(1,1,2,3)`).
- `outputs/p13_summary.txt`, `README.md`, `submission.json`

Run with `PER_BUDGET=8 BB_BUDGET=2 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/p13_search.py`.
