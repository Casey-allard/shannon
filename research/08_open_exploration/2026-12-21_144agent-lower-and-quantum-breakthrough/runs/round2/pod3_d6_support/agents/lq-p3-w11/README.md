# lq-p3-w11 — Round 2: d6 M=1120 blocker / private-pair / fiber structure and exact blocker repairs

Agent `lq-p3-w11`, Pod 3 Round-2 reallocation (`pod3_d6_support`, tree
`tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3,lq-reallocate`, shared task `task-31`).
Write scope: only this directory. Environment:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Result summary

- **Best verified M found: 1120** (the supplied base witness, sha256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
  No set of size >1120 was found; no baseline move (threshold M≥1198).
- Base M=1120 independently re-verified: exact integer box convolution self
  counts all 1, direct cyclic-Chebyshev loop 0 conflicting pairs / minimum
  pairwise Chebyshev distance 2.
- Exact private-pair/blocker/fiber census saved in `d6_structure_output.json`
  and explicit small-blocker candidate list in `d6_blockers.json`.
- Exact blocker-set repairs for |R| = 1, 2, 3 are **exhaustive and find no
  improvement** (`d6_exchanges_output.json`, captured log
  `d6_exchanges_r1_r3.log`). |R| = 4 candidate families were generated/counted
  but NOT evaluated before the Round-2 wrap-up (see below).

## 1. Structure of the d6 M=1120 code (`d6_structure.py`)

Exact integer box counts `n(q)=#{x∈I: q-x∈{-1,0,1}^6}` computed by two
independent integer methods (separable cyclic 3-tap convolution and direct
`3^6=729`-neighbour `bincount` enumeration); tables asserted identical.
`Z_7^6` has 117,649 vertices.

- **Addable vertices n=0: 0** → the seed is a maximal independent set.
- **Private neighbours n=1: 238**, supported on **234 centres**
  (230 centres with private degree 1, 4 centres with private degree 2).
  Maximum endpoint-disjoint family of private pairs = **234**.
  All 238 private pairs `(q, r(q))` are explicit in
  `d6_structure_output.json["private_pairs"]`.
- **Same-centre non-confusable private pairs: 0** → every centre's private
  neighbours form a clique; a single centre cannot be replaced by two of its
  private neighbours.
- **Full neighbour/blocker count histogram** over all q∉I is stored in
  `d6_structure_output.json["neighbour_count_histogram_outside_I"]`
  (key = number of blockers, value = number of outside vertices). Key small
  counts: n=1: 238; n=2: 1513; n=3: 4625; n=4: 10158. (Full tail up to max
  neighbour count in the JSON.)
- **Small blocker sets (n≤4)**: 16,534 outside candidates with explicit
  blocker lists in `d6_blockers.json`.
  | blockers per q | candidates | distinct blocker sets | sets occurring once | max multiplicity |
  |---:|---:|---:|---:|---:|
  | 1 | 238 | 234 | 230 | 2 |
  | 2 | 1513 | 1364 | 1219 | 3 |
  | 3 | 4625 | 4176 | 3738 | 4 |
  | 4 | 10158 | 9442 | 8733 | 4 |
- **Co-blocker graph on the 1120 centres** (edge if two centres share at least
  one outside vertex q with B(q) containing both): **84,994 edges**, every
  centre degree between 136 and 174, total weighted co-occurrence 2,765,388.
  Restricted to blockers with n≤4: 21,705 edges, degree range 26–63.
  Top weighted edges are in `co_blocker_graph.top_weighted_edges`.
- **Small-candidate conflict graph** (16,534 candidates with n≤4):
  **689,553 edges**, degrees 22–183, 0 isolated vertices.
- **Fiber size distributions over coordinate projections**:
  - 1D: all 6 coordinates × 7 values stored in
    `fiber_distributions.one_dimensional`. All 42 fibers are nonempty,
    min 84, max 213, mean 160.0 (M=1120 exactly 7×160), std 18.52;
    one highly unbalanced coordinate has values spanning 84..213.
  - 2D: all 15 coordinate pairs, full 7×7 matrices stored; 735 fibers,
    min 0, max 50, mean 22.857, std 5.712, **4 empty 2D fibers**, 1 fiber of
    size 50.
  - 3D: overall min/max/zeros and per-projection summaries stored.

## 2. Exact local exchanges / blocker-set repairs (`d6_exchanges.py`)

Method (exact): for a blocker set R ⊆ I to delete, the candidate pool is
`C_R = {q∉I : B(q) ⊆ R}`, where B(q) is the exact blocker set of q in I.
Any independent Q ⊆ C_R gives `(I \ R) ∪ Q` of size `M - |R| + |Q|`; an
improvement exists iff `α(C_R) > |R|`, where α is the exact independence
number of the confusability graph on C_R (bitset branch-and-bound
`lib_r2.mis_exact`). For each tested R we record pool size, exact α, and gain.

**Exhaustive / exact results (all gain ≤ 0; no M>1120):**

| family | R considered | tested (pool>|R|) | skipped pool≤|R| | exact α distribution | best (gain, α, pool) |
|---|---:|---:|---:|---|---|
| |R|=1, all 234 centres w/ private | 234 | 4 | 230 | α=1: 4 | gain 0 (all) |
| |R|=2, all relevant pairs (exact 2-blocker sets ∪ pairs w/ private-degree sum≥3) | 1655 | 394 | 1261 | α=1:93, α=2:301 | gain 0, α=2, pool 4, R=[118,240] |
| |R|=3, exhaustive all triples with pool_weight≥4 | 30292 | 26683 | 3609 | α=1:558, α=2:23805, α=3:2320 | gain 0, α=3, pool 4, R=[0,476,656] |

Completeness notes:
- |R|=1: all centres with private neighbours; pool is that centre's private
  clique (α=1), gain always 0. No 1-for-k improvement.
- |R|=2: exhaustive over all pairs that can have pool size ≥3.
- |R|=3: exhaustive via pair-blocker-set/private-degree generation. An
  improving triple would need α≥4; a private-only pool over 3 centres is a
  union of ≤3 cliques (α≤3), so every relevant R contains a pair or triple
  blocker set; all such extensions with pool_weight≥4 were generated and
  tested (30,292 R; 26,683 with pool>3). Best α=3, never >3.
- Evidence: `d6_exchanges_output.json` and `d6_exchanges_r1_r3.log`.

**|R|=4 (not completed):** exact quad blocker sets = 9,442; the generated
relevant-4-set family has 150,550 sets (quads + triple extensions) and
223,750 adding pair-union candidates, but α evaluation was NOT run before the
hard wrap-up. No claim is made for |R|=4. `d6_exchanges.py` retains the full
code; rerun would enter that family.

## 3. Witnesses, verification, baseline

No candidate >1120 was produced, so no new witness JSON was created and the
shared verifier was not invoked on a new witness. Best M remains **1120**
(intermediate only; `1120^(1/6) = 3.222… < 3.2588407547461085`; M≥1198 is
required for the certified baseline). Base witness verified by our two exact
methods (`d6_structure_output.json["two_method_verification"]`).

## Files

- `lib_r2.py` — exact Z7^6 parse/index, two independent box-count methods,
  direct pairwise check, exact bitset MIS.
- `d6_structure.py` → `d6_structure_output.json`, `d6_blockers.json`
- `d6_exchanges.py` — blocker-repair exact search; `d6_exchanges_r1_r3.log`
  captured exact r1–r3 output; `d6_exchanges_output.json` full r1–r3 results.
- `README.md`, `submission.json`.

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w11
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_structure.py
# r1-r3 finished in ~52 s; the script then enters the unevaluated r4 family:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_exchanges.py
```

## Limitations / honesty

- No improvement over M=1120; no claim of global optimality.
- |R|=4 and larger repairs are open (only candidate counts generated).
- The structure census is exact for the supplied M=1120 witness; block counts
  rely on the exact integer convolution and an independent direct enumeration
  which agree.
- Closed upper-bound buckets untouched; this is lower-bound support work only.
