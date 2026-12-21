# qd-p5-w04 — Round 2 (task-45), d=10 M=134753 compressed-certificate analysis + scoped Lean cert

## Status (honest wrap-up scope)

**Full d=10 M=134753 kernel certificate: NOT completed before the Round-2 wrap-up.**
Delivered under wrap-up:

1. **Compiled scoped Lean certificate** (`qd-p5-w04.lean`, exit 0): generic sound
   pairwise d=10 checker `p5CheckList_sound`, plus the kernel-checked packing of the
   **first 8 points** of the verified d=10 M=134753 witness:
   `Pod5.p5SeedSub_packing : ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 8`.
2. **Exact d=10 trie/bucket measurements and compressed-certificate analysis** for the
   full witness (in `stats.json`, `analyze_rect.py`, `analyze_factors.py`,
   `analyze_U.py`, `stats_d10.py`, `explore_d10.py`).
3. **Ready compressed full-certificate design** using the lead's 9-rectangle
   decomposition: 710-point labeled universe U, 54 mask constraints, depth-4 trie
   checker, all counts measured, with data in `d10_cert_data.json`. The Lean proof of
   the product/rectangle composition theorem and mask-trie soundness was not completed
   before wrap-up.

## Verified witness

`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`
sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`;
134,753 distinct points in `Z_7^10`. This is a recovery/equal of the prior BPZ d10
record, 340 short of the baseline-beating threshold 135,093; it is not a new record
and does not move the certified corridor.

## Exact d=10 flat-prefix statistics (natural prefix coords 0..k-1)

| k | nonempty buckets | max bucket | same-bucket pairs | close bucket pairs | candidate point pairs |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 20,174 | 1,298,611,509 | 7 | 3,891,399,599 |
| 2 | 49 | 3,295 | 186,527,485 | 196 | 1,667,371,215 |
| 3 | 341 | 752 | 29,465,134 | — | 710,688,313 |
| 4 | 666 | 718 | 24,375,672 | — | 252,176,445 |
| 5 | 710 | 367 | 23,645,001 | — | 29,416,385 |
| 6 | 4,577 | 55 | 3,328,798 | — | 12,553,310 |
| 7 | 20,482 | 10 | 424,741 | — | 5,317,432 |
| 8 | 122,754 | 3 | 12,015 | — | 2,204,942 |

Naive unordered pairs: 134,753·134,752/2 = 9,079,130,128. Direct trie checking of the
full 134k-point witness would require deep tree literals / millions of candidate pairs
and was assessed as too heavy for the wrap-up window.

## Lead decomposition verified exactly

The full witness is the disjoint union of 9 rectangles `RC_i × F_i` in
`Z_7^5 × Z_7^5` (first 5 coords × last 5 coords):

| i | |RC_i| | |F_i| | product |
|---:|---:|---:|---:|
| 0 | 32 | 367 | 11,744 |
| 1 | 327 | 359 | 117,393 |
| 2 | 3 | 348 | 1,044 |
| 3 | 5 | 341 | 1,705 |
| 4 | 5 | 26 | 130 |
| 5 | 3 | 19 | 57 |
| 6 | 290 | 8 | 2,320 |
| 7 | 26 | 8 | 208 |
| 8 | 19 | 8 | 152 |
| **sum** | **710** | | **134,753** |

- The 9 fibers `F_i` are the 9 distinct fiber sets of the projection onto coords 0..4,
  with class sizes (number of x-values sharing that fiber) `[32,327,3,5,5,3,290,26,19]`
  and fiber sizes `[367,359,348,341,26,19,8,8,8]`.
- Every `RC_i` and every `F_i` is a packing in `Z_7^5` (0 conflicts each).
- All 36 rectangle pairs are cross-separable in one half: 26 in the X half, 10 in the
  Y half; every Y-separated pair has disjoint F_i,F_j.
- All 18 factor sets are subsets of a common 710-point d5 universe U (the union of the
  `RC_i`; the union of all factor sets is also exactly U). U has only **2,014 close
  pairs** in `Z_7^5`.

## Compressed full-certificate design (ready tooling; Lean proof pending)

- Label each point of U with a 54-bit Nat mask: bits 0..8 = membership in `RC_i`,
  bits 9..17 = membership in `F_i`, bits 18..53 = membership in the chosen separating
  union (`RC_i ∪ RC_j` for X-separation, or `F_i ∪ F_j` for Y-separation) for each of
  the 36 rectangle pairs.
- Verified in Python: for every one of the 2,014 close pairs in U, the two masks have
  **empty intersection** (0 bad pairs). Mask bit-counts: 10→8, 11→327, 13→45, 14→298,
  20→32.
- Depth-4 trie over U with root coordinate order `(4,3,2,1)` and leaf suffix coord 0:
  666 nonempty leaves (622 singleton, 44 doubletons), 666 internal nodes at leaf-parent
  depth, internal-node counts `{0:1, 1:7, 2:49, 3:340}`, max bucket 2.
  Candidate point pairs: **7,480** = 44 same-leaf + 7,436 close-cross-leaf.
- Simulated kernel workload: **35,495** `close` evaluations (44 within-leaf, 7,436
  cross-leaf, 1,589 sibling child-pair tests, 26,426 cross-node child-pair tests) and
  2,014 mask-AND tests. This is comparable in size to the completed Round-1 d6
  certificate (43,416 close calls), so a full compressed kernel certificate is feasible
  but requires the product/rectangle composition theorem and mask-trie soundness proof.
- `stats_d10.py` regenerates all numbers; `d10_cert_data.json` contains U, masks, and
  separation choices; `stats.json` is the machine-readable ledger.

## Lean artifacts (compiled and verified)

- `qd-p5-w04.lean` sha256 `0f75bebe9c29f415380908ec803efac80d1fcd5a4575c962d715bca6eb3b60b2`.
- Lean 4.32.2, `/opt/homebrew/bin/lean qd-p5-w04.lean`: exit code 0;
  `real 3.65s / user 0.66s / sys 0.17s`.
- Axiom union `{Quot.sound, propext}` (subset of allowed); 9 exported declarations
  printed in `compile.log` / `axioms.log`.
- Shared verifier v1.1.0 with `--rerun-lean`: `ok=True`, `status=verified`,
  summary `{'accepted_as_certificate': 1, 'checked': 1, 'failed': 0, 'passed': 1}`; static forbidden-token hits 0; imports only `Init`,
  `Init.Omega`.

## Files

`qd-p5-w04.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, `compile.time`,
`lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`, `README.md`,
`submission.json`, `stats.json`, `d10_cert_data.json`, `stats_d10.py`,
`explore_d10.py`, `analyze_rect.py`, `analyze_factors.py`, `analyze_U.py`,
`analyze_U.json`.

## Blockers

Round-2 wrap-up arrived before the full compressed Lean proof was implemented. The
full d10 M=134753 witness remains verified by the Round-1 pinned exact verifier, but
this agent's Round-2 Lean module only kernel-certifies its first 8 points.
