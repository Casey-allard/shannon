# Part B — d6 M1119/M1120 prefix-pruned kernel plan and measurements

Status: **plan + exact pair-count measurements only**; no new Lean module was
launched because the lead issued the Round-2 wrap-up order to stop launching
new Lean modules. No theorem about M1119/M1120 is claimed here.

Read-only inputs (exact-verified by shared verifier in Round 1):

- `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1120.json`
  (sha256 prefix `ed86c4fe`, 1120 points in `Z_7^6`)
- `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json`
  (sha256 prefix `53f0c2b0`, 1119 points in `Z_7^6`)

Both are intermediate records strictly below the baseline threshold M>=1198;
no corridor move is claimed.

## Why naive decide is slow

Naive `p5CheckList` on all 1120 points checks `1120*1119/2 = 626,640`
unordered pairs in the kernel. Round-1 measured kernel cost was
~1.75 ms/pair, extrapolating to ~18 min CPU for full naive `decide`.

## Balanced prefix-block decomposition

Partition the 1120 points by their first `k` coordinates (`prefix`); points
with the same prefix form a bucket. Two points can conflict only if their
prefixes are cyclic-close in **all** `k` prefix coordinates (cyclic distance
on `Z/7` less than 2 in each coordinate). Therefore:

- within each bucket check all pairs;
- across buckets check only bucket pairs `(p,q)` whose prefixes satisfy
  `∀ i<k, p5Cyc 7 p_i q_i < 2`;
- for each surviving pair, check only the remaining `6-k` suffix coordinates.

For a sound Lean checker, define a Bool prefix-conflict test, bucket the list
into 343 possible 3-coordinate prefix buckets (e.g. a `List (List Z7Point 6)`
indexed by `7^3` prefix codes, or `List.filter` buckets), and prove generic
soundness by induction: if every same-bucket pair and every close-bucket
cross pair is suffix-nonconflicting, then every pair of distinct points is
nonconflicting (and duplicates are caught by self-conflict as before).

## Measured exact candidate-pair counts on M1120

Computed by Python from the read-only M1120 witness (cyclic-close in all
prefix coordinates):

| prefix length k | nonempty buckets | max bucket size | candidate unordered pairs | same-bucket pairs | close cross-bucket pairs |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 213 | 264,288 | 96,044 | 7 |
| 2 | 49 | 39 | 112,586 | 13,570 | 196 |
| 3 | 334 | 8 | **47,672** | 1,676 | 4,232 |
| 4 | 958 | 2 | 19,376 | 162 | 14,384 |
| 5 | 1,116 | 2 | 6,169 | 4 | 6,138 |

At `k=3` every bucket has 22–27 nonempty prefix-close buckets on average
(26.34), and the surviving candidate count is 47,672 (a **13.1x** reduction
from 626,640). At `k=4` it is 19,376 (32.3x reduction). A `k=3` or `k=4`
prefix-pruned checker is the recommended prototype; timing of the actual Lean
kernel reduction still needs to be measured (not done here).

## Suggested deliverables for the next continuation

- `witness_d6/SeedD6.lean`: canonical `Z7Point 6` definitions, prefix-bucket
  checker, generic soundness theorem, literal M1120 points, subset/full
  `decide` theorem if kernel timing permits.
- Store the measured naive vs pruned kernel wall/CPU times and the exact
  pair-count ledger above under `witness_d6/`.
