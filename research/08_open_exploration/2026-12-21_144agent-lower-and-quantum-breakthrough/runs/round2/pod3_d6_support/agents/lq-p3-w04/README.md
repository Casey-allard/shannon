# lq-p3-w04 — Round-2 d=6 small-blocker exchange search around M=1120

**Agent:** `lq-p3-w04` (Pod 3 → reallocated d=6 discrete support)
**Campaign tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3,lq-reallocate`; **shared task:** `task-31`
**Protocol:** `runs/round2/pod3_d6_support/ROUND2_PROTOCOL.md`; `SYNC_01.md` orders R2-1/R2-4
**Status:** **killed within the assigned family** — exact bitset branch-and-bound for every outside vertex with `c(v) in {1,2,3}` gives **exact max gain = 0** and **exact max total = 1120**. No new witness, no new record.
**Best M:** `1120` (unchanged Round-1 intermediate record; certified-baseline threshold is `M >= 1198`).
**Pinned interpreter:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## 1. Task and baseline

Per R2-1/R2-4 and the Round-2 Pod-3 protocol, start from the verified intermediate record
`runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`
(`witness_id=lq-p1-w09-d6-M1120-lns-v1`, d=6, M=1120, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, hash re-checked in the script).
For every outside vertex `v in Z_7^6 \ S` compute the blocker set/count

```
N[v] = v + {-1,0,1}^6  (mod 7),     |N[v]| = 3^6 = 729
B(v) = N[v] intersect S,            c(v) = |B(v)| = |N[v] intersect S|.
```

For a target `v` with `R = B(v)`, removing `R` from `S` unlocks exactly the vertices whose
blocker set is a non-empty subset of `R`:

```
F(R) = union_{nonempty T subset R} G(T),     G(T) = { u : B(u) = T }.
```

The exact maximum after the exchange is `M - c(v) + alpha(F(R))`, i.e.
`gain(v) = alpha(F(R)) - c(v)` over the baseline `M=1120`. `alpha(F(R))` is computed exactly by
bitset branch-and-bound and independently cross-checked by exhaustive `2^|F(R)|` subset
enumeration.

## 2. Exact blocker counts for all 116,529 outside vertices

`N = 7^6 = 117,649`, `|S| = 1120`, outside vertices `= 116,529`. Closed-neighborhood
incidence gives the following full histogram of `c(v)` over **all outside vertices**
(all integer counts exact):

| c(v) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| #outside | 238 | 1513 | 4625 | 10158 | 15156 | 19122 | 19910 | 16855 | 12353 | 7992 | 4506 | 2301 | 1052 | 461 | 186 | 58 | 32 | 9 | 2 |

* `c(v) = 0` occurs for **0** outside vertices: `S` is maximal (no free single-vertex addition).
* Minimum outside `c` is 1; maximum is 19.
* `sum_{v outside} c(v) = 815,360 = 1120 * 728 = M*(3^6 - 1)`, matching the exact identity
  (each of the `M` codewords has `3^6-1 = 728` outside neighbours and its own `c=1`).
* `sum_{all vertices} c(v) = 816,480 = 1120 * 729`; every codeword has `c=1` (S independent).
* Every target blocker set was verified to satisfy `len(B(v)) == c(v)` for all 6,376 targets.

## 3. Exact alpha and gain per blocker class (`c in {1,2,3}`)

| c(v) | targets `v` | distinct blocker sets `R` | free-size min..max | alpha distribution | gain distribution | max gain |
|---:|---:|---:|---|---|---|---:|
| 1 | 238 | 234 | 2..3 (2:230, 3:4) | `1: 234` | `0: 234` | **0** |
| 2 | 1513 | 1364 | 3..7 (3:838, 4:423, 5:75, 6:25, 7:3) | `2: 1364` | `0: 1364` | **0** |
| 3 | 4625 | 4176 | 4..12 (4:1310, 5:1510, 6:789, 7:386, 8:133, 9:31, 10:15, 12:2) | `3: 4176` | `0: 4176` | **0** |

* **Targets tested:** `238 + 1513 + 4625 = 6,376` outside vertices, covering every outside
  vertex with `c(v) in {1,2,3}`.
* **Distinct blocker classes solved:** `234 + 1364 + 4176 = 5,774`; all 6,376 targets are
  mapped to their class in the per-class ledger.
* **Exact outcomes:** for every one of the 5,774 distinct blocker sets,
  `alpha(F(R)) = c` exactly; hence every target exchange gives total `1120 - c + c = 1120`.
  No gain (and no loss) occurs anywhere in these three classes:
  `improving unique blocker sets = 0`, `improving target vertices = 0`.
* **Global exact max gain over all c in {1,2,3}: `0`.**
* **Exact max total after any c in {1,2,3} exchange: `1120`.** No witness with `M > 1120`
  was found, so no new witness was materialized and no shared-verifier candidate exists.
  This is **not** a global optimality claim: `c(v) >= 4` exchanges, multi-ball moves and
  non-ball moves are outside this assigned computation and remain open.

### Exactness / audit note

The branch-and-bound uses only valid upper bounds (bit-count and a greedy partition of the
candidate set into cliques of the conflict graph; each clique contributes at most one vertex
to an independent set). An earlier draft used a greedy proper-coloring bound of the conflict
graph, which is **invalid** for alpha (a color class is independent, not a clique); the
built-in exhaustive subset cross-check immediately caught it. The final script contains the
corrected clique-cover bound, and **every one of the 5,774 alpha values** is independently
reproduced by exhaustive enumeration of all `2^|F(R)|` subsets (`|F(R)| <= 12`):
`alpha_cross_check_sets = 5774`, `alpha_cross_check_all_match = true`. Whenever alpha >= 2,
the selected independent set was also checked by both direct cyclic pairwise and box-bitmap
methods.

## 4. Shared verifier on the baseline witness

No new witness exists (max total 1120). For completeness the shared verifier was run on the
starting baseline witness and its report is captured:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
    --witness runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json \
    --json-out runs/round2/pod3_d6_support/agents/lq-p3-w04/base_shared_verifier_report.json
```

Result: verifier `v1.1.0`, `ok=true`, `accepted=true`, `status=verified`,
`checked=1, passed=1, failed=0`; details `bits=1120`, `bigint_point_count=1120`,
methods `bigint_grid_shifted_union` and `direct_bucketed_cyclic_chebyshev`, hash matches
`ed86c4fe...`; `beats_certified_baseline=false`, minimal target `M=1198`.
(Report: `base_shared_verifier_report.json`; log: `base_shared_verifier.log`.)

## 5. Scripts, outputs, hashes and reproduction

| file | sha256 | purpose |
|---|---|---|
| `exchange_search.py` | `8526985847e4275308d31f29dbe63753dd48d7c0d18d974032bf9dda357028ef` | deterministic exact search (blockers + B&B alpha + brute-force cross-check + ledger) |
| `search_results.json` | `ae4d978d1e8639c5067c1d9c62236380be1b1165cc011c653e4c3225c9f2174e` | full exact results: histogram, per-class stats, 5,774-row ledger |
| `run_search.log` | `83d457c71ea16597b517456447eb25eaa854e19b24c9d80048e5b6f3b7b80f82` | captured stdout of the pinned run (timing note only) |
| `base_shared_verifier_report.json` | `8f62bc8a282da5de474c307c8460ea43d09a86a5a3701ed0e3474363510be1eb` | shared verifier report on baseline M1120 |
| `base_shared_verifier.log` | `8f62bc8a282da5de474c307c8460ea43d09a86a5a3701ed0e3474363510be1eb` | captured shared-verifier output |

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exchange_search.py
```

The script asserts the baseline sha256, exact histogram/sum identities, `alpha == alpha_bruteforce`
for all 5,774 classes, and currently `global_max_gain == 0`. If a future variant found a
class with `alpha > c`, the assertion would fail loudly rather than silently certifying;
any improvement must then be materialized as a `discrete_z7` WITNESS_FORMAT JSON and passed
through the shared verifier.

## 6. Ledger and scope

The full **blocker/exchange ledger** is in `search_results.json` → `ledger` (5,774 rows):
for each unique `R`: `c`, blocker ids `R`, decoded `R_coords`, target vertex ids/count,
`free_size`, exact `alpha`, exact `gain = alpha - c`, selected MIS ids and B&B nodes.
Per-class aggregates and the full histogram are in `search_results.json` →
`per_class` and `blocker_count`. No global optimality claim is made; the exact statement is
confined to the `c(v) in {1,2,3}` single-blocker-set exchange family around this M=1120 witness.
No files outside this Round-2 agent directory were modified; no caches/binaries/git; no new
record or baseline movement is claimed.
