# lq-p1-w18 — Round-2 R2-1 d=6 push (exact fiber MILP + plateau/annealing LNS)

**Agent:** `lq-p1-w18` — Pod 1 Round-2 d=6 push (`pod1_d6_push`, task-29,
tree-cf3b9aaf4be9b9c1).
**Write scope:** only this directory (`runs/round2/pod1_d6_push/agents/lq-p1-w18/`).

## Headline

| item | value |
|---|---|
| Start witness | `runs/round2/pod1_d6_push/START_d6_M1120.json`, M=1120, d=6, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` |
| **Best verified M (d=6)** | **1120** (= START, re-verified; **no improvement found**) |
| New witness `witness_d6_M>1120` | **none** (no M>1120 zero-conflict witness found) |
| Shared verifier | `checks/verify_lower_and_quantum.py` v1.1.0 PASS on the M=1120 copy (`shared_verifier_M1120.txt`) |
| Certified-baseline threshold at d=6 | **M ≥ 1198** (not reached; M≥1121 would be an intermediate integer record) |
| `status` | `computer-assisted (exact arithmetic)` — exact verification + exact fiber-saturation negative evidence + numerical annealing negative result |

The copy `witness_d6_M1120.json` in this directory is the **same point set** as
START (set-equality confirmed; JSON re-serialized by `fiber_lns.py`; file
sha256 `f54ff93749b5884028edea14ae9497ef6084ab133882c82d8762bc92b0495074`,
sidecar `witness_d6_M1120.json.sha256`). It is **not** a new record and is not
claimed as one. No `witness_d6_M1121+` exists.

## Exact evidence

### 1. START witness verification & conflict structure (`analyze_start.py`, `analysis_start.txt`)

* d=6, M=1120; zero-conflict PASS by both independent exact methods in
  `z7lib6.py`: big-integer bitmask dilation and direct chunked cyclic
  Chebyshev pairwise test.
* Exact separable 6-D integer sliding-window conflict counts
  (`full_conf`, 0.002 s): occupied closed-neighbourhood counts all 1, energy
  (conflicting pairs) = 0.
* **Empty points with conflict count 0: 0** → maximal (no direct +1).
* Empty points with conflict count 1: **238** (single-conflict plateau
  candidates); count 2: **1513**.
* Coordinate value counts uneven in x0 (`[197,145,208,84,213,122,151]`) and
  near-uniform in x1..x5.

### 2. Exact single-fiber saturation (`fiber_lns.py`, exact HiGHS MILP `mip_rel_gap=0`)

For a chosen set of fixed coordinates the state splits into fibers over the
remaining coordinates. For each fiber we build the **allowed suffix pool** =
points not conflicting with any outside-fiber point, and solve the induced
maximum independent set **exactly** (`scipy.optimize.milp` / HiGHS). Current
slice is always an independent subset of the allowed pool, so MIS ≥ current
size; MIS > current would strictly increase M.

* All **15 coordinate pairs × 49 fibers = 735** pair-fibers examined, **721
  exact MILPs** solved (allowed pools 8..229) → **gain = 0**, M stays 1120
  (`fiber_lns_log_pairs_s0.txt`, `fiber_lns_pairs_s0_stdout.txt`).
* All **20 coordinate triples** (343 fibers each, allowed pools ≤ 32) →
  **3960 exact MILPs** solved → **gain = 0**, M stays 1120
  (`fiber_lns_log_triples_s0.txt`, `fiber_lns_triples_s0_stdout.txt`).
* Conclusion: the M=1120 state is saturated under **every** single
  2-coordinate and 3-coordinate fiber re-optimization.

### 3. Plateau walk and simulated annealing (`anneal_d6.py`)

Fast dense-conflict engine: occ uint8 length 7^6=117649, closed-neighbourhood
counts uint16 (O(1) lookups), 729-entry neighbourhood updates.

* **Plateau walk** at M=1120 (swaps p→q with q having unique conflict p;
  after each swap check whether a point in N(p) became conflict-free):
  2 seeds × 1,000,000 proposals → **no addable point**, M stayed 1120
  (`run_plateau_s1/anneal_log_plateau_s1.txt` 138.3 s, final stale=777756;
  `run_plateau_s2/anneal_log_plateau_s2.txt` 137.7 s, stale=469691 at 600k).
* **Fixed-target M=1121 simulated annealing**: add a minimum-conflict empty
  point (all chosen had old conf=1 → initial E=1), then relocation moves
  p→q with q sampled from N(p), exact delta = conf[q] − conf[p], geometric
  cooling over 250,000 proposals per attempt. Four independent seeds /
  schedules; attempt 0 completed in each:
  * seed 2, T 0.55→0.15, q=107233: E_end=89, **bestE=1**;
  * seed 3, T 0.90→0.25, q=22596: E_end=578, **bestE=1**;
  * seed 4, T 0.35→0.10, q=22596: E_end=14, **bestE=1**;
  * seed 5, T 0.70→0.20, q=67827: E_end=305, **bestE=1**.
  **E=0 was never reached**, so no M=1121 witness was saved. Attempt 1 of
  each probe was interrupted by the round-2 wrap-up order (logs end after
  the attempt-1 start line).
* Smoke test (`anneal_log_smoke.txt`): plateau 3000 moves in 0.7 s, anneal
  3000 proposals in 0.2 s; bestE=1.

### 4. Shared verifier

`checks/verify_lower_and_quantum.py --witness runs/round2/pod1_d6_push/agents/lq-p1-w18/witness_d6_M1120.json`
returned `ok: true`, `accepted: true`, `passed: 1`, `failed: 0`,
`methods_agree: true` (both `conflict_bigint_bitmask` and
`conflict_direct_cyclic` true; `beats_certified_baseline: false`, root
3.22257477860518 < baseline; minimal target M=1198). Captured in
`shared_verifier_M1120.txt`.

## Files

Scripts: `z7lib6.py` (generic exact two-method verifier + SHA-256),
`analyze_start.py`, `fiber_lns.py` (exact fiber allowed-pool MILP LNS),
`anneal_d6.py` (dense-conflict plateau walk + SA engine).

Outputs: `output.json` (machine-readable summary), `analysis_start.txt`,
`fiber_lns_log_pairs_s0.txt`, `fiber_lns_log_triples_s0.txt`,
`fiber_lns_pairs_s0_stdout.txt`, `fiber_lns_triples_s0_stdout.txt`,
`run_plateau_s1/anneal_log_plateau_s1.txt`,
`run_plateau_s2/anneal_log_plateau_s2.txt`,
`run_anneal_s2/anneal_log_s2.txt`, `run_anneal_s3/anneal_log_s3.txt`,
`run_anneal_s4/anneal_log_s4.txt`, `run_anneal_s5/anneal_log_s5.txt`
(plus each run dir's `stdout.txt`), `anneal_log_smoke.txt`,
`shared_verifier_M1120.txt`, `witness_d6_M1120.json` +
`witness_d6_M1120.json.sha256` (start-state copy, not a new record).

## Falsifier

Re-run `analyze_start.py` (either exact verifier failing on START),
`fiber_lns.py` (any fiber MILP returning MIS > current slice), or
`anneal_d6.py` (any accepted full state with E=0 at M≥1121). Any explicit
zero-conflict Z7^6 witness with M≥1121 in WITNESS_FORMAT would refute "no new
record found".

## Closed-bucket check

Constructive finite discrete lower-bound verification/search (independent
sets in `Z_7^6`, the strong power of C7); no closed Bucket 1–37 upper-bound
engine is invoked or revived, and no asymptotic Theta(C7) claim is made.
`closest_buckets: []`.

## Blockers / wrap-up state

Single 1/2/3-coordinate fiber moves are exact-saturated; 2M plateau proposals
found no addable point; fixed-M=1121 SA best energy remained 1; remaining
anneal probes were stopped by the round-2 wrap-up. Machine load average was
270–450 from concurrent campaign agents. Best verified M stays **1120**.
