# lq-p3-w07 — Round-2 LNS trajectory set A from d=6 M=1120

Agent `lq-p3-w07`, Pod 3 Round-2 (`pod3_d6_support`), tree `tree-cf3b9aaf4be9b9c1`,
shared task `task-31`. Write scope: this directory only.
Read `SYNC_01.md` R2-1/R2-4 and `runs/round2/pod3_d6_support/ROUND2_PROTOCOL.md`.

## Exact commands

```text
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w07
export CUDA_VISIBLE_DEVICES=""
P=/opt/homebrew/opt/python@3.15/bin/python3
# Set A (pure sideways acceptance): 6 independent trajectories x 75 s
$P -B -W error lns_setA.py --trajectories 3 --seconds 75 --seed-base 20261221 --tag A1
$P -B -W error lns_setA.py --trajectories 3 --seconds 75 --seed-base 20262221 --tag A2
# Extended set B (sideways + 0.5% downhill acceptance, larger k): 4 trajectories x 60 s
$P -B -W error lns_setA.py --trajectories 2 --seconds 60 --seed-base 30261221 --tag B1 --p-down 0.005 --kmin 8 --kmax 80
$P -B -W error lns_setA.py --trajectories 2 --seconds 60 --seed-base 30262221 --tag B2 --p-down 0.005 --kmin 8 --kmax 80
# Shared verifier on final best witness
$P -B -W error ../../../../../checks/verify_lower_and_quantum.py --witness best_d6_M1120_base.json
```

(A1/A2 were run in parallel, each as its own process; B1/B2 likewise. All logs
captured in `run_*_stdout.txt` / `run_*_stderr.txt`.)

## Method (LNS set A)

`lns_setA.py` implements an independent-set LNS in `Z_7^6` (117,649 vertices,
closed-neighborhood degree 3^6-1=728), starting from the verified Round-1 base
`common/base/witness_d6_M1120.json` (M=1120).

- **Incremental blocker-count arrays:** `cnt[v] = |N[v] cap S|` is a length-117,649
  `int16` array, maintained incrementally with a precomputed `(117649,729)`
  int32 neighbor table `nb[v]`; `cnt[nb[v]] += 1` on adding v, `-=1` on removing v.
  A vertex is addable iff `cnt[v]==0`; S is independent iff `cnt[x]==1` for all
  x in S.
- **Moves:**
  - `swap1`: pick v not in S with `cnt[v]==1`, remove its unique blocker, add v,
    randomized greedy refill.
  - `ball`: pick v not in S with blocker count 2..9 (30 rejection draws,
    fallback uniform), remove `N[v] cap S`, add v, randomized greedy refill.
  - `krem`: remove k random vertices of S (k in 4..40 for A; 8..80 for B),
    randomized greedy refill.
  - `local`: blockers of a low-count vertex (2..12) plus 1..15 random extra
    removals, add v, refill.
  - **Randomized greedy refill:** repeatedly choose a uniformly random vertex
    with `cnt==0` (current addable set) and add it until none remain.
- **Acceptance:** sideways — a move is accepted if new size >= old size;
  strictly worse moves are reverted by restoring snapshots of `cnt`, `inS`, `S`.
  For the extended B runs only, a `-1` move is accepted with probability 0.005.
- **RNG:** all randomness comes from Python `random.Random(seed)` with fixed
  seeds listed in `lns_summary_*.json`; trajectories are reproducible
  (nb table and loop ordering deterministic).
- **Verification of every new global best:** (A) exact separable integer box sum
  of `1_S` over `Z_7^6`, asserting `cnt[x]==1` for all x in S; (B) direct cyclic
  coordinate pairwise Chebyshev test using numpy int64. For every new best with
  M>1120 the script would write a WITNESS_FORMAT `discrete_z7` JSON and run the
  shared verifier `checks/verify_lower_and_quantum.py --witness PATH`, capturing
  the report. **No new best >1120 was found**, so this path was not triggered;
  the final M=1120 best witness and the base were both two-method re-verified,
  and the final best was run through the shared verifier
  (`verify_best_d6_M1120.json`: `ok=true`, `accepted_as_certificate=1`).

## Results

| run | trajectories (fixed seeds) | seconds/traj | total iterations | accepted moves | strictly improving moves (new_len>old_len) | best M | end M |
|---|---|---:|---:|---:|---:|---:|---:|
| A1 | 3: 20261221, 20262221, 20263221 | 75 | 46,133 | 14,877 | 0 | 1120 | 1120 |
| A2 | 3: 20262221, 20263221, 20264221 | 75 | 45,556 | 14,695 | 0 | 1120 | 1120 |
| B1 | 2: 30261221, 30262221 | 60 | 16,905 | 4,500 | 4 | 1120 | 1119 |
| B2 | 2: 30262221, 30263221 | 60 | 16,488 | 4,331 | 5 | 1120 | 1119 / 1120 |
| **total** | **10 independent trajectories** | | **125,082** | **38,403** | **9 (all recoveries from 1119 to 1120)** | **1120** | |

- Set A (pure sideways, 91,689 iterations, ~7.5 minutes of trajectory wall time):
  **zero** strictly increasing moves; the state stayed at M=1120 throughout all
  six independent 75 s trajectories. Best M = **1120**.
- Extended set B (downhill acceptance 0.005, larger k): trajectory state drifted
  to M=1119 in 3 of 4 runs; the 9 strictly increasing moves only recovered
  1119 -> 1120, never exceeding 1120. Best M = **1120**.
- **No M>=1121 witness was found.** No explicit new record witness is written;
  the best set saved is the re-verified base M=1120 (sorted point list):
  `best_d6_M1120_base.json` (sha256
  `12771f82cebb2a544855e753bbcad98cd33c9d2bc59f3924425897f0da1548c9`).
  Shared verifier report `verify_best_d6_M1120.json` passes.
- Exact baseline relation: M=1120 at d=6 is below the certified-baseline
  threshold M>=1198 (`1120^1/6=3.2216... < 3.2588407547461085`); `M*10^96 >
  32588407547461085^6` is False. Honest label: intermediate record unchanged
  at M=1120, no corridor movement.

## Falsifier / limitations / blocker ledger

- LNS is a heuristic; the null result is **not** an optimality proof that
  M=1121 is impossible. It is an exact log of 125,082 moves from M=1120 with
  zero moves reaching >1120.
- Full per-iteration logs are in `trajectory_<tag>_<k>_log.json` with columns
  `[iter, kind, before, after_or_restored, accepted, bestM]`; summaries in
  `lns_summary_<tag>.json`. Exact hashes in `hashes_round2.txt`.
- No new best occurred, so no shared-verifier report for M>=1121 exists; the
  final best/base shared-verifier report is `verify_best_d6_M1120.json`.
- Falsifier: if any stored log has an accepted move with `after_or_restored >
  before` exceeding 1120, or any base/best witness fails either exact method or
  the shared verifier, the claim is refuted. Both exact methods passed for
  M=1120 base and best in `lns_summary_*.json` (`base_two_method_check`) and
  the shared verifier returned accepted for `best_d6_M1120_base.json`.

## Files

- `lns_setA.py` — runnable deterministic LNS implementation (blocker-count
  arrays, moves, refill, sideways/downhill acceptance, two exact verifiers,
  witness writer, shared-verifier call).
- `best_d6_M1120_base.json` — best explicit dataset (M=1120, discrete_z7).
- `lns_summary_A1.json`, `lns_summary_A2.json`, `lns_summary_B1.json`,
  `lns_summary_B2.json` — aggregate results/parameters/best events.
- `trajectory_{A1,A2}_{0,1,2}_log.json` (6 files) and
  `trajectory_{B1,B2}_{0,1}_log.json` (4 files) — exact per-iteration logs.
- `run_*_stdout.txt`, `run_*_stderr.txt` — captured console logs.
- `verify_best_d6_M1120.json` — shared verifier report on final best.
- `hashes_round2.txt` — sha256 for all files.
