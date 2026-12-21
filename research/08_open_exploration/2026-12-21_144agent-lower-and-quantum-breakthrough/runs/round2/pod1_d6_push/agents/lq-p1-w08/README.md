# lq-p1-w08 — Round 2: d=6 swap PT / LNS push from M=1120 (pod1_d6_push, R2-1 / task-29)

## Final result (honest)

- **Best verified M at d=6 remains `1120`** — the Round-2 START witness
  `runs/round2/pod1_d6_push/START_d6_M1120.json`
  SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
  re-verified here:
  - local two-method exact check (`verify_witness.py`): 0 conflicts by direct
    cyclic-coordinate check and 0 by big-integer bitmask, 1120 distinct points,
    minimum pairwise cyclic Chebyshev distance 2 (`logs/verify_start_M1120.txt`);
  - shared Pod-6 verifier (`checks/verify_lower_and_quantum.py --witness ...`):
    `ok: true`, status `verified`, summary `checked 1 / passed 1 / failed 0`,
    `accepted_as_certificate: 1` (`logs/shared_verify_start_M1120.{txt,json}`).
- **No verified improvement `M > 1120` was found.** No new witness, no
  `witness_d6_M*.json` above the start; `candidates/` is empty.
- `M=1120` is an **intermediate integer record only and NOT beating the
  certified baseline** `Theta(C7) >= 3.2588407547461085`:
  `1120^(1/6) = 3.222574778605177... < 3.2588407547461085`; the minimal d=6
  integer to beat the baseline is **1198**.
- Status: **numerical / negative heuristic evidence** (not an optimality proof).

## What was done

1. **Fast LNS engine `lns2_d6.py`** — seeded from START M=1120, mmap of a
   precomputed `(117649, 729)` int32 box-neighbour table (343 MB in `tmp/`),
   exact incremental conflict-count field `F`, in-place point array + index
   dict. Moves: ball(v) removing blockers of low-F free v (55%), rand(k)
   removing k=4..40 random points (30%), local blockers+extras (15%); greedy
   refill from zero-conflict candidates with min-damage sampling; accepts
   `n_added >= k` (sideways plateau walk) and rejects losses (`p_loss=0`).
   Every gain writes a WITNESS_FORMAT candidate JSON + npy checkpoint
   immediately.
2. **Two parallel LNS runs (~13 min, stopped at Round-2 wrap-up):**
   - Run A, RNG seed 11, default params (`logs/lns2_A_seed11.jsonl`):
     last captured status at `iters=124,800`, `t=795.1 s`, `157.0 it/s`,
     `M=1120`, `best_M=1120`, `gains=0`, accepted 93,612, rejects 31,188.
   - Run B, RNG seed 12, more aggressive rand/ball, 3 refill trials, damage
     prob 0.10 (`logs/lns2_B_seed12.jsonl`): last status at `iters=91,904`,
     `t=787.6 s`, `116.7 it/s`, `M=1120`, `best_M=1120`, `gains=0`,
     accepted 73,296, rejects 18,608.
   - **Combined: 216,704 LNS iterations, zero net-size gains, best_M never
     exceeded 1120.** Both runs were terminated cleanly at wrap-up; no
     `improve` event exists in either log.
3. **Short trials / profiling** (`lns2_trial_seed1.jsonl`,
   `lns2_prof_seed2.jsonl`, `lns2_prof_seed3.jsonl`, `lns2_trial.txt`,
   `micro.txt`): the 25 s trial (26.7 s, 2,560 iters, 95.9 it/s) had
   `delta_hist = {-7:5,-6:1,-5:9,-4:35,-3:70,-2:154,-1:318,0:1968}` and
   best_M=1120; profiling runs (seeds 2,3) also best_M=1120, gains=0.
   `micro.py` / `logs/micro.txt` records primitive timings under the then
   load (≈100–200 µs per 729-cell fancy scatter, 2.5 µs mmap row access).
4. **Fixed-cardinality swap parallel-tempering engine `pt_swap_d6.py`**
   implemented and **syntax-checked only** (`logs/syntax_check.txt`): per
   replica exact incremental forbidden-count field `F[x]` (box occupancy),
   energy `E = (sum_{p in S} F[p] - M)/2`, heat-bath local moves within `p+B`
   with exact `ΔE = F[q]-F[p]`, Metropolis global jumps from a refreshed
   low-F pool with `ΔE = -(F[p]-1)+F[q]-adj(p,q)`, geometric temperature
   ladder, adjacent-replica exchange `exp((β_i-β_j)(E_i-E_j))`, E-consistency
   checks, and immediate E=0 candidate saving. **It was not executed before
   the Round-2 wrap-up order**, so no PT results are claimed. Blocker: the
   host was severely overloaded (load average ≈412, swap ≈14.8 GB of 15.36 GB
   used, many concurrent Python/Lean processes) and the wrap-up arrived while
   the two LNS runs were still in progress.

## Blockers

- Extreme shared-machine load (load avg ≈412, swap ~14.8 GB used) cut effective
  throughput to ~100–160 LNS iterations/s per process and made profiling very
  noisy.
- Round-2 wrap-up arrived before the PT engine could be run and before longer
  multi-seed LNS / M+1 feasibility budgets could be explored.
- Negative result only: no proof that `M >= 1121` is impossible.

## Files

| File | Purpose |
|---|---|
| `lns2_d6.py` | fast LNS engine from M=1120 (ball/rand/local ruin + greedy refill) |
| `pt_swap_d6.py` | fixed-cardinality swap parallel-tempering engine (implemented, syntax-checked, not run) |
| `verify_witness.py` | standalone two-method exact witness verifier + exact baseline comparison |
| `micro.py` | primitive microbenchmark (`logs/micro.txt`) |
| `summarize2.py` | consolidate logs into `output.json` / `output.txt` |
| `output.json`, `output.txt` | consolidated machine-readable / text summary |
| `submission.json` | campaign Round-2 submission record |
| `logs/lns2_A_seed11.jsonl` | LNS run A (seed 11) status log |
| `logs/lns2_B_seed12.jsonl` | LNS run B (seed 12) status log |
| `logs/lns2_trial_seed1.jsonl`, `logs/lns2_trial.txt` | 25 s engine trial + delta histogram |
| `logs/lns2_prof_seed2.jsonl`, `logs/lns2_prof_seed3.jsonl` | profiling runs |
| `logs/verify_start_M1120.txt` | local two-method exact verification of START |
| `logs/shared_verify_start_M1120.txt/.json` | shared Pod-6 verifier pass on START |
| `logs/micro.txt` | microbenchmark output |
| `logs/syntax_check.txt` | syntax compile check of engine scripts |
| `logs/summarize2.txt` | summary capture |

(`logs/lns2_A_stdout.txt` / `lns2_B_stdout.txt` were empty because the processes
were stopped before normal exit; removed. `tmp/nbr_d6.npy` 343 MB and profiling
output were removed after the runs; `lns2_d6.py` rebuilds the neighbour table
automatically if `tmp/nbr_d6.npy` is missing. Run `lns2_d6.py` briefly or build
the table before running `pt_swap_d6.py`.)

## Reproduce (pinned environment)

Every Python invocation used:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

with `TMPDIR` inside this agent directory (`tmp/`). Examples:

```bash
python3 -B -W error lns2_d6.py --seconds 20 --rng-seed 1 --tag trial
python3 -B -W error lns2_d6.py --seconds 1800 --rng-seed 11 --log-every 15 --tag A
python3 -B -W error lns2_d6.py --seconds 1800 --rng-seed 12 --ball-prob 0.4 --rand-prob 0.35 \
    --ball-fmax 12 --tries 3 --damage-prob 0.10 --log-every 15 --tag B
python3 -B -W error verify_witness.py ../../START_d6_M1120.json
# from campaign root:
python3 -B -W error checks/verify_lower_and_quantum.py --witness runs/round2/pod1_d6_push/START_d6_M1120.json \
    --json-out runs/round2/pod1_d6_push/agents/lq-p1-w08/logs/shared_verify_start_M1120.json
python3 -B -W error summarize2.py
# PT engine (implemented, not executed in R2):
python3 -B -W error pt_swap_d6.py --Mtarget 1121 --rng-seed 1 --seconds 600
```

## Falsifier

- Of any claimed record: `verify_witness.py <witness.json>` reports a
  conflicting pair, duplicate, out-of-range coordinate, wrong length, or false
  exact rational comparison `M > (3.2588407547461085)^6`; the shared
  `checks/verify_lower_and_quantum.py --witness <witness.json>` is the final
  authority.
- Of the negative result reported here: any explicit 0-conflict `Z_7^6`
  witness with `M >= 1121` (especially `M >= 1198`), verified by both methods
  and the shared verifier, would refute the statement "best verified M found
  in Round 2 is 1120".

## Closed-bucket check

Constructive discrete lower-bound witness search (independent set in
`C_7^{\boxtimes 6}`), not an upper-bound spectral/certificate proposal. No
closed bucket 1–37 is proposed or relied upon; only explicit zero-conflict
integer coordinates count.
