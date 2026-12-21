# lq-p1-w08 — d=6 simulated annealing / parallel tempering (Pod 1, Round 1)

## Result (honest, final for this session)

- **Best verified M at d=6: `1118`** — the read-only campaign seed
  `seeds/d6_M1118.txt` re-verified by two independent exact methods (0 pairwise
  conflicts, minimum pairwise cyclic Chebyshev distance = 2).
- **No improvement `M > 1118` was found.** No new witness was produced; there
  is no `witness_d6_M*.json` in this directory and `candidates/` is empty.
- `1118` is an **intermediate integer record only and does NOT beat the
  certified baseline** `Theta(C7) >= 3.2588407547461085`: `1118^(1/6) =
  3.221614964573153... < 3.2588407547461085`, and the minimal d=6 integer to
  beat the baseline is **1198**.
- Status: **numerical / negative heuristic evidence** (not a proof that
  `M >= 1119` is impossible).

## What was done (saved evidence)

1. **Seed verification** — `analyze_seed.py` → `logs/analyze_seed.{txt,json}`
   - M=1118, d=6, N=7^6=117649, no duplicates, all coordinates in [0,6].
   - Method 1 direct cyclic-coordinate pair check: conflicts = 0,
     min pairwise max-cyclic-distance = 2.
   - Method 2 big-integer bitmask over all 7^6 cells and 728 offsets: ordered
     conflicts = 0.
   - Seed SHA-256: `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a`.
   - `verify_witness.py` additionally re-verified a reference-only
     WITNESS_FORMAT copy `logs/seed_reference_d6_M1118.json` (sha256
     `35d663d27924a87fce842d5c5b20a73a3dd48aefd7b8e22755445ff52042591c`):
     method1 conflicts 0, method2 conflicts 0, `beats_certified_baseline:
     false`, `minimal_M_to_beat_baseline: 1198`; exact check
     `1118 > (3.2588407547461085)^6 = 1197.784899170007 -> False`
     (`logs/verify_seed_reference.txt`).
2. **Exhaustive 1→2 exchange probe on the seed** — `probe_1to2.py` →
   `logs/probe_1to2.{txt,json}`
   - 219 free sites have box-conflict count F=1 (each has exactly one blocker);
     1524 free sites have F=2.
   - 214 blockers carry dependent F=1 sites; only 5 blockers carry 2 dependent
     F=1 sites; 5 candidate pairs checked; **0 compatible 1→2 exchanges**.
     So the seed is 1→2 locally optimal: no single blocker can be replaced by
     two mutually compatible F=1 sites.
3. **Local-move slack probe** — `probe_moves.py` → `logs/probe_moves.{txt,json}`
   - Every occupied point's 3^6 box contains exactly 1 occupied point; 728 free
     sites per box.
   - Minimum F among free box-neighbours per occupied point:
     `{1: 214, 2: 858, 3: 45, 4: 1}`. 214 points have an F=1 neighbour, 1072
     have an F<=2 neighbour.
4. **Guided ruin-and-recreate LNS with finite-temperature acceptance** —
   `lns_d6.py`, 20.1 s trial, RNG seed 1 (`logs/lns_seed1.jsonl`,
   `logs/lns_trial.txt`)
   - 24,576 iterations at 1,222.2 iter/s. State is always a 0-conflict
     independent set; moves pick a low-F free target x (kmax=4,
     kprobs=0.4,0.3,0.2,0.1), remove its blockers, greedily refill the freed
     zero-conflict candidates (50% min-damage among 8 random samples), accept
     net gains always, equal-size moves with p=0.5, losses with
     `exp(net/T)` at T=0.35.
   - M0=1118, **best_M=1118**, final_M=1113. **Zero `improve` events.**
   - `acc_improve=87` counts accepted net +1 moves relative to a drifted
     current size (e.g. climbing back from 1113); none raised best_M above
     1118. delta histogram: `{-3:162, -2:619, -1:1526, 0:22182, 1:87}`.
   - `best_pot` (max observed number of F=1 free sites during the walk) = 313
     vs. 219 at the seed — the plateau walk does reach higher-slack states, but
     none extended past M=1118 within the trial.
5. **Primitive benchmarks** — `bench_update.py` → `logs/bench_update.txt`
   - (N,729) int32 neighbour table build 16.2 s / 343 MB; precomputed-neighbour
     box update ≈16 µs; this table is kept only in `tmp/` during runs and is
     cleaned up (rebuilt automatically by `lns_d6.py` / `bench_update.py`).
   - Convolution box-sum 1.36 ms; np.ix_ box update 159 µs.

## Interpretations and blockers

- The saved LNS trial is a **single short heuristic run** (20 s, one RNG seed).
  It is exact negative evidence for that run only; it is **not** a proof that
  `M >= 1119` is impossible.
- The harness restart interrupted the planned multi-seed/long LNS runs and the
  fixed-cardinality swap **parallel-tempering** engine; `sa_swap_d6.py` was not
  written before the interruption and is not listed as a deliverable. The
  `lns_d6.py` engine does implement finite-temperature acceptance, geometric
  reheating hooks (`--reheat-iters`, `--temp-low`, `--temp-high`), several RNG
  seeds, and checkpointed best candidates, but only the 20 s trial above was
  executed and captured.
- No witness file was created because no state with M>1118 (and in particular
  no 0-conflict state above 1118) was ever found; `witness_d6_M*.json` must not
  be claimed. The only exact zero-conflict data verified here is the seed
  itself (reference copy under `logs/` for verification only).

## Files

| File | Purpose |
|---|---|
| `analyze_seed.py` | load seed, two-method exact 0-conflict check, F-field stats |
| `probe_1to2.py` | exhaustive 1→2 exchange probe on seed |
| `probe_moves.py` | local-move slack statistics (`min F` per box) |
| `bench_update.py` | neighbour-table build / box-update benchmarks |
| `lns_d6.py` | guided ruin-and-recreate LNS + SA acceptance (auto-builds tmp table) |
| `verify_witness.py` | standalone two-method exact witness verifier + exact baseline comparison |
| `summarize.py` | consolidate logs into `output.json` / `output.txt` |
| `make_seed_reference.py` | write reference-only seed copy in WITNESS_FORMAT layout |
| `output.json`, `output.txt` | consolidated machine-readable / text summary |
| `submission.json` | campaign submission record |
| `logs/analyze_seed.{txt,json}` | seed verification + F/slice statistics |
| `logs/probe_1to2.{txt,json}` | 1→2 exchange negative result |
| `logs/probe_moves.{txt,json}` | local move statistics |
| `logs/bench_update.txt` | benchmark timings |
| `logs/lns_seed1.jsonl`, `logs/lns_trial.txt` | full LNS trial log |
| `logs/seed_reference_d6_M1118.json` | reference-only seed copy (not a new record) |
| `logs/verify_seed_reference.txt` | two-method verifier output for the seed reference |
| `logs/summarize.txt` | summary capture |

## Reproduce (locked interpreter)

Every Python invocation used:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

with `TMPDIR` set inside this agent directory (`tmp/`). Examples:

```bash
python3 -B -W error analyze_seed.py
python3 -B -W error probe_1to2.py      # needs tmp/nbr_d6.npy (run bench_update.py first)
python3 -B -W error probe_moves.py     # needs tmp/nbr_d6.npy
python3 -B -W error lns_d6.py --seconds 20 --rng-seed 1 --log-every 5
python3 -B -W error make_seed_reference.py
python3 -B -W error verify_witness.py logs/seed_reference_d6_M1118.json
python3 -B -W error summarize.py
```

(`tmp/nbr_d6.npy` is removed after the session; `bench_update.py` rebuilds it.)

## Falsifier

- Of any claimed record: run `verify_witness.py <witness.json>`; a conflicting
  pair, duplicate, out-of-range coordinate, wrong length, or false
  `M > (3.2588407547461085)^6` comparison refutes the claim.
- Of the negative result reported here: any explicit 0-conflict `Z_7^6`
  witness with `M > 1118` (especially `M >= 1198`, verified by
  `verify_witness.py`) would refute the statement "best verified M found here
  is 1118".

## Closed-bucket check

This work is a constructive discrete lower-bound witness search (independent
set in `C_7^{\boxtimes 6}`), not an upper-bound proposal. No bucket 1–37 of the
master obstruction map is relied upon or revived; the only objective was an
explicit zero-conflict integer witness.
