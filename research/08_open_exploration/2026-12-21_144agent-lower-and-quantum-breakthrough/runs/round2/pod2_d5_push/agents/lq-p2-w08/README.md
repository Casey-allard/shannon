# lq-p2-w08 — Round 2: direct discrete Z7^5 M>=368 search (simulated annealing)

## Result (honest)

**No zero-conflict independent set of size >=368 was found.** The best exactly
verified zero-conflict object remains the provided baseline seed
`seeds/d5_M367.txt`: **M=367, 0 conflicts** (`pod2_exact.verify_discrete` pair
method -> `ok true`; min cyclic coordinate separation 2). This is not a new record.

Soft (conflict-allowing) best at fixed size M=368: **energy E=6 conflicting
pairs** (368 distinct points), reached in two independent simulated-annealing
runs (5,000,000 and 8,000,000 moves). The E=6 sets are saved only as numerical
search diagnostics (`out_test_M368_best.txt`, `out_test2_M368_best.txt`) and are
explicitly **not** witnesses/certificates.

Exact local-search obstruction from the seed: no augmenting reinsertion with
k=1, 2 or 3 removed vertices exists (exact enumeration; see below).

## Method

- Working graph: vertices Z7^5 (N=16807), conflict iff difference in
  `{-1,0,1}^5 \ {0}` (242 neighbors per vertex), i.e. all coordinate cyclic
  distances <=1. 0-conflict independent set of size M gives exact witness.
- `sa_d5.c`: C simulated annealing on fixed-size selections of M=368 vertices.
  Maintains selected list and exact incremental per-vertex conflict counts
  `nconf[v]`; swap move v->u for u unselected has exact energy change
  `delta = nconf[u] - nconf[v] - adj(u,v)`, accepted by Metropolis at
  temperature T. O(M) arrays updated by two 242-neighbor loops per accepted
  swap. Proposals are conflict-focused (with prob 0.85 pick a selected vertex
  with nconf>0) and pick u among K sampled unselected vertices minimizing
  delta. Energy is exact integer number of conflicting pairs; no floats in the
  energy. (Floats only in exp(-delta/T) acceptance.)
- Initialization: from the 367 seed, fill to 368 with random unselected vertex
  (run 1), then reheat from the best E=6 set (run 2). Seven E=1 starting states
  (seed + each of the 7 unselected vertices with seed-nconf=1) were also
  materialized as `e1_seed_c0..6.txt` for the next SA phase, but the Round-2
  hard stop arrived before launching those chains.
- Exact LNS/ejection check from the seed: for R subset S0 (removed selected
  vertices), allowed unselected vertices are those whose selected-neighbor set
  B(u) is contained in R; an augmentation to 368 needs an independent set A of
  size |R|+1 among allowed vertices. Enumerated all candidate R exhaustively
  for k=1 (7 nconf-1 vertices -> no pair), k=2 (227 nconf-2 pairs; max allowed
  candidates 2 <3), k=3 (83663 candidate R: all nconf-3 blocking triples,
  nconf-2 pair + any extra selected vertex, unions of three nconf-1 blockers;
  24 R had >=4 allowed candidates, max 5; no independent 4-set). Hence no
  k<=3 improving move from the seed.

## Commands (environment lock)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
clang -O3 -o sa_d5 sa_d5.c
# run 1: from M=367 seed, 2 cycles, T 1.5 -> 0.15, K=1, 5M moves
./sa_d5 368 5000000 2 1.5 0.15 101 ../../../../../seeds/d5_M367.txt 1 out_test log_test.txt
# run 2: from best E=6 set, 2 cycles, T 1.0 -> 0.08, K=4, 8M moves
./sa_d5 368 8000000 2 1.0 0.08 202 out_test_M368_best.txt 4 out_test2 log_test2.txt
rm -f sa_d5   # compiled Mach-O binary deleted per hygiene; source sa_d5.c kept
```

Exact checks were done with pod2_exact.py (`load_points_txt`, `verify_discrete`)
and an exact integer conflict-pair counter for the saved E=6 sets; results in
`round2_summary.json`.

## Captured outputs

- `log_test.txt`: run 1 from seed; bestE=6; first cycle bestE=6, final cycle
  current E=109 at 5M moves. `log_test2.txt`: run 2 from E=6 best; bestE=6;
  final cycle E=75 at 8M moves (heating/cooling cycles temporarily raise E, as
  expected for Metropolis SA).
- `round2_summary.json`: seed M=367 exact ok; both saved M=368 sets have
  unique=368, conflict_energy_E=6; zero_conflict_M368_found=false;
  best_zero_conflict_size=367; exact LNS k1/k2/k3 augmenting=false.
- No `checks/verify_lower_and_quantum.py --witness` run is applicable because
  no new zero-conflict M>=368 witness exists.

## Status / blockers

Status `numerical` (negative search + exact local obstruction). No proof that
M=368 is impossible; SA tuned/restarted only at seed basin plus E=1 extensions
not yet annealed due to hard stop. No new record; no fabricated witness.
