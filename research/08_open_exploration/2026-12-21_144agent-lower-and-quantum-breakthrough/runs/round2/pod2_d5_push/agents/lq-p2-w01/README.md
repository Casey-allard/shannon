# lq-p2-w01 — Round 2: exhaustive k=2 linear-quotient coset search, part A (d=5)

**Tree** tree-cf3b9aaf4be9b9c1 · **Pod** pod2_d5_push · **Shared task** task-30 · **Agent** lq-p2-w01

## Outcome

- **No M>=368 witness was found. No M=392 (8 cosets, |I|=8) exists via the greedy/multi-order search.**
- Exhaustive over **all 117,649** RREF pivot-pair-(0,1) 2-dim F7-subspaces H <= F7^5:
  - **84,168** planes are feasible (H cap B = {0}, B={-1,0,1}^5), i.e. they define a valid
    quotient graph Cay(F7^3, F) with F = pi(B) minus {0}; **33,481** planes fail feasibility
    (some nonzero box vector lies in H).
  - |F| over feasible planes ranges **122..228** (out of 342 nonzero group elements);
    histogram in `stage1/stage1_summary.json`.
- **Exhaustive multi-order greedy MIS** on all 84,168 Cayley graphs (8 vertex orders:
  natural, reverse + 6 seeded random permutations): max independent set found = **7**
  (112 planes reach 7; histogram |I| = 3:1680, 4:7912, 5:19976, 6:54488, 7:112).
  **No plane reached |I|=8.** All 112 greedy-7 planes were further probed with **300 extra
  random greedy orders each**: best still 7 on 57 planes (6 on 48, 5 on 7); no 8-set found.
  - |I|=7 gives M = 49*7 = **343** (a valid zero-conflict set, NOT record-beating;
    343^(1/5)=3.21410 < 3.2588407547461085; threshold M>=368).
- **Exact MILP check (HiGHS via scipy.optimize.milp) on one greedy-7 plane (code 3165,
  |F|=182, 31,213 edge constraints)** hit the 60 s time limit at objective 1 (no progress):
  **inconclusive**; no exact alpha proof was obtained for any plane. `alpha(H)>=8` hidden
  behind greedy-7 is therefore not excluded by an exact certificate; only that no
  greedy/multi-order/local search found one.
- **No candidate with M>=368 exists to submit.**

## Exact verified intermediate witness (non-record): M=343

- File: `witness_d5_M343_k2coset.json` (kind `discrete_z7`, d=5, 343 explicit points in [0,6]^5,
  union of 7 cosets of the 2-dim plane H with RREF rows (1,0,2,1,0),(0,1,1,4,1);
  independent coset set {0,60,113,173,226,286,339} in F7^3).
- sha256: `7122f573a138200ea5a8b4ad57321445d17ddd9ae2217fcac3431b5dc2509424`
- `tools/pod2_exact.py verify_discrete`: **ok=True, n=343, d=5, methods_passed=['kdtree','pair','bitset']**,
  `verify_witness_file`: ok True; `check_bound(343,5)`: root_float 3.214095849716039,
  beats_certified_baseline False, meets_threshold False (threshold 368).
- Campaign-root `checks/verify_lower_and_quantum.py --witness ...`: **ok true, status verified,
  rejected 0, failed 0**; full log `verify_M343_shared.log`.
- Includes 0, so it is a valid independent set containing the origin. Zero conflicts verified
  by two independent methods plus kdtree.

## Method / formula

H = span over F7 of r1=(1,0,a2,a3,a4), r2=(0,1,b2,b3,b4), a,b in F7^3 (pivot pair (0,1)).
Parity check: pi(x) = (x2 - a2 x0 - b2 x1, x3 - a3 x0 - b3 x1, x4 - a4 x0 - b4 x1) mod 7,
kernel H. B = {-1,0,1}^5 (243 vectors). A union C of H-cosets over I subset F7^3 is zero-conflict
in Z_7^5 iff (i) H cap B = {0} and (ii) I is independent in Cay(F7^3, F), F = pi(B) minus {0}.
M = 49*|I|; |I|=8 gives M=392. vartheta caps total M<=floor(vartheta^5)=401 -> |I|<=8.
All arithmetic integer/numpy int16; no floats in witness construction; exact check via pod2_exact.

## Commands (env: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error)

```
python3 stage1_stats.py                    # exhaustive |F| stats, feasibility; ~8 s
python3 greedy_all.py                       # exhaustive 8-order greedy MIS; 163.7 s
python3 finalize_r2.py                      # emit + verify M=343 witness, summary
python3 ../../../../../checks/verify_lower_and_quantum.py --witness witness_d5_M343_k2coset.json
```

Other scripts: `k2lib.py` (plane enumeration, pi(B), F packing, ADD table, batched greedy).

## Files

`stage1_stats.py`, `k2lib.py`, `greedy_all.py`, `finalize_r2.py`, `submission.json`, `README.md`,
`final_summary_r2.json`, `witness_d5_M343_k2coset.json`, `verify_M343_shared.log`,
`stage1/` (`feasible.npy`, `fsize.npy`, `zero_hit.npy`, `small_F.json`, `stage1_summary.json`, `stage1.log`),
`stage2/` (`greedy_maxcnt.npy`, `greedy_best_order.npy`, `feasible_idx.npy`,
`greedy_candidates.json`, `greedy_summary.json`, `greedy_all.log`).

## Honest blockers / notes

- Full alpha exactness for the 112 greedy-7 planes (or all 84,168 graphs) was NOT proved; a
  potential hidden alpha>=8 cannot be excluded by this run (MILP attempt time-limited at 60 s
  on one plane, objective 1). The 112 greedy-7 planes + codes are saved in
  `stage2/greedy_candidates.json` for exact follow-up (e.g. bitset branch-and-bound / ILP).
- `scan_bragg_wide.py` (Round-1 leftover) not run; Round-1 artifacts untouched.
- Witness M=343 is below the certified-baseline threshold 368 and is NOT a record.
- Closed-bucket check: constructive lower-bound witness search only; no closed upper-bound bucket invoked.
