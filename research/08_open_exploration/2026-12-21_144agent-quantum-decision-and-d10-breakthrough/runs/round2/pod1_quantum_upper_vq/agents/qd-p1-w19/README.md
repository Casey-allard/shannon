# qd-p1-w19 — Round 2: sharp C7 subspace-dimension constant

Task-41, Pod 1 quantum-upper Round 2, tree `tree-a7e8c2de89848c9d`.

**Result: `f(d) = floor(7d/2)` for every `d >= 1`, proved (exact upper bound
plus exact integer constructions).** In particular `f(4)=14` (not 13),
`f(5)=17`, `f(6)=21`, `f(7)=24`. The Round-1 lower bound was not sharp; the
earlier 3d+1 guess is refuted.

Highlights:
- New matching upper bound via the dual cycle inequality
  `sum_i dim(K_i∩K_{i+1}) <= (n-2) dim U` for subspaces with trivial total
  intersection, plus orthogonal-complement duality.
- Exact **integer** vectors over Q for d=1 (sum 3), d=2 (sum 7), d=3 (sum 10),
  d=4 (sum 14), and orthogonal direct sums verified exactly for d=1..12.
- Exact rational/integer lift of both the d=4 sum-13 pattern and the sharp
  sum-14 extremal pattern; the extremal d=4 arrangement has 14 line slots,
  7 messages, dims `(2,2,2,2,2,2,2)`, graph H14 with 32 edges, omega=chi=4.
- Full proof and caveats in `SUBSPACE_REPORT_R2.md`.

Quick exact verification:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/exact_verify_all.py
```

Files: `SUBSPACE_REPORT_R2.md`, `submission.json`, `outputs/summary.json`,
`outputs/exact_verify_all.json`, `outputs/exact_d4_sum14.json`,
`outputs/exact_d4_sum13.json`, `scripts/*.py`.
