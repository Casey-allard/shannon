# qd-p1-w19 — C7 cross-orthogonal subspace-dimension lemma

Round 1, Pod 1 quantum-upper / Gap Lemma sub-track, task-35, tree
`tree-a7e8c2de89848c9d`.

**Result: the sufficient subspace-dimension lemma `sum_i dim V_i <= 3d` for
d>=4 is REFUTED.**  Explicit real 14-line configuration in R^4 with 7 messages
and `sum_i dim V_i = 13 > 12 = 3d`; verified to ~1e-15.  Direct-sum with 1-D
blocks yields `f(d) >= 3d+1` for every d>=4.  Exact maximum `f(d)` and a
matching upper bound remain open (trivial bound `f(d) <= 7d`).

See `SUBSPACE_REPORT.md` for the full construction, graph structure
(`|V(H4)|=14`, `|E(H4)|=31`, omega=4, chi=4), exact data, and honest status.
Quick check:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/verify_construction.py
```

Files: `SUBSPACE_REPORT.md`, `submission.json`, `outputs/summary.json`,
`outputs/d4_sum13_real_construction.json`, `outputs/verify_output.json`,
`outputs/d4_sum13_F.npy`, `outputs/d4_sum13_meta.json`, `scripts/*.py`.

Caveat: vectors are high-precision reals, not an exact rational certificate.
No alpha*(C7^2)<=10 or strip-inequality claim is made.
