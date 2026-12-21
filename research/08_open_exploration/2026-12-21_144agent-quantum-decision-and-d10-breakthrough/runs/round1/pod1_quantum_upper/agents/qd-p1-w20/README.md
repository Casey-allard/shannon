# qd-p1-w20 — C7 projection-operator theorem (Pod 1 Gap track)

Deliverables for the distinct assignment: orthogonal projections
`P_0,...,P_6` on `C^d`, cyclic `P_b P_{b+1}=0`.

* **`PROJECTION_REPORT.md`** — full report and proofs.
* **`scripts/projection_theorem.py`** — deterministic exact-arithmetic audit
  (stdlib + numpy float cross-check; runtime ~0.2 s).
* **`outputs/projection_theorem.json`** — captured exact output.
* **`submission.json`** — machine-readable claim ledger.

## Result

1. **Rank bound `sum_b rank P_b <= 3d` is TRUE for all `d>=1`** (closes
   `d>=4`). Proof: projective packing number inertia bound
   `alpha_p(G) <= n0(W)+min(n+ ,n-)` (Wocjan–Elphick arXiv:1808.10820 Thm 2)
   with `W=adjacency(C7)`, exact charpoly
   `(x-2)(x^3+x^2-2x-1)^2` and exact inertia `(3,0,4)`, hence
   `alpha_p(C7) <= 3`. Equality `3d` attained for every `d` by direct sums of
   the classical independent set `P_0=P_2=P_4=1`.
2. **Operator bound `sum_b P_b <= 3I` is FALSE for `d>=4`.** Exact rational
   counterexample in `d=7`: `w=(4,15,-5,15,0,5,10)` (so `w^T U w=0`,
   `sum w=44`, `||w||^2=616`), `U` cyclic right shift,
   `P_b = U^b |w><w| U^{-b}/616`. All `P_b` are Hermitian idempotents (rank 1),
   `P_b P_{b+1}=0`, and on `e=(1,...,1)/sqrt(7)` the Rayleigh quotient of
   `sum_b P_b` is `44^2/616 = 22/7 > 3` (largest eigenvalue `22/7`). Trace is
   `7 <= 21`, so the rank bound is unharmed. A `d=3` algebraic version over
   `Q(zeta_7,sqrt(2cos(pi/7)))` has top eigenvalue `theta(C7)=3.317667...>3`.
3. **Uniform-H implications.** R2-B gives
   `Tr V_{P_a} <= (1/d) sum_i dim V_i`. For the 7-message one-projection-per-
   column subfamily, `sum_i dim V_i = sum_b rank P_b <= 3d` by (1), so the
   strip inequality holds for that uniform-H projection ansatz. The full
   multi-message `sum_i dim V_i<=3d` lemma, non-uniform `H`, and any reduction
   from general PSD strip effects to projections remain **open**; no
   `alpha*(C7^2)<=10` claim is made.

## Reproduce

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w20
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/projection_theorem.py
```

No git, no installs, no protected paths, no `__pycache__`/`.pyc`/binaries.
