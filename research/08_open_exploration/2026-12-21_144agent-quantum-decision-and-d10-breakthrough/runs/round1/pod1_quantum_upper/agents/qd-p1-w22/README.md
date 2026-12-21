# qd-p1-w22 — Operator-algebraic attack on the Gap strip inequality

**Pod 1, Gap Lemma strip sub-track** · tree `tree-a7e8c2de89848c9d` · shared `task-35`.

## Status

**General Gap strip inequality `Tr V_{P_a} <= 3` remains OPEN.** No proof, no exact counterexample, no rational/SOS dual certificate, no `alpha*(C7⊠2) <= 10` claim. This seat delivers rigorous reductions, a new C7-covariant normal form, sharpness for all `d`, and exact refutations of three natural stronger proof routes.

## Main results (see [`OPERATOR_PROOF.md`](OPERATOR_PROOF.md))

1. **Strip-local reduction (proved):** aggregate the two rows `a,a+1` into column effects `X_i^b = A_i^{(a,b)} + A_i^{(a+1,b)}`; then `X_i^b >= 0`, `sum_b X_i^b <= H`, `X_i^b X_j^{b'} = 0` for `i != j`, `|b-b'|_cyc <= 1`, and `Tr V_{P_a} = sum_{i,b} Tr X_i^b`.
2. **Range-projection trace reduction (proved):** with `Q_i^b` the projection onto `ran X_i^b`, `T <= Tr(H sum_{i,b} Q_i^b)`.
3. **C7-covariant symmetrization (new, proved):** every strip-local configuration can be column-averaged to a shift-covariant one on `C^d ⊗ C^7` with the same `T`, trace of `H`, and orthogonality constraints. Breaks the simultaneous-diagonalizability assumption of the prior commuting proof; does not close the inequality.
4. **Uniform-`H` sufficient subspace inequality (re-derived):** for `H=I_d/d`, `T <= (1/d) sum_i dim V_i`; hence `SD: sum_i dim V_i <= 3d` is sufficient. Remains OPEN in general.
5. **Sharpness for every `d` (new explicit construction):** three messages with ranges `U, U^perp` at columns `{0,3}`, `{1,2}`, `{4,6}` yield `Tr V_P = 3d = 3 Tr H` for all `d` with zero cross-message errors.
6. **Exact obstructions:**
   - `sum X <= 3H` is FALSE: the `d=3` C7 orthogonal-representation projection sum has top eigenvalue exactly `theta(C7)=7 cos(pi/7)/(1+cos(pi/7))=3.317667...>3`, trace `7<=9`.
   - `sum Q_i^b <= 3I` is FALSE: explicit `d=2` four-message projection family with `sum Q = 4 I_2`, while `sum dim V_i = 6 = 3d`.
   - Consequently `T <= Tr(H sum Q)` is too weak for general `H` (gives only `4` at normalized `H=I_2/2`).

## Files

- [`OPERATOR_PROOF.md`](OPERATOR_PROOF.md) — full proof notes, reductions, obstructions, proof-status ledger.
- [`scripts/obstructions_check.py`](scripts/obstructions_check.py) — deterministic light verification of the exact `d=2` projection-sum counterexample, the `theta(C7)` operator-strengthening counterexample, and the sharp all-`d` equality construction.
- [`outputs/obstructions_check.json`](outputs/obstructions_check.json) — captured output.
- [`scripts/probe_subspaces.py`](scripts/probe_subspaces.py) — tiny Riemannian Stiefel probe for the `SD` subspace inequality.
- [`outputs/probe_subspaces.json`](outputs/probe_subspaces.json) — captured probe: `d=3,m=4` 12 patterns, 0 feasible at the 1200-iter threshold; follow-up on trial 5 feasible with sum dims `7 <= 9`; `d=3,m=5` and `d=4,m=4` 0 trials before the light budget. Inconclusive non-finding only.
- `submission.json`.

## Reproduce

```
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w22
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/obstructions_check.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/probe_subspaces.py outputs/probe_subspaces.json
```

## Honest gaps

- `SD` (`sum_i dim V_i <= 3d`) and the general noncommuting strip inequality are unproved. The only sharp general-`H` reduction proved here (range-projection trace bound) is loose by the explicit `d=2` example.
- No Naimark/joint dilation reducing arbitrary `H` to uniform `H` was found (individual-POVM Naimark dilations need not preserve cross-message orthogonality).
- No SOS / matrix-valued Fejér–Hales / rational PSD dual certificate was constructed; the `theta(C7)` eigenvalue shows an operator inequality certificate `3H - S >= 0` is impossible, so any certificate must be trace-based and use the per-message budgets.
- Work confined to this agent directory; prior campaign read-only; no git; no packages; no GPU; no closed Bucket 1–37 mechanism revived.
