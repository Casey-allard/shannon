# qd-p1-w02 — S11 symmetry analysis of the m=11 degree-4 localizer/NPA model

**Pod 1, Round 1** · tree `tree-a7e8c2de89848c9d` · shared task `task-35`
**Status:** exact finite-group computation + written verdict; **no SDP bound claimed**.

Read first: [`S11_REPORT.md`](S11_REPORT.md), then
[`outputs/s11_analysis.json`](outputs/s11_analysis.json).

## One-line result

- **Message labels (the actual NPA model):** `S11` permuting the 11 messages is an
  **exact automorphism** of the m=11 feasibility set and degree-4 moment/localizer
  cone. True symmetry group `S11 × Aut(C7⊠C7)` has order `11!·392 = 15,647,385,600`;
  stabilizer of representative `(message 0, clique Q0)` is `H0 = S10 × D4(Q0)`,
  order `29,030,400`.
- **Fixed 11 vertex sites:** arbitrary `S11` is **not** a symmetry. True subgroup is
  `Aut_pattern = {σ : CONF(v_a,v_b)=CONF(v_{σ(a)},v_{σ(b)})}` (for distinct sites,
  Aut of the induced subgraph). Examples have orders **12, 4, 1**; only degenerate
  clique-supported multisets give full `S11`. Counterexample: C1 transposition `(0 1)`
  maps confusable pair `(1,10)` to non-confusable `(0,10)`.
- **Averaging:** when the feasible set is `G`-invariant, averaging is exact and
  preserves feasibility/infeasibility and invariant objectives (does not weaken the
  bound). For fixed-site models it leaves the feasible set; `S11`-averaged constraints
  are a weaker relaxation and cannot justify an `alpha*` exclusion claim.

## Exact dimensions (highlights)

| object | dimension |
|---|---:|
| raw cyclic moment orbits under `S11×Aut(C7⊠C7)`, k=1..4 | `1, 17, 371, 33,784` (total **34,173**) |
| free symmetric moment parameters after exact sum-rule ranks `(0,1,23,2340)` | **31,809** |
| `S11`-invariant dims of unreduced `V_k`, k=1..4 | `49, 2,205, 138,425, 12,914,293` |
| `S11×Aut` localizer word space `W` | `dim 540`; plain blocks 20 (see report) |
| H0 doubled K master blocks | `[42,20,12,6,24,12,24,12,48,24]` |
| K-lift invariant variables | `392 old + 20 X + 1,463 E + 3,082 T = 4,957` |
| graph | `|V|=49`, `|E|=196`, max clique 4, `α(C7⊠C7)=10`, `|Aut|=392`, 10 ordered-pair orbits |

## Files

- `S11_REPORT.md` — full verdict (a)/(b)/(c)/(d), counterexamples, reduced-SDP
  recommendation, limitations.
- `outputs/s11_analysis.json` — consolidated machine-readable analysis (verdict,
  matrices, dimensions, characters, orbits, files/SHA-256, raw outputs).
- `outputs/graph_group_analysis.json` — exact graph/Aut/site-config computations.
- `outputs/s11_moment_decomposition.json` — character tables, isotypic
  multiplicities, orbit counts, block sizes, K-lift accounting.
- `scripts/s11_group_analysis.py` — graph, Aut (exhaustive backtracking = 392),
  α=10 branch-and-bound, explicit 11-site configurations/pattern automorphisms.
- `scripts/s11_moment_decomposition.py` — S11 constraint bijections, Frobenius
  character table (orthogonality + hook lengths), V_k characters/decomposition,
  Burnside orbit counts, localizer blocks, 4,957 accounting.
- `scripts/assemble_s11_analysis.py` — builds `outputs/s11_analysis.json`.
- `logs/` — captured stdout of both computations.
- `submission.json` — seat summary for the pod lead.

## Run (pinned CPU interpreter, no installs, no git)

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w02
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s11_group_analysis.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s11_moment_decomposition.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/assemble_s11_analysis.py
```

Both deterministic scripts use CPU only (~2 s and ~16 s). No `__pycache__`/`.pyc`
are left (run with `-B` / `PYTHONDONTWRITEBYTECODE=1`).

## Honest limitations

- No SDP solved; no `alpha*(C7⊠C7)` bound claimed. `alpha*(C7⊠C7) in {10,11}`
  remains open.
- Sum-rule ranks `(0,1,23,2340)` and old degree-3 split `392` are inherited prior
  exact results (w01/w03); all new graph/group/orbit/character/block/zero counts are
  independently recomputed. The per-irrep decomposition after quotienting by the
  sum-rule submodule was not recomputed (invariant dimension 31,809 is exact via the
  invariant sum-rule ranks).
