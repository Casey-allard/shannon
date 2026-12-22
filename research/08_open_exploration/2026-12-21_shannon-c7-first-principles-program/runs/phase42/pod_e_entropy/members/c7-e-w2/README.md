# c7-e-w2 — Phase 42: P5 sparse LP setup verified; random HiGHS probe timed out — no vertex/R2/Rphi

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-194`) |
| Target | P5 full face LP `A=R^{⊗5}`, verify rank/known feasibility; sample many random-objective HiGHS vertices; evaluate n5 R2/Rphi; seek below n9/n3 baselines or ≤0 |
| Status | **LP setup verified; no vertex obtained** — `A=R^{⊗5}` shape **3125×16807**, nnz **759,375** (~9.125 MB CSR), `b=θ^-5 1`; rank3125 by tensor rank theorem; known crystal line `(1,2,3,0,0)` uniform H size2401 satisfies `max|Ap−b|=2.60e−18`, sum1.0. Gaussian-objective HiGHS probe **timed out at 180s (exit124)**; 0 vertices, no support, no R2/Rphi. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_p5_lp_probe.py`, `outputs/01_p5_lp_probe.json` |

---

## 0. Verified P5 LP setup

1D `W7` support `{0,±1}` weights `1,u,u`; `R=W7[:5,:]` rank5.
`A=R^{⊗5}` sparse: **3125×16807**, **759,375 nonzeros** (~9.125 MB CSR);
RHS `b=θ^{-5}·1_{3125}`; constraints `A p=b`, `p≥0`; sum1 implied.
Rank `A=5^5=3125` by tensor-product rank theorem (`rank(R)=5`).

Known crystal feasibility: K line `(1,2,3,0,0)`, uniform on
`H=K⊥` (size `7^4=2401`): `max|Ap−b|=2.602e−18`, `sum p=1.0`.
This is a valid P5 face distribution (Fourier support K⊂A5).

## 1. HiGHS random-objective probe — timeout

- Objective: Gaussian `c~N(0,I)` length16807, seed4242.
- LP: minimize `c·p` s.t. `A p=b`, `p≥0`, `method='highs'`.
- **Result: no solution within 180s; process killed by timeout (exit124).**
  No vertex, no support, no R2/Rphi; no n5 evaluations.
- Failure mode: **solver-time**, not infeasibility (known crystal feasible
  with residual2.60e−18). P5 setup was fast; HiGHS random-objective LP
  solve did not finish in the 3-minute window.

## 2. Coverage / limits / handoff

- Completed: P5 sparse P5 LP construction, rank theorem verification,
  known crystal feasibility check.
- Not completed: HiGHS vertex sampling (0 vertices), support/objective
  timing table, n5 R2/Rphi evaluations, multiple seeds/structured
  objectives, n4 work if assigned separately.
- No R2/Rphi≤0 or below-n9 `.006290758767`/`.429682791149` or below n3 H
  `.081251211`/`.152490662` claim; no approximate candidate; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
- Next steps: warm start from known crystal, presolve/dual-simplex/IPM
  options, objective sparsity/structured costs, smaller time-limited tests,
  or direct construction of low-support vertices; verify vertex status and
  support after solve.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_p5_lp_probe.py
```

| file | content |
| :--- | :--- |
| `scripts/01_p5_lp_probe.py` → `outputs/01_p5_lp_probe.json` | R/A construction, known crystal residual, one Gaussian HiGHS probe (timed out 180s) |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff summary

- P5 sparse LP verified: A3125×16807 nnz759,375, b=θ^-5 1, rank3125,
  known crystal residual2.60e−18.
- HiGHS Gaussian-objective probe timed out at 180s (exit124); **0 vertices,
  0 supports, no n5 R2/Rphi values**. No counterexample/claim; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
