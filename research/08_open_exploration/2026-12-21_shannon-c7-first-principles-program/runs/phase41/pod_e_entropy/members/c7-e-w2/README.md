# c7-e-w2 — Phase 41: verified sparse P6 LP setup; random HiGHS vertex timed out — no vertex/R2/Rphi

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-191`) |
| Target | verified P6 LP setup; sample random-objective HiGHS vertices; evaluate R2/Rphi; seek below n6 minima or counterexample |
| Status | **LP setup verified; no vertex obtained** — built reduced sparse `A=R^{⊗6}` (`R=W7[:5,:]`, rank5), shape **15625×117649**, nnz **11,390,625**, RHS `θ^-6 1`; known n6 crystals K* and lead have `‖Ap−b‖∞=7.59e−19`, sum1.0. Random-objective HiGHS probe **timed out at 240s (exit124)** with no vertex, no support, no R2/Rphi. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_p6_lp_probe.py`, `outputs/01_p6_lp_probe.json` |

---

## 0. Verified P6 LP setup (matches w5 reduced form)

1D W7 has support `{0,±1}` with weights `1,u,u`; `W1=λ1`, `λ=1+2u=7/θ`.
Take `R=W7[:5,:]` (5×7); `rank(R)=5`. Then `A=R^{⊗6}` is
**15625×117649**, sparse with **11,390,625 nonzeros** (~136.75 MB CSR).
Constraints `A p = b`, `b=θ^{-6}·1_{15625}`, `p≥0`; sum=1 implied
(`1` in rowspace of R, RHS consistency).

Verified known feasible n6 crystals:
- K* rows `(4,2,1,4,3,0),(4,3,1,1,0,2)`: H=K⊥ size2401 uniform p;
  `max|Ap−b|=7.59e−19`, `sum p=1.0`.
- lead K rows `(1,1,2,4,6,4),(5,3,2,1,5,6)`: H size2401 uniform p;
  `max|Ap−b|=7.59e−19`, `sum p=1.0`.
So A/b/orientation confirmed; no guessing of matrix orientation.

## 1. HiGHS random-objective probe — timeout

- Objective: Gaussian `c~N(0,I)` length117649, seed4141.
- LP: minimize `c·p` s.t. `A p=b`, `p≥0`, `method='highs'`.
- **Result: no solution returned within 240s; process killed by timeout
  (exit124).** No vertex, no support size, no R2/Rphi evaluated.
- Observed: process CPU-active (~81% CPU, RSS~84MB Python + sparse A
  ~137MB) for full 240s; HiGHS did not produce a basic feasible vertex in
  this window. This is a **solver-time failure**, not an infeasibility or
  matrix-setup failure; feasibility is certified by known crystals above.
- No R2/Rphi≤0 or below-n6 claim; no vertex sampled; no support data.

## 2. Coverage / limits / handoff

- Completed: exact sparse P6 LP construction and rank/feasibility checks.
- Not completed: HiGHS random-objective vertex sampling (0 vertices due
  240s timeout), R2/Rphi evaluation of vertices, multiple seeds/structured
  objectives, coverage/timing table.
- Next steps for lead/w1: warm-start from known feasible crystal,
  presolve/dual-simplex/IPM options, row reduction further, or use
  structured objectives; verify vertex support after solve. No approximate
  candidate; no exact certificate; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_p6_lp_probe.py
```

| file | content |
| :--- | :--- |
| `scripts/01_p6_lp_probe.py` → `outputs/01_p6_lp_probe.json` | R/A sparse construction, rank and K*/lead feasibility residual, one Gaussian HiGHS probe (timed out 240s) |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff summary

- Sparse reduced P6 LP verified: `A=R^{⊗6}` 15625×117649 nnz11,390,625,
  `R=W7[:5,:]` rank5, RHS θ^-6 1; K*/lead residual `7.59e−19`.
- HiGHS Gaussian-objective probe timed out at 240s (exit124); **0 vertices,
  0 supports, no R2/Rphi values**. No counterexample/claim; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
