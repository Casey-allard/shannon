# c7-e-w2 — Phase 43: P5 solver-option sweep — highspy available, all completed probes hit time limits, no vertex

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-197`) |
| Target | P5 solver options sweep (highspy/IPM/DS/presolve/threads/tolerances/time_limit; sparse/structured objectives); evaluate any vertices R2/Rphi (Phase42 w1 convention); seek below `.392719957`/`.584176014` or ≤0 |
| Status | **no vertex obtained** — `highspy` import **available v1.16.1**; scipy HiGHS option probes: Gaussian (`highs-ipm` presolve True, `highs-ds` presolve True, `highs` presolve False) and sparse100 (`highs-ipm` presolve True) all reached **Time limit reached (status 1)** at `time_limit=25` with **no solution/support**; no R2/Rphi evaluated |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/00_solver_probe.py`, `outputs/01_p5_solver_sweep.json` |

---

## 0. Setup / highspy availability

- P5 setup from Phase42 verified: `A=R^{⊗5}` shape **3125×16807**, nnz **759,375**, `b=θ^-5 1` (`R=W7[:5,:]` rank5); known line crystal residual ~2.6e−18.
- **`import highspy` succeeds; version 1.16.1.** Direct highspy API warm-start/crossover was not completed before this delivery; probes below used `scipy.optimize.linprog(method=...)` with HiGHS options.

## 1. Completed solver probes (all time-limit, no incumbent)

| objective | method | options | status | wall time | solution/support |
| :--- | :--- | :--- | :--- | ---: | :--- |
| Gaussian len16807 seed4343 | `highs-ipm` | time_limit25, presolve True | 1 Time limit reached | ~78.45 s* | none |
| Gaussian len16807 seed4343 | `highs-ds` | time_limit25, presolve True | 1 Time limit reached | ~27.97 s | none |
| Gaussian len16807 seed4343 | `highs` | time_limit25, presolve False | 1 Time limit reached | ~31.08 s | none |
| sparse100 len16807 seed4343 | `highs-ipm` | time_limit25, presolve True | 1 Time limit reached | ~25.27 s | none |

`*` IPM reported primal time ~78.4 s despite `time_limit=25` (presolve/overhead); no feasible solution returned. Two further sparse100 probes (`highs-ds` presolve True, `highs` presolve False) were still running and the probe process was terminated at delivery deadline; not counted as completed.

- **0 vertices, 0 supports, 0 n5 R2/Rphi evaluations** in this sweep.
- No R2/Rphi≤0 or below target `.392719957`/`.584176014` claim; no approximate vertex; no exact certificate; no unconditional Theta claim; EOH out of scope; corridor unchanged.

## 2. Coverage limits

- highspy availability checked only; direct highspy warm-start from known crystal, simplex strategy/threads/tolerance tuning, and crossover completion not run.
- Only 4 completed scipy HiGHS probes (Gaussian/sparse100, IPM/DS/presolve-off) all time-limit no incumbent.
- Solver-time failure, not P5 infeasibility (known line crystal feasible). Recommend direct highspy `setSolution` warm-start + `simplex_strategy`/presolve tuning or longer time limits.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/00_solver_probe.py
```

| file | content |
| :--- | :--- |
| `scripts/00_solver_probe.py` → `outputs/01_p5_solver_sweep.json` | highspy import check; scipy HiGHS option probes Gaussian/sparse100 × IPM/DS/presolve; status/timing; no vertex |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff summary

- highspy 1.16.1 available; four completed option probes all `Time limit reached` status1; no vertex/support/R2/Rphi.
- No counterexample or below-target claim; solver-time limitation only; no exact certificate; no unconditional Theta claim; EOH out of scope; corridor unchanged.
