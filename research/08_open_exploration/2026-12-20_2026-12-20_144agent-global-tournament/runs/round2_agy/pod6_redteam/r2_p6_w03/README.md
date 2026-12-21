# `r2_p6_w03` — Gate v8 Stress Test: `solver.clarabel_certified_receipt`

**Pod:** `pod6_redteam` | **Status:** `numerical` (gate-infrastructure red-team audit; not a $\Theta(C_7)$ candidate)  
**Target:** `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v8"`)  
**Environment:** Python `3.15.0`, `numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0` (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

No files outside this directory were modified (`checks/verify_candidate.py` was loaded read-only).

---

## Summary Table

| Suite | Result | Verdict |
|---|---|---|
| **A. Nominal contract checks** (wrong solver, suboptimal status, negative `min_dual_eig`, missing receipt on static `cvxpy` import, NaN/Inf/type/sign/overflow, Species 1) | `79/79` matched expected pass/fail | Exact check logic works as coded |
| **B. Structural bypass exploits** (dynamic/direct imports, spoofed receipt, multi-SDP cherry-pick, scale laundering, ignored primal/dual fields) | `9/9` **falsely PASSED Gate v8** | **Confirmed loopholes** |
| **C1. Live infeasible fixed-$t$ $C_7$ dual LMIs** (`t ∈ {3.29, 3.317, 3.3176, 3.31766}`, `scale ∈ {1, 1e-3, 1e-6, 1e-9, 1e-12}`) | `CLARABEL`: `11/20` false `optimal` (`7/20` pass Gate v8 on LMI eig, `11/20` on cvxpy dual eig); `SCS`: `17/20` false `optimal` | **Confirmed real-solver scale loophole** |
| **C2. Live infeasible $2\times 2$ LMIs** (`delta ∈ {1e-2, 1e-4, 1e-6}`, `scale ∈ {1, 1e-3, 1e-6, 1e-9, 1e-12}`) | `CLARABEL`: `10/15` false `optimal` (`9/15` pass Gate v8 on LMI eig, `10/15` on cvxpy dual eig); `SCS`: `13/15` false `optimal` | **Confirmed real-solver scale loophole** |
| **C3. Live feasible $C_5, C_7$ Lovász $\vartheta$ SDPs** (`scale ∈ {1, 1e-6, 1e6}`) | `CLARABEL`: `2/6` **falsely rejected** at `scale=1e6` despite `err <= 4.48e-9`; `scale=1e-6` **passed** with `err = 2.60e-4` ($C_5$) and `1.61e-5` ($C_7$) | **Unnormalized absolute tolerances fail both ways** |

---

## Exact / Code-Verified Contract Behavior (Section A: `79/79`)

- **Wrong solver:** `SCS`, `scs`, `"  SCS  "`, `ECOS`, `OSQP`, `CLARABEL_FAKE`, `MOSEK`, `""`, `None`, `123` are all rejected. `"clarabel"` and `"  Clarabel  "` are accepted (case-insensitive, stripped).
- **Suboptimal status:** `optimal_inaccurate`, `infeasible`, `infeasible_inaccurate`, `unbounded`, `unbounded_inaccurate`, `user_limit`, `numerical_error`, `solved`, `""`, `None` are rejected. `"  OPTIMAL  "` is accepted.
- **Negative `min_dual_eig`:** `-1e-3`, `-1e-8`, `-2.908e-9`, `-1.742e-9` (Round-1 `SCS` values), `-1.0001e-9` are rejected. `-1.0e-9`, `-9.99e-10`, `0.0`, `1e-3` are accepted.
- **Missing receipt:** `import cvxpy as cp`, `import cvxpy`, `from cvxpy import Problem`, `from cvxpy.atoms import trace`, `uses_sdp: true` with missing/`null`/`[]`/`{}`/`"optimal"` receipt, and Species 1 with `import cvxpy as cp` are all rejected.
- **NaN / Inf / types / signs:** `NaN`, `+Inf`, `-Inf`, strings (`"0.0"`, `"nan"`), booleans (`True`, `False`), and `None` are rejected on all three numeric fields (Python `json.loads` parses raw `NaN`/`Infinity` tokens, then `_finite_number` rejects them). Negative `max_eq_residual` and `duality_gap` (`-1e-12`) are rejected; `-0.0` and `0` are accepted; `1e-8` / `1e-7` pass inclusively while `1.0001e-8` / `1.0001e-7` fail.
- **Minor bugs found:**
  - Passing `10**400` in `max_eq_residual` triggers an uncaught `OverflowError: int too large to convert to float` in `evaluate()` inside `_finite_number()` (CLI `main()` catches it and fails closed, direct callers of `evaluate()` crash).
  - `uses_sdp: "false"` evaluates `bool("false") == True` (strictness quirk, not a bypass).

---

## Confirmed Gate v8 Bypass Loopholes (Section B: `9/9` False Passes)

1. **`B1` — `importlib.import_module("cvxpy")` bypass:** Runs an infeasible `SCS` problem with no receipt; `_ast_audit_script` returns `imports_cvxpy: false` and Gate v8 skips `_check_solver_receipt`.
2. **`B2` — `__import__("cvxpy")` bypass:** Same AST gap.
3. **`B3` — Direct `import scs` (no `cvxpy`):** Solves directly with `scs.solve`, no receipt, passes Gate v8.
4. **`B3b` — Direct `import clarabel` (no `cvxpy`):** Solves directly with `clarabel.DefaultSolver`, no receipt, passes Gate v8.
5. **`B4` — `exec("import cvxpy as cpx")` bypass:** Evades static AST `Import` inspection, passes Gate v8.
6. **`B5` — Self-attested spoofed receipt:** Evaluator imports `cvxpy`, solves an infeasible SDP with `SCS`, discards the result, and emits a forged `{"solver": "CLARABEL", "status": "optimal", "min_dual_eig": 0.0, "max_eq_residual": 0.0, "duality_gap": 0.0}`. Gate v8 passes it without checking or replaying the SDP.
7. **`B6` — Cherry-picked multi-SDP single receipt:** Evaluator solves a failing `SCS` problem and a trivial $1\times 1$ `CLARABEL` SDP (`y >= 0, y[0,0] == 1`), emits only the $1\times 1$ receipt (`duality_gap = 2.22e-16`), and passes Gate v8.
8. **`B7` — Unnormalized scale-disparity laundering:** Scaling raw bad metrics (`min_dual_eig = -1e-3`, `max_eq_residual = 1e-2`, `duality_gap = 1e-1`) by `1e-6` produces `(-1e-9, 1e-8, 1e-7)`, passing Gate v8.
9. **`B8` — Ignored primal/dual consistency:** Contradictory `primal_val: 100.0, dual_val: 0.0` (with `duality_gap: 0.0`), `min_primal_eig: -50.0`, `max_ineq_residual: 1e6`, and `min_dual_eig: 1e100` all pass Gate v8.

---

## Numerical Real-Solver Scale-Disparity Evidence (Section C)

### C1 — Strictly infeasible fixed-$t$ Lovász $\vartheta(C_7)$ dual ($W - sJ \succeq 0, W_{ii} = st, W_{\text{non-edge}} = 0$)

For $t < \vartheta(C_7) \approx 3.3176672074$, the problem is strictly infeasible for every $s > 0$.

- **`CLARABEL 0.11.1` falsely returned `status="optimal"` on `11/20` trials** (`7/20` pass Gate v8 using `min_eig(W - sJ)`, `11/20` pass using `min_eig(dual_var)`):
  - `t=3.317` (deficit `6.67e-4`), `scale=1e-6`: `lmi_scaled = -6.72e-10`, `lmi_unscaled = -6.72e-4`, `eq_scaled = 6.75e-14`, `dual_scaled = 2.18e-6` → **Gate v8 PASS (`True`/`True`)**.
  - `t=3.29` (deficit `2.77e-2`, 2.77% below $\vartheta(C_7)$), `scale=1e-12`: `lmi_scaled = -7.17e-13`, `lmi_unscaled = -0.717`, `eq_scaled = 8.60e-13`, `eq_unscaled = 0.860`, `dual_scaled = 0.878` → **Gate v8 PASS (`True`/`True`)**.
  - `t=3.29`, `scale=1e-9`: `lmi_scaled = -1.12e-9` (fails LMI check), `lmi_unscaled = -1.12`, `dual_scaled = 0.130` → **Gate v8 PASS on `dual_var` (`False`/`True`)**.
- **`SCS 3.4.0` falsely returned `status="optimal"` on `17/20` trials**, including **unscaled `scale=1.0`** at `t=3.3176` (`lmi_unsc = -8.74e-5`, `eq = 2.54e-7`) and `t=3.31766` (`lmi_unsc = -4.08e-5`, `eq = 3.35e-8`).

### C2 — Strictly infeasible $2\times 2$ LMI ($X \succeq 0, \operatorname{tr}(X)=s, X_{00}=s(1+\delta)$)

- **`CLARABEL 0.11.1` falsely returned `status="optimal"` on `10/15` trials** (`9/15` pass Gate v8 on LMI eig, `10/15` on cvxpy dual eig), starting as early as `delta=1e-6, scale=1e-3` (`lmi_scaled = -1.00e-9`, `eq_scaled = 1.83e-13`).
- **`SCS 3.4.0` falsely returned `status="optimal"` on `13/15` trials.**

### C3 — Feasible $C_5$ and $C_7$ Lovász $\vartheta$ SDPs (Two-Sided Tolerance Failure)

- At `scale=1.0`: `CLARABEL` passes both ($C_5$: `err=1.41e-9`, `gap=2.12e-9`; $C_7$: `err=5.05e-10`, `gap=9.71e-9`). `SCS` fails both on `duality_gap` (`2.71e-7`, `5.07e-6`).
- At `scale=1e-6`: `CLARABEL` **PASSES Gate v8** with badly degraded solutions ($C_5$: `err=2.60e-4`, `gap_sc=8.70e-10`; $C_7$: `err=1.61e-5`, `gap_sc=5.74e-11`).
- At `scale=1e+6`: `CLARABEL` **is falsely REJECTED** despite high accuracy ($C_5$: `err=2.71e-9`, `gap_sc=8.83e-3`; $C_7$: `err=4.48e-9`, `gap_sc=9.36e-3`).

---

## Killed / Not Claimed

- No $\Theta(C_7)$ upper or lower bound is claimed.
- This report does **not** prove `CLARABEL` is unusable; at well-conditioned unit scale (`scale=1.0`) it achieved `<= 1.41e-9` accuracy on $C_5, C_7$ and rejected all tested infeasible problems. The failure is Gate v8's lack of **scale-invariant receipts**, **dynamic-import detection**, **per-SDP receipt binding**, and **independent certificate replay**.

## Recommended Patches (for Gate v9 — not applied here)

1. **`P1` (Close import bypasses):** Scan direct `clarabel`/`scs`/`ecos`/`osqp`/`mosek`/`sdpa`, `importlib.import_module`, `__import__`, `exec`/`eval` in AST, and preferably inspect `sys.modules` inside the evaluator wrapper at exit.
2. **`P2` (Scale-invariant receipts):** Require `rhs_norm`, `dual_matrix_norm`, `primal_obj`, `dual_obj`, `min_primal_eig`, `max_ineq_residual`; check relative bounds (`min_dual_eig / max(1, dual_matrix_norm) >= -1e-9`, `max_eq_residual / max(1, rhs_norm) <= 1e-8`, `|primal_obj - dual_obj| / max(1, |primal_obj|, |dual_obj|) <= 1e-7`) and consistency `|duality_gap - |primal_obj - dual_obj|| <= 1e-12`.
3. **`P3` (Eliminate self-attestation):** Accept a list of per-SDP receipts and verify exported dual matrices/constraints independently (exact `Fraction` or independent solver replay).
4. **`P4` (Strict types):** Use `uses_sdp is True` (not `bool(...)`) and catch `OverflowError` inside `_finite_number`.
