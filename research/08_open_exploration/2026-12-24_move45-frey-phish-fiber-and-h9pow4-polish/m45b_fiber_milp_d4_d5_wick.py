#!/usr/bin/env python3
r"""Move 45B (M45-B, wick 4c — STRICTLY ZERO-MATMUL):
  Higher-Power Integer Projected Fiber-Multiplicity LP & MILP Ceilings (HiGHS):
    S_k(x) := |{a in Z_q^k : (a, x) in I_d}| in {0, ..., alpha(C_q^k)}
    with exact clique-sum constraints sum_{x in C} S_k(x) <= alpha(C_q^k) for every max clique C.
  Tests:
    - Controls: C_5^4 S_1, C_5^4 S_2
    - Regression: C_7^2 S_1 (10.5->10), C_7^3 S_1 (36.75->35)
    - New targets: C_7^4 S_1 (343v vs vt^4=121.1522), C_7^4 S_2 (49v vs 121.1522),
                   C_7^5 S_2 (343v vs vt^5=401.9430)!
"""
from __future__ import annotations

import ast
import json
import math
import os
import time
from itertools import product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = [n.lineno for n in ast.walk(t) if isinstance(n, ast.MatMult) or (isinstance(n, ast.Name) and n.id in BANNED_IDS) or (isinstance(n, ast.Attribute) and n.attr in BANNED_IDS)]
    assert not vs, f"AST violation: {vs}"


ALPHA_MAP = {(5, 1): 2, (5, 2): 5, (7, 1): 3, (7, 2): 10}


def solve_fiber_lp_milp(q: int, d: int, k: int, time_limit: float = 120.0) -> dict:
    ts = time.perf_counter()
    alpha_k = ALPHA_MAP[(q, k)]
    ds = d - k
    vt = q / (1.0 + 1.0 / math.cos(math.pi / q))
    vt_d = vt ** d
    pts = list(product(range(q), repeat=ds))
    N = len(pts)

    rr, cc, vv, ub = [], [], [], []
    cliques = []
    rc = 0
    for shift in pts:
        clq = []
        for bits in product((0, 1), repeat=ds):
            v = tuple((shift[j] + bits[j]) % q for j in range(ds))
            idx = 0
            for x in v: idx = idx * q + x
            rr.append(rc); cc.append(idx); vv.append(1.0)
            clq.append(idx)
        cliques.append(clq)
        ub.append(float(alpha_k))
        rc += 1
    A = csc_matrix((vv, (rr, cc)), shape=(rc, N))
    c = -np.ones(N, dtype=np.float64)

    lp_res = linprog(c, A_ub=A, b_ub=np.array(ub), bounds=(0.0, float(alpha_k)), method="highs")
    lp_val = -float(lp_res.fun) if lp_res.success else None

    milp_res = milp(
        c, integrality=np.ones(N), bounds=Bounds(0.0, float(alpha_k)),
        constraints=LinearConstraint(A, -np.inf, np.array(ub)),
        options={"time_limit": time_limit, "presolve": True},
    )
    inc_val = -float(milp_res.fun) if milp_res.x is not None else None
    max_clq_viol = None
    max_val_ok = None
    if milp_res.x is not None:
        xi = np.rint(milp_res.x).astype(int)
        max_val_ok = bool(np.all((xi >= 0) & (xi <= alpha_k)))
        max_clq_viol = int(max(sum(int(xi[i]) for i in clq) - alpha_k for clq in cliques))
        assert max_val_ok and max_clq_viol <= 0, f"Invalid incumbent: ok={max_val_ok}, viol={max_clq_viol}"
        inc_val = int(xi.sum())
    # Best dual bound (HiGHS reports mip_dual_bound in negative space when minimizing -sum)
    dual_ub = -float(milp_res.mip_dual_bound) if getattr(milp_res, "mip_dual_bound", None) is not None and math.isfinite(float(milp_res.mip_dual_bound)) else None
    mip_gap = float(milp_res.mip_gap) if getattr(milp_res, "mip_gap", None) is not None and math.isfinite(float(milp_res.mip_gap)) else None
    rec = {
        "q": q, "d": d, "k": k, "alpha_k": alpha_k, "n_vars": N, "n_cliques": rc,
        "vt_d": vt_d, "lp_val": lp_val,
        "milp_status": int(milp_res.status), "milp_msg": str(milp_res.message),
        "optimal": bool(milp_res.success and milp_res.status == 0),
        "incumbent_lb": inc_val, "dual_ub": dual_ub, "mip_gap": mip_gap,
        "beats_vt_d": bool(dual_ub is not None and dual_ub < vt_d - 1e-9),
        "max_clq_viol": max_clq_viol,
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }
    print(f"  [C_{q}^{d} S_{k}] vars={N:3d} vt^d={vt_d:.4f} LP={lp_val:.4f} "
          f"MILP=[{inc_val}, {f'{dual_ub:.4f}' if dual_ub is not None else 'None'}] "
          f"opt={rec['optimal']} beats_vt={rec['beats_vt_d']} ({rec['elapsed_s']}s)", flush=True)
    return rec


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    cases = [
        (5, 4, 1, 60.0),
        (5, 4, 2, 60.0),
        (7, 2, 1, 60.0),
        (7, 3, 1, 60.0),
        (7, 4, 1, 120.0),
        (7, 4, 2, 120.0),
        (7, 5, 2, 120.0),
    ]
    out = {"cases": {}}
    for q, d, k, tl in cases:
        out["cases"][f"C{q}_{d}_S{k}"] = solve_fiber_lp_milp(q, d, k, tl)
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    (HERE / "m45b_fiber_milp_d4_d5_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 45B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
