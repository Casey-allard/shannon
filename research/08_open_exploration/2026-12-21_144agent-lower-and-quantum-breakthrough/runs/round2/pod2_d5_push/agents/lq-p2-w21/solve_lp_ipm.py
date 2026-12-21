#!/usr/bin/env python3
"""Solve the full maximal-clique LP relaxation with HiGHS interior point."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

import milp_clique_d5 as model

HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    rows, cols, data, ncl = model.build_cliques()
    build_sec = time.time() - t0
    A = coo_matrix((data, (rows, cols)), shape=(ncl, model.NV)).tocsc()
    t1 = time.time()
    res = linprog(c=-np.ones(model.NV), A_ub=A, b_ub=np.ones(ncl),
                  bounds=(0, 1), method="highs-ipm",
                  options={"time_limit": 90.0, "disp": False})
    out = {
        "method": "highs-ipm full clique LP (translation symmetric, no fixed origin)",
        "status": int(res.status), "message": str(res.message),
        "fun_minus_sum": None if res.fun is None else float(res.fun),
        "max_lp_sum": None if res.fun is None else float(-res.fun),
        "elapsed_sec": round(time.time() - t1, 3),
        "build_sec": round(build_sec, 3),
        "theoretical_uniform_dual_bound": 16807 / 32,
        "exact_rational_bound": "16807/32 = 525.21875",
    }
    (HERE / "lp_ipm_result.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
