#!/usr/bin/env python3
"""Round-2 (a): attempts to strengthen alpha(C7^5) <= 401.

Part 1: integrality of the distance distribution (Delsarte LP + N_t in Z>=0).
Variables N_t = total number of ordered pairs (x,y) in I^2 whose difference
x-y has signed-permutation type t.  Valid linear constraints:
  N_t >= 0 integer, N_t = 0 for edge types, N_zero = M,
  sum_t N_t = M^2,
  N_t <= M * |O_t|          (each n_x <= M),
  for every character type s:
     sum_t (N_t / |O_t|) T[s,t] >= 0   (sum of |hat 1_I(chi)|^2 over orbit s).
For fixed M this is a MILP feasibility problem.  Solved numerically with
SciPy/HiGHS (float64 coefficients from exact algebraic T).  Results are
labelled numerical unless independently rationalized.

Part 2: exact small rational/LP results recorded by the script.
"""
from __future__ import annotations
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

R1 = Path(__file__).resolve().parents[4] / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w08"
sys.path.insert(0, str(R1))
import importlib.util
spec = importlib.util.spec_from_file_location("r1dlp", str(R1 / "delsarte_lp.py"))
r1dlp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r1dlp)
import z7exact as Z
HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def build_instance(d=5):
    types, tidx, T = r1dlp.build_T(d)
    nt = len(types)
    sizes = [r1dlp.orbit_size(t) for t in types]
    zero_idx = tidx[(d, 0, 0, 0)]
    edge_ids = [i for i, t in enumerate(types) if t[2] == 0 and t[3] == 0 and t[1] >= 1]
    Tf = r1dlp.T_float(types, T)
    # A_fourier[s,t] = Tf[s,t]/sizes[t] ; constraint sum_t A_fourier[s,t] N_t >= 0
    Af = np.zeros((nt, nt))
    for s in range(nt):
        for t in range(nt):
            Af[s, t] = Tf[s, t] / sizes[t]
    return types, sizes, zero_idx, edge_ids, Af


def feasibility(M, types, sizes, zero_idx, edge_ids, Af, time_limit=120.0):
    nt = len(types)
    free = [i for i in range(nt) if i != zero_idx and i not in set(edge_ids)]
    nf = len(free)
    fpos = {t: k for k, t in enumerate(free)}
    # constraints: -Af[:,free] N <= 0 ... [s]
    Arows = []
    lb = []
    ub = []
    # fourier: sum_t (-Af[s,t]) N_t <= 0 for free t (zero/edges fixed: N_zero=M, N_edge=0)
    A1 = -Af[:, free].copy()
    Arows.append(A1)
    lb1 = np.full(nt, -np.inf)
    ub1 = Af[:, zero_idx].copy() * float(M)  # move fixed N_zero=M term to RHS
    # sum free N = M^2 - M (zero contributes M)
    A2 = np.ones((1, nf))
    Arows.append(A2)
    lb2 = np.array([float(M * M - M)])
    ub2 = np.array([float(M * M - M)])
    A = np.vstack(Arows)
    lbv = np.concatenate([lb1, lb2])
    ubv = np.concatenate([ub1, ub2])
    # bounds 0 <= N_t <= M*|O_t|
    ubounds = np.array([float(M * sizes[t]) for t in free], dtype=float)
    lbb = np.zeros(nf); ubb = ubounds
    integrality = np.ones(nf)
    # objective zero
    c = np.zeros(nf)
    res = milp(c, constraints=LinearConstraint(A, lbv, ubv),
               integrality=integrality, bounds=Bounds(lbb, ubb),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0,
                        "presolve": True})
    return res, free


def main():
    OUT.mkdir(exist_ok=True)
    types, sizes, zero_idx, edge_ids, Af = build_instance(5)
    out = {"d": 5, "n_types": len(types), "theta_floor": Z.theta_power_bound(5)["floor"],
           "tested_M": {}}
    for M in [401, 400, 368, 367]:
        res, free = feasibility(M, types, sizes, zero_idx, edge_ids, Af, time_limit=40.0)
        rec = {"status": int(res.status), "message": str(res.message),
               "success": bool(res.success), "feasible": bool(res.status == 0)}
        if res.status == 0 and res.x is not None:
            # verify float residual of the integer solution
            Nvec = np.zeros(len(types))
            Nvec[zero_idx] = M
            for k, t in enumerate(free):
                Nvec[t] = round(res.x[k])
            resid = Af @ Nvec
            rec["min_fourier_weighted"] = float(resid.min())
            rec["max_integrality_residual"] = float(np.max(np.abs(res.x - np.round(res.x))))
        out["tested_M"][str(M)] = rec
        print("M=", M, rec)
        if not rec["feasible"] and res.status not in (2,):
            # status 2 = infeasible; status 0 feasible; 1 = time limit/opt
            pass
    (OUT / "alpha5_integer_distance_distribution_MILP.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
