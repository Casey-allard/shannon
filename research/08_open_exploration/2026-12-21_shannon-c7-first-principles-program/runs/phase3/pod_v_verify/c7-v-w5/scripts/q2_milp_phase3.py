#!/usr/bin/env python3
"""Phase-3 independent MILP attempt for alpha(Q_H^2).

Fix (0,0) by translation.  G_allowed on 1672 vertices; independent set in G
plus origin = independent set in Q^2.  alpha(Q^2)<=floor(theta(Q)^2)=27.
If MILP finds independent 26-set in G -> alpha(Q^2)=27 exactly.
Otherwise report best incumbent/gap.
"""
from __future__ import annotations
import json, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from q2_search_phase3 import get_S0, build_allowed


def main():
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    S0 = get_S0()
    allowed, C = build_allowed(S0)
    n = C.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    mask = C[iu, ju]
    I = iu[mask]; J = ju[mask]
    E = len(I)
    rows = np.concatenate([np.arange(E), np.arange(E)])
    cols = np.concatenate([I, J])
    data = np.ones(2 * E, dtype=np.float64)
    A = csr_matrix((data, (rows, cols)), shape=(E, n))
    print(f"MILP n={n} edges={E} rows={E} nnz={2*E} time_limit={tl}", flush=True)
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(E)),
               options={"time_limit": tl, "mip_rel_gap": 0.0, "presolve": True, "disp": True})
    dt = time.time() - t0
    print(f"status={res.status} message={res.message} fun={res.fun} time={dt}", flush=True)
    out = {"status": int(res.status), "message": str(res.message), "fun": None if res.fun is None else float(res.fun),
           "seconds": dt, "n": n, "edges": E}
    if res.x is not None:
        sol = [int(i) for i in np.flatnonzero(res.x > 0.5)]
        bad = [(allowed[a], allowed[b]) for a in range(len(sol)) for b in range(a + 1, len(sol)) if C[sol[a], sol[b]]]
        print(f"incumbent G size={len(sol)} total={1+len(sol)} badpairs={len(bad)}", flush=True)
        out.update({"incumbent_G_size": len(sol), "incumbent_total": 1 + len(sol), "badpairs": len(bad),
                    "witness_Q2": [[[0, 0], [0, 0]]] + [[list(allowed[i][0]), list(allowed[i][1])] for i in sol]})
    with open(os.path.join(W5, "outputs", "q2_milp_phase3.json"), "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main()
