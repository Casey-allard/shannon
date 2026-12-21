#!/usr/bin/env python3
"""(a) Round-2: integer + antipodal-parity distance-distribution MILP for d=5.

Because x != -x in Z7^5 for x != 0 (7 odd) and n_x = n_{-x}, every
orbit-summed distance count N_t (t != zero) satisfies N_t = 2 K_t (even).
Here we test MILP feasibility with N_t=2K_t integers.

Run: pinned python -B -W error alpha5_parity_milp.py [M ...]
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import importlib.util
spec = importlib.util.spec_from_file_location('a', str(Path(__file__).resolve().parent/'alpha5_strengthen.py'))
a = importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
HERE = Path(__file__).resolve().parent
OUT = HERE/'outputs'


def feasibility_even(M, types, sizes, zero_idx, edge_ids, Af, time_limit=120.0):
    nt = len(types)
    free = [i for i in range(nt) if i != zero_idx and i not in set(edge_ids)]
    nf = len(free)
    # variables K_t >=0 integer, N_t = 2 K_t for free; zero fixed M; edges 0
    # Fourier: sum_{free} Af[s,t]*2 K_t + Af[s,zero]*M >= 0
    A1 = -2.0 * Af[:, free]
    b1 = Af[:, zero_idx] * float(M)
    A2 = 2.0 * np.ones((1, nf))
    b2 = np.array([float(M * M - M)])
    A = np.vstack([A1, A2])
    lb = np.concatenate([np.full(nt, -np.inf), b2])
    ub = np.concatenate([b1, b2])
    # N_t <= M*|O_t| -> K_t <= floor(M*|O_t|/2)
    ubv = np.array([float((M * sizes[t]) // 2) for t in free], dtype=float)
    res = milp(np.zeros(nf), constraints=LinearConstraint(A, lb, ub),
               integrality=np.ones(nf), bounds=Bounds(np.zeros(nf), ubv),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0, "presolve": True})
    return res, free


def main():
    OUT.mkdir(exist_ok=True)
    types, sizes, zero_idx, edge_ids, Af = a.build_instance(5)
    Ms = [int(x) for x in sys.argv[1:]] or [401, 400, 399, 398, 397, 396, 395, 394, 393, 392, 391, 390, 389, 388, 387, 386, 385, 380, 375, 370, 368, 367]
    out = {}
    for M in Ms:
        t0 = time.time()
        res, free = feasibility_even(M, types, sizes, zero_idx, edge_ids, Af, time_limit=120.0)
        rec = {"status": int(res.status), "message": str(res.message),
               "feasible": bool(res.status == 0), "seconds": time.time() - t0}
        if res.status == 0 and res.x is not None:
            Nv = np.zeros(len(types), dtype=np.int64)
            Nv[zero_idx] = M
            for k, t in enumerate(free):
                Nv[t] = 2 * int(round(res.x[k]))
            out.setdefault("witness_Nvec", {})[str(M)] = [int(x) for x in Nv]
            r = Af @ Nv.astype(float)
            rec["min_fourier"] = float(r.min())
            rec["sum"] = int(Nv.sum())
            rec["all_even_nonzero"] = all(Nv[i] % 2 == 0 for i in range(len(types)) if i != zero_idx)
        out[str(M)] = rec
        print("M=", M, rec, flush=True)
        (OUT/'alpha5_parity_MILP.json').write_text(json.dumps(out, indent=1))
        if rec["feasible"]:
            # keep going downward a little; record all feasible
            pass


if __name__ == "__main__":
    main()
