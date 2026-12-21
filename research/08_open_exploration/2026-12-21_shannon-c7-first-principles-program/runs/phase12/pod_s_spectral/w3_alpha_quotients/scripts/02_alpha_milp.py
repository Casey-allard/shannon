#!/usr/bin/env python3
"""Phase 12: exact alpha MILP attempts for the five theta-tight quotients."""
import json
import os
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
NAMES = ['A_0123', 'B_1112', 'C_1113', 'D_1122', 'E_1123']
TIME_LIMIT = float(os.environ.get('ALPHA_TIME', '120'))


def solve(name, tl):
    A = np.load(os.path.join(OUT, f'A_{name}.npy'))
    n = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows += [r, r]; cols += [i, j]; r += 1
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    t = time.time()
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(r), np.ones(r)),
               integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               options={'time_limit': tl, 'mip_rel_gap': 0.0})
    x = np.round(res.x).astype(int) if res.x is not None else None
    rec = dict(name=name, status=int(res.status), message=str(res.message),
               objective=None if res.fun is None else int(round(-res.fun)),
               mip_gap=None if getattr(res, 'mip_gap', None) is None else float(res.mip_gap),
               mip_node_count=None if getattr(res, 'mip_node_count', None) is None else int(res.mip_node_count),
               mip_dual_bound=None if getattr(res, 'mip_dual_bound', None) is None else float(-res.mip_dual_bound),
               seconds=round(time.time() - t, 2))
    if x is not None:
        S = np.nonzero(x)[0]
        rec['support'] = [int(i) for i in S]
        rec['support_size'] = int(len(S))
        rec['independent_check'] = bool(np.max(A[np.ix_(S, S)]) == 0)
        np.save(os.path.join(OUT, f'ind_{name}_milp.npy'), S)
    return rec


def main():
    allrec = {}
    for name in NAMES:
        rec = solve(name, TIME_LIMIT)
        allrec[name] = rec
        print(name, rec, flush=True)
        with open(os.path.join(OUT, '02_alpha_milp.json'), 'w') as f:
            json.dump(allrec, f, indent=2)


if __name__ == '__main__':
    main()
