"""MILP exact alpha(pool) via scipy/HiGHS."""
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_array
import probe_d6 as lib


def conflict_edges(coords):
    m = len(coords)
    P = np.array(coords, dtype=np.int16)
    rows = []
    cols = []
    for i in range(m):
        diff = (P[i][None, :] - P) % 7
        dist = np.minimum(diff, 7 - diff)
        bad = np.where(np.all(dist <= 1, axis=1))[0]
        bad = bad[bad > i]
        rows.extend([i] * len(bad))
        cols.extend(bad.tolist())
    return rows, cols


def alpha_milp(coords, time_limit=60.0, verbose=False):
    m = len(coords)
    if m == 0:
        return 0, [], False, "empty"
    rows, cols = conflict_edges(coords)
    E = len(rows)
    c = -np.ones(m)
    if E:
        erow = np.arange(E)
        r = np.concatenate([erow, erow])
        cc = np.concatenate([np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32)])
        data = np.ones(2 * E)
        A = coo_array((data, (r, cc)), shape=(E, m)).tocsr()
        constraints = LinearConstraint(A, -np.inf, np.ones(E))
    else:
        constraints = ()
    res = milp(c=c, integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=constraints,
               options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": verbose})
    if res.x is None:
        return None, [], None, str(res.message)
    chosen_idx = [i for i in range(m) if res.x[i] > 0.5]
    alpha = len(chosen_idx)
    status = res.status  # 0 optimal, 1 time limit
    exact = (status == 0)
    return alpha, [coords[i] for i in chosen_idx], exact, str(res.message)
