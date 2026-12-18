#!/usr/bin/env python3
"""Track M2c — Dual-Bohr T-rotated boxes.  T = Y_X Y_I^{-1} (mod 7) maps the I-frame matrix to the X-frame matrix
(T Y_I = Y_X).  For k = 0..ord(T)-1 consider Y_k = T^k Y_I and the 5^5-point box B(Y_k) = {x : Y_k x mod 7 in
[-2,2]^5} (all shifts are translates, hence isomorphic).  Report alpha of the C_7^5 graph induced on B(Y_k)
(CP-SAT, 2 workers) — a 'frame' needs alpha(B) close to 349 (I_tandon has 349 points in B(Y_0))."""
import json, os, itertools
import numpy as np
from ortools.sat.python import cp_model
HERE = os.path.dirname(os.path.abspath(__file__))
with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m2_wp23_nonperiodic_multibox.json") as f:
    s41 = json.load(f)["thm_M2_3_1_two_frame_multibox_resolution"]
YI = np.array(s41["Y5_I_tandon"]) % 7; YX = np.array(s41["Y5_X_tandon"]) % 7
def inv7(M):
    M = np.array(M) % 7; n = len(M); A = np.hstack([M, np.eye(n, dtype=np.int64)])
    for c in range(n):
        p = next(r for r in range(c, n) if A[r, c] % 7)
        A[[c, p]] = A[[p, c]]; A[c] = (A[c] * pow(int(A[c, c]), 5, 7)) % 7
        for r in range(n):
            if r != c and A[r, c]:
                A[r] = (A[r] - A[r, c] * A[c]) % 7
    return A[:, n:]
T = (YX @ inv7(YI)) % 7
assert np.array_equal((T @ YI) % 7, YX)
E = np.eye(5, dtype=np.int64); Tk = E.copy(); order = None
for k in range(1, 20000):
    Tk = (Tk @ T) % 7
    if np.array_equal(Tk, E):
        order = k; break
allx = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
res = {"T": T.tolist(), "order_T": order, "boxes": []}
Yk = YI.copy()
for k in range(min(order, 8)):
    y = (allx @ Yk.T) % 7
    ys = np.where(y > 3, y - 7, y)
    B = allx[np.all(np.abs(ys) <= 2, axis=1)]
    D = np.abs(B[:, None, :] - B[None, :, :]); D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2); np.fill_diagonal(A, False)
    mdl = cp_model.CpModel(); x = [mdl.NewBoolVar("") for _ in range(len(B))]
    for i, j in np.argwhere(np.triu(A, 1)).tolist():
        mdl.Add(x[i] + x[j] <= 1)
    mdl.Maximize(sum(x))
    sol = cp_model.CpSolver(); sol.parameters.num_search_workers = 2; sol.parameters.max_time_in_seconds = 600
    st = sol.Solve(mdl)
    rec = {"k": k, "box_size": int(len(B)), "edges": int(A.sum() // 2), "alpha_lb": int(sol.ObjectiveValue()),
           "alpha_ub": int(sol.BestObjectiveBound() + 1e-6), "status": sol.StatusName(st)}
    res["boxes"].append(rec); print(rec, flush=True)
    Yk = (T @ Yk) % 7
with open(os.path.join(HERE, "frames/tbox.json"), "w") as f:
    json.dump(res, f, indent=1)
