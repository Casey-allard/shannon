#!/usr/bin/env python3
"""Hole-Lovasz filter for the 10D hole-product mechanism.

For a 367-crystal X and deletion set D subset X: J = X \\ D, H = {v : N[v] cap J = empty}.
Exact identity on (J u H)^{x2}:  alpha = (m+a)^2 + [alpha(H x H) - a^2],  m=|J|, a=alpha(H).
Lovasz:  alpha(H x H) <= theta(H)^2.  So gain <= theta(H)^2 - a^2 (and need gain >= 403 at m+a=367).
Usage: hole_theta.py <crystal> <family> [args]   (1 thread, zero /tmp)
"""
from __future__ import annotations
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *

LOG = open(os.path.join(os.path.dirname(__file__), "hole_theta.log"), "a")


def log(s):
    line = f"[{time.strftime('%H:%M:%S')}] {s}"
    print(line, flush=True)
    LOG.write(line + "\n"); LOG.flush()


def lovasz_theta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    iu = np.argwhere(np.triu(A, 1))
    cons = [X >> 0, cp.trace(X) == 1]
    if len(iu):
        cons.append(X[iu[:, 0], iu[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=20000)
    return float(prob.value)


def alpha_cpsat(H_ids, A, tl=60.0):
    n = len(H_ids)
    m = cp_model.CpModel()
    x = [m.NewBoolVar("") for _ in range(n)]
    # box-clique constraints: every 2^5 box {c, c+1}^5
    pos = {int(h): i for i, h in enumerate(H_ids)}
    pts = dec(H_ids)
    box_offs = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int16)
    seen = set()
    for p in pts:
        for o in box_offs:  # boxes containing p: corners p - o
            c = p - o
            key = tuple(int(t) % 7 for t in c)
            if key in seen:
                continue
            seen.add(key)
            mem = [pos[int(e)] for e in enc(c[None, :] + box_offs) if int(e) in pos]
            if len(mem) > 1:
                m.Add(sum(x[i] for i in mem) <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_workers = 1; s.parameters.max_time_in_seconds = tl
    st = s.Solve(m)
    return int(s.ObjectiveValue()), int(s.BestObjectiveBound()), s.StatusName(st)


def analyse(X_ids, D_ids, tag, do_theta=True):
    D = set(int(d) for d in D_ids)
    J = np.array([x for x in X_ids if int(x) not in D], dtype=np.int64)
    H = hole_region(J)
    k = len(D)
    A = adj_matrix(H)
    t0 = time.time()
    a, aub, st = alpha_cpsat(H, A)
    rec = dict(tag=tag, k=k, m=len(J), H=len(H), alpha=a, alpha_ub=aub, st=st)
    if do_theta and len(H) <= 1400:
        th = lovasz_theta(A)
        rec.update(theta=th, theta_gain=th * th - a * a, ratio=th / max(a, 1))
    rec["secs"] = round(time.time() - t0, 1)
    log(json.dumps(rec))
    return rec


def box_hole(X_ids, center, radii):
    pts = dec(X_ids)
    d = (pts - np.asarray(center)[None, :]) % 7
    d = np.minimum(d, 7 - d)  # cyclic distance per coord
    ok = np.all(d <= np.asarray(radii)[None, :], axis=1)
    return X_ids[ok]


def layer_hole(X_ids, axis, vals):
    pts = dec(X_ids)
    return X_ids[np.isin(pts[:, axis], vals)]


if __name__ == "__main__":
    cname, fam = sys.argv[1], sys.argv[2]
    X = load_ids(cname)
    assert len(X) == 367 and is_indep(X)
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    log(f"=== {cname} family={fam} ===")
    if fam == "layers":
        for ax in range(5):
            for w in (1, 2):
                analyse(X, layer_hole(X, ax, list(range(w))), f"{cname}:layer ax{ax} w{w}")
    elif fam == "bigbox":
        for radii in [(3, 2, 2, 2, 2), (3, 3, 2, 2, 1), (3, 3, 2, 2, 2)]:
            for t in range(2):
                c = X[rng.integers(len(X))]
                analyse(X, box_hole(X, dec([c])[0], radii), f"{cname}:box{radii} c={int(c)}")
    elif fam == "box":
        for radii in [(2, 1, 1, 1, 1), (2, 2, 1, 1, 1), (2, 2, 2, 1, 1), (2, 2, 2, 2, 1), (2, 2, 2, 2, 2)]:
            for t in range(3):
                c = X[rng.integers(len(X))]
                analyse(X, box_hole(X, dec([c])[0], radii), f"{cname}:box{radii} c={int(c)}")
