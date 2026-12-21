#!/usr/bin/env python3
"""MILP max-independent-set solver for one coordinate-band window."""
from __future__ import annotations

import itertools
import pickle
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack

D = 5
ALLV = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int8)


def conflict_pairs(V):
    """Return (r, c) index arrays of conflicting unordered pairs in V."""
    m = len(V)
    rows = []
    cols = []
    V16 = np.asarray(V, dtype=np.int16)
    for i in range(m - 1):
        diff = np.abs(V16[i + 1:] - V16[i])
        cyc = np.minimum(diff, 7 - diff)
        js = np.nonzero((cyc <= 1).all(axis=1))[0]
        if len(js):
            rows.append(np.full(len(js), i, dtype=np.int64))
            cols.append(js + i + 1)
    if not rows:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    return np.concatenate(rows), np.concatenate(cols)


def solve_mask(mask, sin_, time_limit, use_cliques=False, max_nodes=None):
    t0 = time.time()
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts = np.array(verts, dtype=np.int64)
    m = len(verts)
    if m == 0:
        return {"sec": 0.0, "status": 0, "mis": 0, "S_in": int(sin_), "gain": -int(sin_),
                "n_candidates": 0, "n_edges": 0, "chosen_vertices": [], "optimal": True}
    E = ALLV[verts]
    r, cidx = conflict_pairs(E)
    ne = len(r)
    ar = np.arange(ne)
    A1 = coo_matrix((np.ones(2 * ne), (np.concatenate([ar, ar]), np.concatenate([r, cidx]))),
                    shape=(ne, m)).tocsr()
    ub = np.ones(ne)
    A = A1
    if use_cliques:
        idx = {tuple(v): i for i, v in enumerate(E.tolist())}
        rows = []
        cols = []
        rr = 0
        for base in itertools.product(range(7), repeat=D):
            ids = []
            for mask_b in range(32):
                v = tuple((base[j] + ((mask_b >> j) & 1)) % 7 for j in range(D))
                ii = idx.get(v)
                if ii is not None:
                    ids.append(ii)
            if len(ids) >= 2:
                rows.extend([rr] * len(ids))
                cols.extend(ids)
                rr += 1
        A2 = coo_matrix((np.ones(len(rows)), (np.array(rows), np.array(cols))), shape=(rr, m)).tocsr()
        A = vstack([A1, A2]).tocsr()
        ub = np.concatenate([np.ones(ne), np.ones(rr)])
    opts = {"time_limit": float(time_limit), "mip_rel_gap": 0.0, "disp": False, "presolve": True}
    if max_nodes is not None:
        opts["node_limit"] = int(max_nodes)
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, ub), options=opts)
    out = {"sec": round(time.time() - t0, 3), "status": int(res.status), "message": str(res.message),
           "n_candidates": int(m), "n_edges": int(ne), "S_in": int(sin_),
           "use_cliques": bool(use_cliques), "optimal": bool(res.status == 0)}
    if res.x is not None:
        x = np.rint(np.asarray(res.x, dtype=float)).astype(int)
        # check near-integral
        out["max_frac_dev"] = float(np.max(np.abs(res.x - x)))
        chosen = verts[x == 1]
        Q = ALLV[chosen]
        rq, cq = conflict_pairs(Q)
        out["mis"] = int(len(chosen))
        out["gain"] = int(len(chosen) - sin_)
        out["chosen_internal_conflicts"] = int(len(rq))
        out["chosen_vertices"] = [int(v) for v in chosen]
        out["mip_gap"] = None if getattr(res, "mip_gap", None) is None else float(res.mip_gap)
        out["mip_node_count"] = None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count)
        out["fun"] = None if res.fun is None else float(res.fun)
    else:
        out["mis"] = None
        out["gain"] = None
        out["chosen_vertices"] = []
        out["mip_gap"] = None
        out["mip_node_count"] = None
        out["fun"] = None
    return out


def mask_from_spec(data, kind, spec):
    band = data["band"]
    adj = data["adj"]
    S = data["S"]
    Smask = data["Smask"]

    def bm(c, a, w):
        return band[(c, a, w)]

    if kind == "band":
        Wm = bm(*spec)
    elif kind == "inter":
        (c1, a1, w1), (c2, a2, w2) = spec
        Wm = bm(c1, a1, w1) & bm(c2, a2, w2)
    elif kind == "union":
        (c1, a1, w1), (c2, a2, w2) = spec
        Wm = bm(c1, a1, w1) | bm(c2, a2, w2)
    elif kind == "mask":
        Wm = int(spec)
    else:
        raise ValueError(kind)
    fixed = Smask & ~Wm
    Nmask = 0
    t = fixed
    while t:
        lsb = t & -t
        Nmask |= adj[lsb.bit_length() - 1]
        t ^= lsb
    allowed = Wm & ~Nmask
    S_in = (Wm & Smask).bit_count()
    return allowed, S_in, Wm


def load_data(path):
    with open(path, "rb") as f:
        d = pickle.load(f)
    Smask = 0
    for v in d["S"]:
        # encode x0*2401+...+x4
        v = [int(x) for x in v]
        idx = v[0] * 2401 + v[1] * 343 + v[2] * 49 + v[3] * 7 + v[4]
        Smask |= (1 << idx)
    d["Smask"] = Smask
    return d
