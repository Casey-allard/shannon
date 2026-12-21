#!/usr/bin/env python3
"""LNS with exact MILP reoptimization for large-neighborhood search in C7^{boxtimes 5}.

State: independent set I of size 367 in Z_7^5 (seed).  A destroy window is a
subset R of I (|R|=k).  The freed vertices are
    F(R) = { v in Z_7^5 minus I : N_I(v) subset R },
where N_I(v) = {i in I : v conflicts with i in C7^{boxtimes 5}}.
Replacing R by a maximum independent set J of G[R union F(R)] gives an
independent set of size |I| - |R| + alpha(R union F(R)); the gain is
alpha - |R|.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

D = 5
P = 7
NV = P ** D  # 16807
POW7 = np.array([P ** k for k in range(D)], dtype=np.int64)
BALL = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
BALL_NZ = BALL[np.any(BALL != 0, axis=1)]  # 242 offsets


def idx(Pmat):
    Pmat = np.asarray(Pmat, dtype=np.int64)
    return (Pmat * POW7).sum(axis=-1)


def coords_of(v):
    return tuple((int(v) // POW7 % P).tolist())


def all_coords():
    return np.stack([(np.arange(NV) // POW7[k]) % P for k in range(D)], axis=1).astype(np.int8)


class D5LNS:
    def __init__(self, seed_path):
        pts = []
        with open(seed_path) as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                pts.append([int(t) for t in s.replace(",", " ").split()])
        self.I_pts = np.array(pts, dtype=np.int64)
        assert self.I_pts.shape[1] == D
        self.I_idx = idx(self.I_pts)
        assert len(set(self.I_idx.tolist())) == len(pts)
        self.Iset = set(self.I_idx.tolist())
        self.M = len(pts)
        self.coords = all_coords()
        # neighbor table: for every vertex, the 242 other vertices at conflict
        nb = np.empty((NV, len(BALL_NZ)), dtype=np.int32)
        for oi, off in enumerate(BALL_NZ):
            nb[:, oi] = idx((self.coords.astype(np.int64) + off) % P)
        self.NB = nb
        # conflict masks of outside vertices with the seed
        maskv = [0] * NV
        for i in range(self.M):
            W = (self.I_pts[i] + BALL) % P
            for j in idx(W):
                maskv[int(j)] |= (1 << i)
        self.outside = np.array([v for v in range(NV) if v not in self.Iset], dtype=np.int32)
        self.outside_mask = [maskv[int(v)] for v in self.outside]
        self.outside_pos = {int(v): t for t, v in enumerate(self.outside)}
        self.I_pos = {int(v): t for t, v in enumerate(self.I_idx)}
        # count groups
        self.c_count = [0] * (self.M + 1)
        for m in self.outside_mask:
            self.c_count[m.bit_count()] += 1
        self.cache = {}

    # ------------------------------------------------------------------
    def Rmask_of(self, R_indices):
        m = 0
        for i in R_indices:
            m |= (1 << int(i))
        return m

    def freed(self, R_indices):
        Rmask = self.Rmask_of(R_indices)
        inv = ~Rmask
        out = []
        for v, m in zip(self.outside, self.outside_mask):
            if m & inv == 0:
                out.append(int(v))
        return out

    def induced_edges(self, W):
        """Return (u_loc, v_loc) arrays for conflict edges inside W (u<v)."""
        W = np.asarray(W, dtype=np.int64)
        s = len(W)
        loc = np.full(NV, -1, dtype=np.int32)
        loc[W] = np.arange(s, dtype=np.int32)
        nbl = loc[self.NB[W]]  # (s,242)
        ii = np.repeat(np.arange(s, dtype=np.int32), nbl.shape[1])
        jj = nbl.ravel()
        m = jj >= 0
        ii = ii[m]; jj = jj[m]
        mm = ii < jj
        return ii[mm].astype(np.int64), jj[mm].astype(np.int64)

    def exact_mis(self, W, time_limit=30.0):
        """Exact maximum independent set of the conflict graph induced on W."""
        W = np.asarray(W, dtype=np.int64)
        s = len(W)
        if s == 0:
            return 0, [], {"status": "trivial", "seconds": 0.0}
        u, v = self.induced_edges(W)
        E = len(u)
        if E == 0:
            return s, list(range(s)), {"status": "trivial", "seconds": 0.0, "edges": 0}
        rows = np.concatenate([np.arange(E), np.arange(E)])
        cols = np.concatenate([u, v])
        data = np.ones(2 * E, dtype=np.float64)
        A = coo_matrix((data, (rows, cols)), shape=(E, s)).tocsr()
        c = -np.ones(s, dtype=np.float64)
        t0 = time.time()
        res = milp(c, integrality=np.ones(s, dtype=np.int8),
                   bounds=Bounds(np.zeros(s), np.ones(s)),
                   constraints=LinearConstraint(A, -np.inf, np.ones(E)),
                   options={"time_limit": float(time_limit), "mip_rel_gap": 0.0,
                            "presolve": True, "disp": False})
        dt = time.time() - t0
        status = int(res.status) if res.status is not None else -1
        info = {"status": status, "message": str(res.message)[:120],
                "seconds": dt, "edges": E}
        if res.x is None:
            info["success"] = False
            return None, [], info
        chosen = np.nonzero(res.x > 0.5)[0].astype(np.int64)
        # exact independent-set check inside W using the induced edge list
        cset = np.zeros(s, dtype=bool)
        cset[chosen] = True
        ok = not bool(np.any(cset[u] & cset[v])) if E else True
        info["feasible_solution_indep"] = bool(ok)
        info["optimal"] = bool(status == 0 and res.success)
        info["objective"] = float(-res.fun) if res.fun is not None else None
        if not info["optimal"]:
            # return best feasible found but flag not optimal
            return len(chosen), chosen.tolist(), info
        return len(chosen), chosen.tolist(), info

    # ------------------------------------------------------------------
    def solve_window(self, R_indices, time_limit=30.0, kind="", params=None,
                     store_solution=True):
        """Exact LNS reoptimisation on window R (indices into I)."""
        R = sorted(set(int(i) for i in R_indices))
        key = tuple(R)
        if key in self.cache:
            rec = dict(self.cache[key])
            if not store_solution:
                rec.pop("new_vertices", None)
            return rec
        k = len(R)
        F = self.freed(R)
        W = [int(self.I_idx[i]) for i in R] + F
        # local order: R first (indices 0..k-1), then F
        alpha, chosen, info = self.exact_mis(W, time_limit=time_limit)
        gain = (alpha - k) if alpha is not None else None
        rec = {"kind": kind, "params": params or {}, "k": k,
               "n_F": len(F), "n_W": len(W), "R_indices": R,
               "alpha": alpha, "gain": gain, "milp": info,
               "optimal": bool(info.get("optimal", False))}
        if store_solution and chosen:
            rec["solution_W_indices"] = [int(W[t]) for t in chosen]
        self.cache[key] = {kk: vv for kk, vv in rec.items() if kk != "solution_W_indices"}
        return rec

    def apply_solution(self, rec):
        """Return new independent set (sorted indices into Z_7^5) from a window record."""
        R = set(rec["R_indices"])
        keep = [int(self.I_idx[i]) for i in range(self.M) if i not in R]
        sol = rec.get("solution_W_indices")
        if sol is None:
            sol = rec["_solution_W"]
        return sorted(set(keep) | set(int(v) for v in sol))
