"""Round-2 grid / release-pool / exact MIS helpers for d=6 Z_7^6 (lq-p1-w10)."""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

Q = 7
D = 6
NC = Q**D
SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
HERE = Path(__file__).resolve().parent
POD_DIR = HERE.parents[1]
START = POD_DIR / "START_d6_M1120.json"


def load_start_pts() -> np.ndarray:
    obj = json.loads(START.read_text())
    pts = np.array(obj["points"], dtype=np.int64)
    assert obj["d"] == D and obj["claimed_M"] == len(pts)
    return pts


def build_neigh(pts: np.ndarray) -> np.ndarray:
    """Neighbour flat cell indices for each point: (M, 729) int32."""
    M = len(pts)
    neigh = np.empty((M, 729), dtype=np.int32)
    for si, s in enumerate(SHIFTS):
        coords = (pts + s[None, :]) % Q
        neigh[:, si] = np.ravel_multi_index(coords.T, (Q,) * D)
    return neigh


def coverage(neigh: np.ndarray, NCells: int = NC) -> np.ndarray:
    return np.bincount(neigh.ravel(), minlength=NCells).astype(np.int32)


def pool_for_release(neigh: np.ndarray, mult: np.ndarray, sel_idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Allowed cells compatible with K = I \\ R, R = sel_idx.

    Returns (pool_flat_cells, cells_coords).
    """
    sel_idx = np.asarray(sel_idx, dtype=np.int64)
    mr = np.bincount(neigh[sel_idx].ravel(), minlength=NC) if len(sel_idx) else np.zeros(NC, dtype=np.int32)
    pool = np.flatnonzero(mr == mult)
    coords = np.array(np.unravel_index(pool, (Q,) * D), dtype=np.int16).T
    return pool, coords


def conflict_edges(coords: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Upper-triangle conflict edges among coords (n,D) cyclic Chebyshev <=1."""
    n = len(coords)
    co = coords.astype(np.int16)
    ii_parts = []
    jj_parts = []
    block = 1024
    for a in range(0, n, block):
        b = min(n, a + block)
        # rows a..b-1 vs all cols > row
        diff = np.abs(co[:, None, :] - co[None, :, :]) if False else None
        # chunk rows against all columns
        d = np.abs(co[a:b, None, :] - co[None, :, :])
        cd = np.minimum(d, Q - d)
        conf = np.all(cd <= 1, axis=2)
        rows = np.arange(a, b)[:, None]
        cols = np.arange(n)[None, :]
        mask = conf & (cols > rows)
        ri, ci = np.nonzero(mask)
        ii_parts.append((ri + a).astype(np.int32))
        jj_parts.append(ci.astype(np.int32))
    if ii_parts:
        ii = np.concatenate(ii_parts)
        jj = np.concatenate(jj_parts)
    else:
        ii = np.zeros(0, dtype=np.int32)
        jj = np.zeros(0, dtype=np.int32)
    return ii, jj


def solve_mis(n: int, ii: np.ndarray, jj: np.ndarray, time_limit: float = 30.0,
              mip_rel_gap: float = 0.0, verbose: bool = False) -> dict:
    """Exact maximum independent set on graph with n vertices and edges (ii,jj)."""
    t0 = time.time()
    if n == 0:
        return {"n": 0, "edges": 0, "opt": 0, "selected": [], "status": "empty", "time": 0.0}
    m = len(ii)
    if m == 0:
        return {"n": n, "edges": 0, "opt": n, "selected": list(range(n)), "status": "edgeless",
                "time": round(time.time() - t0, 3)}
    rows = np.arange(m)
    A = coo_matrix((np.ones(2 * m), (np.concatenate([rows, rows]),
                                      np.concatenate([ii, jj]))), shape=(m, n)).tocsr()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True,
                        "mip_rel_gap": mip_rel_gap, "disp": verbose})
    dt = time.time() - t0
    out = {"n": int(n), "edges": int(m), "time": round(dt, 3),
           "status_code": int(res.status) if res.status is not None else None,
           "status": str(res.status) + ":" + str(res.message)}
    if res.x is not None:
        sel = np.nonzero(res.x > 0.5)[0].astype(int)
        # independent check on selected
        sel_set = set(sel.tolist())
        bad = 0
        for a, b in zip(ii.tolist(), jj.tolist()):
            if a in sel_set and b in sel_set:
                bad += 1
        out.update({"opt": int(len(sel)), "selected": sel.tolist(),
                    "selected_internal_conflicts": int(bad), "fun": float(res.fun),
                    "mip_gap": float(getattr(res, "mip_gap", float("nan"))) if res.mip_gap is not None else None,
                    "mip_dual_bound": float(-res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else None,
                    "has_solution": True})
    else:
        out.update({"opt": None, "selected": None, "has_solution": False,
                    "mip_gap": None, "mip_dual_bound": None})
    return out
