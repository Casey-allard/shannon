#!/usr/bin/env python3
"""p83lib.py -- shared state/candidate helpers for Phase83 c7-e-w1 n27 search."""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F

# float noise of C++ stats ~2e-15; threshold for candidate improvement flag
IMPROVE_EPS = 1e-10


def stats_compact(sc):
    out = {k: sc[k] for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}
    if "D_size" in sc:
        out["D_size"] = sc["D_size"]
    return out


def build_state(K, max_e=20000, want_D=True):
    """RREF -> exact hit_tables -> feasible structures -> C++ D stats."""
    rr = L.rref_mod7(K)
    if rr is None:
        return None, {"reason": "rank<9"}
    R, piv = rr
    D_out = None
    if want_D:
        sc = F.buildD_stats(R, want_D=True)
        D_out = (sc["D"], sc["wt"])
    else:
        sc = F.buildD_stats(R, want_D=False)
    bad, E = F.hit_tables(R, piv, maxrows=max_e)
    if bad != 0:
        return None, {"reason": "not_hitting", "bad": int(bad)}
    stl = []
    for j in range(R.shape[1]):
        m = len(E[j]["A"])
        if m > max_e:
            stl.append(None)
        else:
            try:
                stl.append(L.feasible_column_structure(E[j], R.shape[0]))
            except Exception as ex:
                stl.append(None)
    st = {"K": R, "piv": list(piv), "stl": stl,
          "E_sizes": [int(len(E[j]["A"])) for j in range(R.shape[1])],
          "R": float(sc["R_phi"]), "stats": sc}
    if want_D:
        st["D"], st["wt"] = D_out
    return st, {"reason": "ok", "bad": 0}


def eval_feasible_move(st, j, v):
    """Apply K[:,j] += v (v known feasible by construction), RREF, exact stats."""
    K2 = st["K"].copy()
    K2[:, j] = (K2[:, j] + v) % 7
    rr = L.rref_mod7(K2)
    if rr is None:
        return None
    R2, piv2 = rr
    sc = F.buildD_stats(R2, want_D=False)
    return {"K": R2, "piv": [int(x) for x in piv2], "stats": sc, "R": float(sc["R_phi"])}


def eval_K_checked(K2, maxm=3000000):
    """RREF + exact hitting check + stats for a generic modified K."""
    rr = L.rref_mod7(K2)
    if rr is None:
        return None, {"reason": "rank<9"}
    R2, piv2 = rr
    bad = F.hit_bad(R2, piv2)
    if bad != 0:
        return None, {"reason": "not_hitting", "bad": int(bad)}
    sc = F.buildD_stats(R2, want_D=False, maxm=maxm)
    return {"K": R2, "piv": [int(x) for x in piv2], "stats": sc,
            "R": float(sc["R_phi"])}, {"reason": "ok", "bad": 0}


def record_candidate(path, rec):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as f:
        f.write(json.dumps(rec, default=str) + "\n")


def random_gauge_perm(rng, n=27):
    return rng.permutation(n).astype(np.int64)


def gauge_K(K, perm):
    return (np.asarray(K, dtype=np.int64) % 7)[:, perm]


def order_stats(st, perm):
    """Exact R_phi/R2/R_J for D with coordinate order perm (no D rebuild)."""
    D, wt = st["D"], st["wt"]
    p, target, Ea, Cfull = F.make_weight_args(D, wt)
    return F.order_eval(D, p, np.asarray(perm, dtype=np.int32), target)


def sample_feasible(st, rng, j=None, sparse_prob=0.80, dim=9):
    stl = st["stl"]
    n = st["K"].shape[1]
    if j is None:
        if rng.random() < 0.65:
            w = np.array([1.0 / max(1, min(stl[k]["total"], 100000)) if stl[k] is not None else 0.0
                          for k in range(n)])
            if w.sum() <= 0:
                w = np.ones(n)
            w /= w.sum()
            j = int(rng.choice(n, p=w))
        else:
            j = int(rng.integers(n))
    if stl[j] is None:
        return j, None
    v = L.make_v(stl[j], rng, dim=dim, sparse=sparse_prob < 1.0,
                 sparse_prob=sparse_prob)
    return j, v
