#!/usr/bin/env python3
"""Max subset of a seed that is compatible with a cyclic layer phase shift.

For delta outside the box, the conflict graph on seed vertices has an edge
(i,j) iff seed[i]-seed[j] in delta + box.  A subset C with no edges satisfies
(C-C) cap (delta+box) = empty, hence
   S = {(t, c + t*delta) : t in Z7, c in C}
is an exact independent set in Z7^(d+1) of size 7*|C|.
We solve max independent set of this sparse graph exactly with HiGHS MILP.
"""
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc

MY = HERE.parent
INPUTS = MY / "inputs"
OUT = MY / "outputs"
CAMP = MY.parents[4]


def build_edges(P, d, delta):
    n = len(P)
    box = wc.offsets_box(d)
    offs = (delta[None, :] + box) % 7
    nidx = np.full(7 ** d, -1, dtype=np.int32)
    nidx[wc.encode(P)] = np.arange(n, dtype=np.int32)
    rows = []
    cols = []
    for i in range(n):
        q = (P[i][None, :] - offs) % 7
        j = nidx[wc.encode(q)]
        js = j[j >= 0]
        js = js[js != i]
        rows.append(np.full(len(js), i, dtype=np.int32))
        cols.append(js)
    rows = np.concatenate(rows)
    cols = np.concatenate(cols)
    # symmetrize: a pair conflicts if the difference in EITHER orientation
    # lies in delta + box (D is symmetric, so both conditions are equivalent
    # only for the full set; for a subset we must forbid both directions).
    a = np.minimum(rows, cols)
    b = np.maximum(rows, cols)
    both = a != b
    key = a[both].astype(np.int64) * n + b[both]
    key = np.unique(key)
    return (key // n).astype(np.int32), (key % n).astype(np.int32)


def solve_mis(n, ei, ej, time_limit=300.0):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    m = len(ei)
    A = coo_matrix((np.ones(2 * m), (np.concatenate([np.arange(m), np.arange(m)]),
                                    np.concatenate([ei, ej]))),
                   shape=(m, n)).tocsc()
    c = -np.ones(n)
    cons = LinearConstraint(A, -np.inf * np.ones(m), np.ones(m))
    t0 = time.time()
    r = milp(c=c, constraints=cons, integrality=np.ones(n),
             bounds=Bounds(0, 1),
             options={"time_limit": time_limit, "mip_rel_gap": 0.0,
                      "disp": False})
    dt = time.time() - t0
    out = {"status": int(r.status), "message": str(r.message),
           "time_s": dt, "mip_gap": getattr(r, "mip_gap", None),
           "mip_node_count": getattr(r, "mip_node_count", None),
           "fun": None if r.fun is None else float(r.fun)}
    if r.x is not None:
        sel = np.flatnonzero(r.x > 0.5)
        out["size"] = int(len(sel))
        out["sel"] = sel.tolist()
        # exact check of the relaxed compatibility criterion
        out["dual_bound"] = float(-r.fun) if r.status == 0 else out.get("dual_bound")
    return out


def analyze(name, P, d, delta, need, time_limit=300.0):
    print("\n== %s d=%d n=%d delta=%s ==" % (name, d, len(P), delta.tolist()), flush=True)
    t0 = time.time()
    ei, ej = build_edges(P, d, delta)
    print("edges", len(ei), "build_s", round(time.time() - t0, 1), flush=True)
    ei = ei.astype(np.int32); ej = ej.astype(np.int32)
    # sparse connected components count / degree stats
    deg = np.bincount(np.concatenate([ei, ej]), minlength=len(P))
    print("deg mean %.3f max %d" % (deg.mean(), deg.max()), flush=True)
    res = solve_mis(len(P), ei, ej, time_limit=time_limit)
    res.update({"name": name, "d": d, "delta": delta.tolist(),
                "n_seed": len(P), "edges": int(len(ei)), "need": need})
    if "sel" in res:
        sel = np.array(res["sel"], dtype=np.int64)
        C = P[sel]
        # exact cyclic condition: C independent in plain C7^d and no distinct
        # pair difference lies in delta + box.  (Definitive check is the lifted
        # set below; this gives a second independent exact signature.)
        ok_plain, _ = wc.is_independent_exact(C, d)
        denseC = np.zeros((7,) * d, dtype=bool)
        denseC.reshape(-1)[wc.encode(C)] = True
        offs = (delta[None, :] + wc.offsets_box(d)) % 7
        # for each c check c - offs hits C
        Cn = wc.encode(C)
        Cmap = np.full(7 ** d, -1, dtype=np.int32)
        Cmap[Cn] = np.arange(len(C), dtype=np.int32)
        bad = 0
        for ci in range(len(C)):
            q = (C[ci][None, :] - offs) % 7
            hits = Cmap[wc.encode(q)]
            hits = hits[(hits >= 0) & (hits != ci)]
            bad += int((hits >= 0).sum())
        res["cyclic_condition_exact"] = bool(ok_plain and bad == 0)
        res["cyclic_pair_bad"] = int(bad)
        # construct lifted set in Z7^(d+1)
        Pext = np.concatenate([np.arange(7)[:, None].repeat(len(C), 0).reshape(-1, 1),
                               ((C[None, :, :] + np.arange(7)[:, None, None] * delta[None, None, :]) % 7).reshape(-1, d)],
                              axis=1)
        res["lifted_M"] = int(len(Pext))
        res["lifted_beats"] = wc.beats_baseline(len(Pext), d + 1)
        ok_ind, info = wc.is_independent_exact(Pext, d + 1)
        res["lifted_exact_independent"] = bool(ok_ind)
        res["lifted_info"] = info
        print("MILP sel size", len(sel), "lifted_M", len(Pext), "exact_indep", ok_ind,
              "beats", res["lifted_beats"], flush=True)
        np.save(OUT / ("cycMILP_%s_C.npy" % name), C)
    print(json.dumps({k: v for k, v in res.items() if k != "sel"}, indent=1)[:1200], flush=True)
    return res


if __name__ == "__main__":
    summary = []
    P7 = wc.load_txt(INPUTS / "d7_M3686.txt", 7)
    d7 = np.array([2, 0, 0, 6, 1, 0, 0], dtype=np.int64)
    summary.append(analyze("d7_seed", P7, 7, d7, need=1818, time_limit=600.0))
    P6doc = json.loads((CAMP / "seeds" / "d6_M1120.json").read_text())
    P6 = np.array(P6doc["points"], dtype=np.int64)
    d6 = np.array([0, 0, 2, 6, 0, 6], dtype=np.int64)
    summary.append(analyze("d6_seed", P6, 6, d6, need=558, time_limit=600.0))
    (OUT / "cycMILP_summary.json").write_text(json.dumps(summary, indent=1))
    print("done")
