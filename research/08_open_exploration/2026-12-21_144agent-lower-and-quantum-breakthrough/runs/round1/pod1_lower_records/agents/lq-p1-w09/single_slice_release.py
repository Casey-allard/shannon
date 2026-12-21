"""Single 2D-slice release: for each base-axis pair (a,b) and each cell, re-optimize
the slice I_{a,b} (an independent set in C7^4) subject to compatibility with the
frozen rest of the d6 M=1118 seed.  Exact MIS on the candidate graph via
SciPy/HiGHS MILP.  Any cell whose optimum exceeds its current slice size gives
a verified d6 witness with M > 1118."""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import common

OFFS = np.array(list(itertools.product((-1,0,1), repeat=6)), dtype=np.int64)

def candidate_graph(cand, rest_axes):
    """Return adjacency upper-triangle (ii,jj) of conflicts inside a cell."""
    C = np.array(cand, dtype=np.int64)
    n = len(C)
    ii = []
    jj = []
    # conflict iff cyclic diff <=1 in all 4 rest coords; process in chunks
    for i in range(n):
        d = np.abs(C[i] - C)      # n x 4
        dc = np.minimum(d, 7-d)
        conflict = np.all(dc <= 1, axis=1)
        conflict[:i+1] = False
        js = np.nonzero(conflict)[0]
        ii.extend([i]*len(js))
        jj.extend(js.tolist())
    return np.array(ii, dtype=np.int64), np.array(jj, dtype=np.int64)

def solve_mis(n, ii, jj, time_limit=30.0):
    if n == 0:
        return 0, [], 0
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2*len(ii)), (np.concatenate([rows, rows]),
                                        np.concatenate([ii, jj]))), shape=(len(ii), n)).tocsr()
    c = -np.ones(n)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True})
    if res.x is None:
        return None, None, int(res.status)
    sel = np.nonzero(res.x > 0.5)[0]
    return int(round(-res.fun)), sel.tolist(), int(res.status)

def main():
    pairs = sys.argv[1:] or [f"{a},{b}" for a in range(6) for b in range(a+1,6)]
    pts = common.load_seed(6)
    count = np.zeros((7,)*6, dtype=np.int16)
    allpos = (pts[:,None,:] + OFFS[None,:,:]) % 7
    flat = np.ravel_multi_index(tuple(allpos.reshape(-1,6).T), (7,)*6)
    np.add.at(count.reshape(-1), flat, 1)
    results = []
    improvements = []
    for ps in pairs:
        a, b = map(int, ps.split(","))
        rest = [j for j in range(6) if j not in (a,b)]
        idx_grid = np.indices((7,)*6)
        for va in range(7):
            for vb in range(7):
                mask = (pts[:,a]==va) & (pts[:,b]==vb)
                cpts = pts[mask]
                cur = int(mask.sum())
                if len(cpts):
                    pos = (cpts[:,None,:] + OFFS[None,:,:]) % 7
                    fl = np.ravel_multi_index(tuple(pos.reshape(-1,6).T), (7,)*6)
                    np.add.at(count.reshape(-1), fl, -1)
                idx = [np.array([va]) if j==a else (np.array([vb]) if j==b else np.arange(7)) for j in range(6)]
                sub = count[np.ix_(*idx)]   # shape 7x7x7x7 in ascending rest-axis order
                allowed = (sub == 0)
                if len(cpts):
                    np.add.at(count.reshape(-1), fl, 1)
                # `sub` is a 6-dimensional (length-1 on the two fixed axes)
                # array with axis order 0..5; argwhere columns therefore
                # correspond to axes 0..5.  Drop the two fixed-axis columns.
                rc = np.argwhere(allowed)
                rest_arr = rc[:, rest].astype(np.int64).tolist()
                ii, jj = candidate_graph(rest_arr, rest)
                t0 = time.time()
                opt, sel, st = solve_mis(len(rest_arr), ii, jj, time_limit=20.0)
                dt = time.time() - t0
                rec = {"pair": [a,b], "cell": [va,vb], "cur": cur, "cand": len(rest_arr),
                       "edges": len(ii), "opt": opt, "improved_by": (opt-cur) if opt is not None else None,
                       "mip_status": st, "time": round(dt,3)}
                results.append(rec)
                if opt is not None and opt > cur:
                    print(f"IMPROVEMENT pair ({a},{b}) cell ({va},{vb}): cur {cur} -> opt {opt}  cand {len(rest_arr)} edges {len(ii)} time {dt:.2f}", flush=True)
                    improvements.append((rec, rest_arr, sel, va, vb, a, b, rest))
                elif opt is None:
                    print(f"TLE pair ({a},{b}) cell ({va},{vb}): cur {cur} cand {len(rest_arr)}", flush=True)
        print(f"pair ({a},{b}) done", flush=True)
    print("\nTotal cells solved:", len(results), " improvements:", len(improvements))
    for rec,*_ in sorted(improvements, key=lambda t: -t[0]["improved_by"]):
        print("  ", rec)
    with open(os.path.join(common.ROOT,"output","single_slice_release.json"),"w") as f:
        json.dump({"results": results, "improvements": [r for r,*_ in improvements]}, f, indent=1)

if __name__ == "__main__":
    main()
