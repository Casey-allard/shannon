"""Single 5D-layer release: freeze the seed outside one coordinate layer
(x_j = c), collect candidate vertices in the layer not blocked by frozen
points, and solve the exact MIS on the candidate graph via SciPy/HiGHS MILP.
Any optimum > current layer size yields a verified witness with M > 1118."""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import common

OFFS = np.array(list(itertools.product((-1,0,1), repeat=6)), dtype=np.int64)

def candidate_graph(C):
    """C: (n,k) integer array in Z7^k. Upper-triangle of conflicts (cyclic <=1 all coords)."""
    n = len(C)
    ii = []; jj = []
    for i in range(n):
        d = np.abs(C[i] - C)
        dc = np.minimum(d, 7-d)
        conflict = np.all(dc <= 1, axis=1)
        conflict[:i+1] = False
        js = np.nonzero(conflict)[0]
        if len(js):
            ii.extend([i]*len(js)); jj.extend(js.tolist())
    return np.array(ii, dtype=np.int64), np.array(jj, dtype=np.int64)

def solve_mis(n, ii, jj, time_limit=30.0, mip_rel_gap=0.0, verbose=False):
    if n == 0:
        return 0, [], "empty", 0.0
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2*len(ii)), (np.concatenate([rows, rows]),
                   np.concatenate([ii, jj]))), shape=(len(ii), n)).tocsr()
    c = -np.ones(n)
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True,
                        "mip_rel_gap": mip_rel_gap, "disp": verbose})
    dt = time.time() - t0
    if res.x is None:
        return None, None, str(res.status) + ":" + str(res.message), dt
    sel = np.nonzero(res.x > 0.5)[0]
    return int(round(-res.fun)), sel.tolist(), str(res.status) + ":" + str(res.message), dt

def layer_candidates(pts, count, j, c, OFFS):
    mask = pts[:,j]==c
    cpts = pts[mask]; cur = int(mask.sum())
    if len(cpts):
        pos = (cpts[:,None,:] + OFFS[None,:,:]) % 7
        fl = np.ravel_multi_index(tuple(pos.reshape(-1,6).T), (7,)*6)
        np.add.at(count.reshape(-1), fl, -1)
    idx = [np.array([c]) if k==j else np.arange(7) for k in range(6)]
    sub = count[np.ix_(*idx)]
    cand = np.argwhere(sub == 0)
    if len(cpts):
        np.add.at(count.reshape(-1), fl, 1)
    rest = [k for k in range(6) if k!=j]
    # sub has length-1 fixed axis j; argwhere columns follow axes 0..5, so
    # drop the fixed column and keep the 5 remaining coordinates only.
    rest_arr = cand[:, rest].astype(np.int64)
    return cur, rest_arr, rest

def main():
    args = sys.argv[1:]
    coords = list(range(6))
    tlim = 40.0
    if args:
        coords = [int(x) for x in args[0].split(",")]
        if len(args) > 1: tlim = float(args[1])
    pts = common.load_seed(6)
    count = np.zeros((7,)*6, dtype=np.int16)
    allpos = (pts[:,None,:] + OFFS[None,:,:]) % 7
    flat = np.ravel_multi_index(tuple(allpos.reshape(-1,6).T), (7,)*6)
    np.add.at(count.reshape(-1), flat, 1)
    results = []
    best = None
    for j in coords:
        for c in range(7):
            cur, rest_arr, rest = layer_candidates(pts, count, j, c, OFFS)
            ii, jj = candidate_graph(rest_arr)
            opt, sel, status, dt = solve_mis(len(rest_arr), ii, jj, time_limit=tlim)
            rec = {"coord": j, "value": c, "cur": cur, "cand": int(len(rest_arr)),
                   "edges": int(len(ii)), "opt": opt, "status": status,
                   "time": round(dt,3)}
            results.append(rec)
            print(f"coord {j} val {c}: cur {cur:3d} cand {len(rest_arr):4d} edges {len(ii):6d} "
                  f"opt {opt} status {status[:40]} time {dt:.2f}", flush=True)
            if opt is not None and opt > cur:
                print(f"  *** IMPROVEMENT {cur} -> {opt} ***", flush=True)
                # build full witness
                frozen = pts[pts[:,j] != c]
                selarr = rest_arr[sel] if sel else np.zeros((0,len(rest)),dtype=np.int64)
                newpts = []
                for row in selarr:
                    p = [0]*6
                    for k, ax in enumerate(rest):
                        p[ax] = int(row[k])
                    p[j] = c
                    newpts.append(p)
                full = np.vstack([frozen, np.array(newpts, dtype=np.int64)])
                v = common.verify_two_methods(full.tolist(), 6)
                assert v["both_ok"]
                rec["full_M"] = int(len(full)); rec["sha256"] = v["sha256"]
                fn = os.path.join(common.ROOT, f"output", f"layer_release_d6_M{len(full)}.txt")
                np.savetxt(fn, full, fmt="%d")
                if best is None or len(full) > best[0]:
                    best = (len(full), full, rec)
    with open(os.path.join(common.ROOT,"output",f"layer_release_milp_{'_'.join(map(str,coords))}.json"),"w") as f:
        json.dump(results, f, indent=1)
    if best is not None:
        print("BEST full M:", best[0], best[2])

if __name__ == "__main__":
    main()
