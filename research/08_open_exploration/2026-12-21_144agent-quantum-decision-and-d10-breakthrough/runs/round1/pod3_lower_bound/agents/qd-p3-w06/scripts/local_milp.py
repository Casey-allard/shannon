"""Time-limited HiGHS MILP for exact/lower-bound maximum independent set in the
three large allowed masks of the d10 seed fibre decomposition.
Writes outputs/local_milp_<layer>.json .  No floats used for any set logic.
"""
import json, sys, time, argparse
import numpy as np
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent.parent
OFFS = [(dx,dy,dz,dw,dv) for dx in (-1,0,1) for dy in (-1,0,1) for dz in (-1,0,1)
        for dw in (-1,0,1) for dv in (-1,0,1)]

def decode_all(indices):
    ind = indices.astype(np.int64)
    coords = np.zeros((len(ind), 5), dtype=np.int64)
    for k in range(4, -1, -1):
        coords[:, k] = ind % 7
        ind //= 7
    return coords

def encode_coords(coords):
    r = np.zeros(len(coords), dtype=np.int64)
    for k in range(5):
        r = r * 7 + coords[:, k]
    return r

def build_edges(allowed_bool):
    allowed_idx = np.flatnonzero(allowed_bool)
    coords = decode_all(allowed_idx)
    edges_u = []
    edges_v = []
    for off in OFFS:
        if off == (0,0,0,0,0):
            continue
        nc = (coords + np.array(off)) % 7
        ni = encode_coords(nc)
        # keep only allowed neighbours (encode base-7 index equals flat index)
        mask = allowed_bool[ni]
        u = allowed_idx[mask]
        v = ni[mask]
        sel = u < v
        edges_u.append(u[sel]); edges_v.append(v[sel])
    eu = np.concatenate(edges_u); ev = np.concatenate(edges_v)
    # dedupe by (min,max) sorted pair key
    key = eu.astype(np.int64) * 16807 + ev
    key = np.unique(key)
    eu = key // 16807; ev = key % 16807
    # map global vertex ids to local 0..n-1
    remap = np.full(16807, -1, dtype=np.int64)
    remap[allowed_idx] = np.arange(len(allowed_idx))
    return allowed_idx, remap[eu], remap[ev]

def run_mask(mask_hex, fiber_idx, time_limit, out_label):
    mask_int = int(mask_hex, 16)
    allowed = np.zeros(16807, dtype=bool)
    m = mask_int
    while m:
        b = m & -m; allowed[b.bit_length()-1] = True; m ^= b
    n = int(allowed.sum())
    t0 = time.time()
    allowed_idx, eu, ev = build_edges(allowed)
    ne = len(eu)
    print(out_label, "n", n, "edges", ne, "build_s", round(time.time()-t0,1), flush=True)
    # constraint matrix: ne rows, 2 nnz each
    rows = np.concatenate([np.arange(ne), np.arange(ne)])
    cols = np.concatenate([eu, ev])
    data = np.ones(2*ne, dtype=np.float64)
    A = coo_matrix((data, (rows, cols)), shape=(ne, n)).tocsr()
    c = -np.ones(n)
    constraints = LinearConstraint(A, -np.inf*np.ones(ne), np.ones(ne))
    integrality = np.ones(n)
    bounds = Bounds(np.zeros(n), np.ones(n))
    res = milp(c=c, constraints=constraints, integrality=integrality, bounds=bounds,
               options={"time_limit": float(time_limit), "mip_rel_gap": 0.0, "disp": False})
    dt = time.time()-t0
    info = {"label": out_label, "allowed_bits": n, "edges": int(ne), "time_limit": time_limit,
            "elapsed_s": round(dt,2), "status": int(res.status), "message": str(res.message),
            "success": bool(res.success), "fun": (float(res.fun) if res.fun is not None else None),
            "mip_node_count": (int(res.mip_node_count) if getattr(res,'mip_node_count',None) is not None else None),
            "mip_gap": (float(res.mip_gap) if getattr(res,'mip_gap',None) is not None else None),
            "mip_dual_bound": (float(res.mip_dual_bound) if getattr(res,'mip_dual_bound',None) is not None else None)}
    if res.x is not None:
        sel = allowed_idx[res.x > 0.5]
        info["incumbent_size"] = int(len(sel))
        info["incumbent_indices"] = [int(i) for i in sel]
    else:
        info["incumbent_size"] = None
    print(out_label, "status", info["status"], "msg", info["message"][:80],
          "incumbent", info["incumbent_size"], "dual_bound", info["mip_dual_bound"], "gap", info["mip_gap"],
          "elapsed", info["elapsed_s"], flush=True)
    return info

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", default="first5")
    ap.add_argument("--time", type=float, default=100.0)
    args = ap.parse_args()
    with open(HERE / "outputs" / f"fiber_struct_{args.layer}.json") as fh:
        S = json.load(fh)
    allowed_hex = S["allowed_hex"]; classes = S["classes"]
    import collections
    groups = collections.defaultdict(list)
    for k, v in allowed_hex.items(): groups[int(v, 16)].append(k)
    out = []
    for gi, (m, cs) in enumerate(sorted(groups.items(), key=lambda kv: -kv[0].bit_count())[:3]):
        fib = len(classes[S["cls"][cs[0]]])
        info = run_mask(hex(m), None, args.time, f"{args.layer}_mask{gi}_bits{m.bit_count()}_fiber{fib}")
        info["cosets"] = len(cs)
        info["fiber_size"] = fib
        out.append(info)
        (HERE / "outputs" / f"local_milp_{args.layer}.json").write_text(json.dumps(out, indent=1))
    print("wrote local_milp output")
