"""HiGHS 1.16.1 MILP on the three large allowed masks of the d10 seed fibre
decomposition.  Warm-starts with the seed's current fibre; searches for any
independent set strictly larger than the current fibre (MIP), and reports the
LP/MIP dual bound attained within the time limit.
Exact integer bitmask logic in local_milp.build_edges; HiGHS is float64 MIP.
"""
import json, sys, time, argparse, collections
import numpy as np
from pathlib import Path
import highspy

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from local_milp import build_edges

def enc(x):
    r = 0
    for v in x: r = r * 7 + v
    return r

def run_mask(mask_int, fiber_pts, time_limit, label, warm=True):
    allowed = np.zeros(16807, dtype=bool)
    m = mask_int
    while m:
        b = m & -m; allowed[b.bit_length()-1] = True; m ^= b
    n = int(allowed.sum())
    t0 = time.time()
    allowed_idx, eu, ev = build_edges(allowed)
    ne = len(eu)
    print(label, "n", n, "edges", ne, "build_s", round(time.time()-t0, 1), flush=True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", True)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("random_seed", 1)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger, dtype=np.uint8))
    starts = (2 * np.arange(ne, dtype=np.int32))
    indices = np.empty(2 * ne, dtype=np.int32)
    indices[0::2] = eu; indices[1::2] = ev
    values = np.ones(2 * ne)
    h.addRows(ne, np.full(ne, -np.inf), np.ones(ne), 2 * ne, starts, indices, values)
    # warm start from the seed fibre (all its points are in allowed)
    fib = np.array(sorted(enc(y) for y in fiber_pts), dtype=np.int64)
    pos = np.searchsorted(allowed_idx, fib)
    assert np.all(allowed_idx[pos] == fib)
    full = np.zeros(n, dtype=np.float64)
    full[pos] = 1.0
    if warm:
        h.setSolution(n, np.arange(n, dtype=np.int32), full)
    print(label, "warm start size", len(fib), "model build s", round(time.time()-t0, 1), flush=True)
    h.run()
    dt = time.time() - t0
    st = h.getModelStatus()
    info = h.getInfo()
    sol = h.getSolution().col_value
    sel = np.flatnonzero(np.array(sol) > 0.5)
    size = int(len(sel))
    out = {"label": label, "allowed_bits": n, "edges": int(ne), "time_limit": time_limit,
           "elapsed_s": round(dt, 2), "model_status": str(st),
           "status_num": int(st), "incumbent_size": size,
           "incumbent_global_enc": [int(allowed_idx[i]) for i in sel],
           "mip_dual_bound": float(info.mip_dual_bound),
           "mip_gap": float(info.mip_gap),
           "mip_node_count": int(info.mip_node_count),
           "primal_solution_status": str(h.getPrimalSolutionStatus())}
    print("RESULT", json.dumps({k: v for k, v in out.items() if k != "incumbent_global_enc"}), flush=True)
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", default="first5")
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--only", type=int, default=-1)
    ap.add_argument("--no-warm", action="store_true")
    args = ap.parse_args()
    with open(HERE / "outputs" / f"fiber_struct_{args.layer}.json") as fh:
        S = json.load(fh)
    allowed_hex = S["allowed_hex"]; classes = [[tuple(y) for y in cl] for cl in S["classes"]]
    groups = collections.defaultdict(list)
    for k, v in allowed_hex.items(): groups[int(v, 16)].append(k)
    def tk(s):
        s = s.strip()
        if s.startswith("["): s = "(" + s[1:-1] + ")"
        return tuple(int(x) for x in s.strip("()").split(", "))
    out = []
    for gi, (m, cs) in enumerate(sorted(groups.items(), key=lambda kv: -kv[0].bit_count())[:3]):
        c0 = tk(cs[0]); cl = S["cls"][str(c0) if str(c0) in S["cls"] else str(list(c0))]
        fib = classes[cl]
        label = f"{args.layer}_mask{gi}_bits{m.bit_count()}_fiber{len(fib)}"
        if args.only >= 0 and gi != args.only:
            continue
        info = run_mask(m, fib, args.time, label, warm=not args.no_warm)
        info["cosets"] = len(cs); info["fiber_size"] = len(fib)
        out.append(info)
        (HERE / "outputs" / f"local_highs_{args.layer}.json").write_text(json.dumps(out, indent=1))
    print("done")
