"""HiGHS 1.16.1 MILP for max independent set in one allowed mask of a d10
witness fibre.  Exact integer bitmask model building; the MILP is float64.
Modes: --mode partial (only fiber vars fixed 1, like the round-1 fast proof),
--mode full (complete 0/1 vector), --mode none (no warm start).
"""
import json, sys, time, argparse, hashlib
import numpy as np
from pathlib import Path
import highspy
HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from r2_common import build_struct, ALL, enc

OFFS = np.array([[a,b,c,d,e] for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for d in (-1,0,1) for e in (-1,0,1)], dtype=np.int64)

def dec_all(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** (4-k))) % 7 for k in range(5)], axis=-1)

def build_edges(allowed_bool):
    allowed_idx = np.flatnonzero(allowed_bool)
    coords = dec_all(allowed_idx)
    eu = []; ev = []
    for off in OFFS:
        if tuple(off) == (0,0,0,0,0): continue
        nc = (coords + off) % 7
        # big-endian encode
        ni = np.zeros(len(coords), dtype=np.int64)
        for k in range(5): ni = ni * 7 + nc[:, k]
        mask = allowed_bool[ni]
        u = allowed_idx[mask]; v = ni[mask]
        sel = u < v
        eu.append(u[sel]); ev.append(v[sel])
    eu = np.concatenate(eu); ev = np.concatenate(ev)
    key = np.unique(eu.astype(np.int64) * 16807 + ev)
    eu = key // 16807; ev = key % 16807
    remap = np.full(16807, -1, dtype=np.int64)
    remap[allowed_idx] = np.arange(len(allowed_idx))
    return allowed_idx, remap[eu], remap[ev]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--bits", type=int, default=-1)
    ap.add_argument("--example", default="")
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--mode", default="partial", choices=["partial", "full", "none"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--warm-subset", type=int, default=-1)
    ap.add_argument("--warm-json", default="")
    args = ap.parse_args()
    raw = Path(args.witness).read_bytes(); doc = json.loads(raw)
    pts = [tuple(x) for x in doc["points"]]
    S = build_struct(pts)
    # choose mask
    if args.example:
        c0 = tuple(int(v) for v in args.example.strip().strip("()[]").replace(" ", "").split(","))
        target = S["allowed"][c0]
    else:
        cands = [(m, cs) for m, cs in S["groups"].items() if m.bit_count() == args.bits]
        assert len(cands) == 1, (len(cands), args.bits)
        target, cs = cands[0]; c0 = cs[0]
    bits = target.bit_count()
    fib = sorted(S["fibers"][c0])
    print(f"tag {args.tag} mask_bits {bits} example_coset {c0} fiber_size {len(fib)} cosets {len(S['groups'][target])} mode {args.mode}", flush=True)
    allowed = np.zeros(16807, dtype=bool); m = target
    while m:
        b = m & -m; allowed[b.bit_length()-1] = True; m ^= b
    t0 = time.time()
    allowed_idx, eu, ev = build_edges(allowed); ne = len(eu); n = len(allowed_idx)
    print("n", n, "edges", ne, "build_s", round(time.time()-t0,2), flush=True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", True)
    h.setOptionValue("time_limit", float(args.time))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("random_seed", 1)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger, dtype=np.uint8))
    starts = 2 * np.arange(ne, dtype=np.int32)
    indices = np.empty(2 * ne, dtype=np.int32); indices[0::2] = eu; indices[1::2] = ev
    h.addRows(ne, np.full(ne, -np.inf), np.ones(ne), 2 * ne, starts, indices, np.ones(2 * ne))
    fib_idx = np.array(sorted(enc(y) for y in fib), dtype=np.int64)
    pos = np.searchsorted(allowed_idx, fib_idx)
    assert np.all(allowed_idx[pos] == fib_idx)
    if args.mode == "partial":
        if args.warm_subset > 0:
            posw = pos[:args.warm_subset]; fibw = fib_idx[:args.warm_subset]
        else:
            posw = pos; fibw = fib_idx
        if args.warm_json:
            wj=json.loads(Path(args.warm_json).read_text()); wset=wj["set_indices"]
            wpos=np.searchsorted(allowed_idx,np.array(wset,dtype=np.int64))
            assert np.all(allowed_idx[wpos]==np.array(wset,dtype=np.int64))
            h.setSolution(len(wset),wpos.astype(np.int32),np.ones(len(wset)))
        else:
            h.setSolution(len(fibw), posw.astype(np.int32), np.ones(len(fibw)))
    elif args.mode == "full":
        full = np.zeros(n); full[pos] = 1.0
        h.setSolution(n, np.arange(n, dtype=np.int32), full)
    print("model built", round(time.time()-t0,2), "starting solve", flush=True)
    h.run()
    info = h.getInfo()
    sol = np.array(h.getSolution().col_value)
    sel = np.flatnonzero(sol > 0.5)
    out = {"tag": args.tag, "bits": bits, "n": n, "edges": int(ne), "mode": args.mode,
           "example_coset": list(c0), "fiber_size": len(fib), "cosets": len(S["groups"][target]),
           "model_status": str(h.getModelStatus()), "objective": float(h.getObjectiveValue()),
           "incumbent_size": int(len(sel)), "mip_dual_bound": float(info.mip_dual_bound),
           "mip_gap": float(info.mip_gap), "elapsed_s": round(time.time()-t0,2),
           "incumbent_indices": [int(allowed_idx[i]) for i in sel]}
    print("RESULTJSON " + json.dumps({k: v for k, v in out.items() if k != "incumbent_indices"}), flush=True)
    Path(args.out).write_text(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
