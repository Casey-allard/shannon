#!/usr/bin/env python3
"""Phase82 c7-e-w1 exhaustive feasible single-column replacement sweep.

Given base rank8 hitting K24, compute E[j] = coefficient rows whose only
{3,4}-hits are at column j.  Replacing column j by K[:,j]+v preserves hitting
iff a.v in {0,1} (cj=3) or {0,6} (cj=4) for every a in E[j].  The solution set
is an affine-subspace union enumerated exactly by feasible_column_structure.
Every nonzero feasible v is evaluated: RREF rank8, MITM D (may change freely),
fast prefix-trie stats.  Deterministic sharding allows multi-worker sweep.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default="")
    ap.add_argument("--cols", default="4,9,12,15,8,13,7")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--tag", default="enum")
    ap.add_argument("--outdir", default="")
    ap.add_argument("--log-every", type=float, default=20.0)
    args = ap.parse_args()
    t0 = time.time(); deadline = t0 + args.seconds
    outdir = Path(args.outdir) if args.outdir else HERE.parent / "outputs" / "enum"
    outdir.mkdir(parents=True, exist_ok=True)
    if args.candidate:
        with open(args.candidate) as f:
            obj = json.load(f)
        K = np.array(obj.get("K", obj.get("K_rows")), dtype=np.int64) % 7
    else:
        K = L.K24.copy()
    rr = L.rref_mod7(K)
    assert rr is not None
    K, piv = rr
    bad, E = L.hit_tables(K)
    assert bad == 0, bad
    base_D, base_wt = L.buildD(K)
    base_st = L.stats_fast(base_D, base_wt, 24)
    base_R = base_st["R_phi"]
    cols = [int(x) for x in args.cols.split(",") if x.strip() != ""]
    print(f"[enum:{args.tag}:{args.shard}/{args.nshards}] base Rphi {base_R!r} D {len(base_D)} piv {piv} cols {cols}", flush=True)
    qf = (outdir / f"records_{args.tag}_s{args.shard}.jsonl").open("w")
    statef = outdir / f"state_{args.tag}_s{args.shard}.json"
    impf = outdir / f"improvements_{args.tag}_s{args.shard}.jsonl"
    counts = {"proposals": 0, "rank_ok": 0, "evals": 0, "skipped_zero": 0,
              "skipped_dup": 0, "improvements": 0, "worse": 0, "tie": 0}
    seen = set()
    base_key = K.astype(np.int64).tobytes()
    seen.add(base_key)
    top = []
    per_col = {}
    gidx = 0
    tlast = time.time(); tck = time.time()
    best_R = base_R; best_rec = None
    for j in cols:
        st = L.feasible_column_structure(E[j], 8)
        ncol = 0
        Rmin, Rmax = 1e9, -1e9; Ds = set()
        for v, y in L.enum_feasible_columns(st, 8):
            if time.time() >= deadline:
                break
            idx = gidx; gidx += 1
            if idx % args.nshards != args.shard:
                continue
            if not np.any(v):
                counts["skipped_zero"] += 1
                continue
            counts["proposals"] += 1
            K2 = K.copy()
            K2[:, j] = (K2[:, j] + v) % 7
            rr2 = L.rref_mod7(K2)
            if rr2 is None:
                continue
            counts["rank_ok"] += 1
            R2, piv2 = rr2
            key = R2.astype(np.int64).tobytes()
            if key in seen:
                counts["skipped_dup"] += 1
                continue
            seen.add(key)
            D2, wt2 = L.buildD(R2)
            s = L.stats_fast(D2, wt2, 24)
            counts["evals"] += 1
            ncol += 1
            rv = s["R_phi"]
            Rmin = min(Rmin, rv); Rmax = max(Rmax, rv); Ds.add(len(D2))
            rec = {"j": j, "v": [int(x) for x in v], "R_phi": rv, "R2": s["R2"],
                   "R_J": s["R_J"], "R_full": s["R_full"], "D": int(len(D2)),
                   "pivots": [int(x) for x in piv2]}
            qf.write(json.dumps(rec) + "\n")
            if rv < base_R - 1e-12:
                counts["improvements"] += 1
                # exact hitting re-check (construction guarantees, verify anyway)
                hb = L.hit_bad_pivots(R2, piv2)
                rec2 = dict(rec); rec2["hit_bad"] = int(hb); rec2["K"] = R2.tolist()
                with open(impf, "a") as f:
                    f.write(json.dumps(rec2) + "\n")
                print(f"*** IMPROVEMENT? j={j} v={v.tolist()} Rphi={rv!r} D={len(D2)} hb={hb}", flush=True)
                if hb == 0 and rv < best_R:
                    best_R = rv; best_rec = rec2
            elif rv < base_R - 1e-14:
                counts["tie"] += 1
            else:
                counts["worse"] += 1
            top.append((rv, j, rec))
            if len(top) > 400:
                top.sort(key=lambda z: z[0])
                # keep the sort but prune duplicates by (j,v) never; trim worst beyond 400
                # retain all near-baseline entries; simple trim fine
                top = top[:400]
            if time.time() - tlast > args.log_every:
                tlast = time.time()
                print(f"[enum:{args.tag}:{args.shard}] t={time.time()-t0:.0f}s col={j} ncol={ncol} counts={counts} best_seen={min([z[0] for z in top],default=None)!r}", flush=True)
            if time.time() - tck > 10:
                tck = time.time()
                top.sort(key=lambda z: z[0])
                L.save_json(statef, {"tag": args.tag, "shard": args.shard, "nshards": args.nshards,
                                     "cols": cols, "counts": counts, "elapsed": round(time.time()-t0, 1),
                                     "base_R_phi": base_R, "best_R": best_R,
                                     "top10": [{"R_phi": z[0], "j": z[1], **{k: z[2][k] for k in ("v", "D", "R2", "R_J", "R_full", "pivots")}} for z in top[:10]]})
        per_col[str(j)] = {"evals": ncol, "Rmin": Rmin if ncol else None, "Rmax": Rmax if ncol else None, "Ds": sorted(Ds)}
        print(f"[enum:{args.tag}:{args.shard}] col {j} done evals {ncol} Rmin {Rmin if ncol else None} Rmax {Rmax if ncol else None} counts={counts}", flush=True)
        if time.time() >= deadline:
            break
    qf.close()
    top.sort(key=lambda z: z[0])
    out = {"tag": args.tag, "shard": args.shard, "nshards": args.nshards, "cols": cols,
           "base_R_phi": base_R, "base_D": len(base_D), "counts": counts,
           "elapsed": round(time.time()-t0, 2), "per_col": per_col,
           "best_R": best_R, "best": best_rec,
           "top20": [{"R_phi": z[0], "j": z[1], **{k: z[2][k] for k in ("v", "D", "R2", "R_J", "R_full", "pivots")}} for z in top[:20]]}
    L.save_json(outdir / f"summary_{args.tag}_s{args.shard}.json", out)
    print(f"[enum:{args.tag}:{args.shard}] DONE counts={counts} best_R={best_R!r} elapsed={out['elapsed']}", flush=True)

if __name__ == "__main__":
    main()
