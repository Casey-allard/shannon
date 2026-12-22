#!/usr/bin/env python3
"""10_sweep_small_cols.py -- exhaustive feasible single-column replacements
from the n27 baseline for the most constrained columns.

For every nonzero feasible v in the exact affine-union solution set of
column j, evaluate K' = (R with column j += v) re-RREF (rank9 required) and
exact D stats.  Deterministic.
"""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F
import p83lib as P

OUT = HERE.parent / "outputs"
BASE_K = None


def init_worker():
    global BASE_K
    BASE_K = np.array(L.K27, dtype=np.int64)


def worker(task):
    j, vl = task
    v = np.array(vl, dtype=np.int64)
    K2 = BASE_K.copy()
    K2[:, j] = (K2[:, j] + v) % 7
    rr = L.rref_mod7(K2)
    if rr is None:
        return {"j": int(j), "v": [int(x) for x in v], "rank_ok": False}
    R2, piv2 = rr
    try:
        sc = F.buildD_stats(R2, want_D=False)
    except Exception as ex:
        return {"j": int(j), "v": [int(x) for x in v], "rank_ok": True,
                "error": str(ex)}
    return {"j": int(j), "v": [int(x) for x in v], "rank_ok": True,
            "piv": [int(x) for x in piv2], "R_phi": float(sc["R_phi"]),
            "R2": float(sc["R2"]), "R_J": float(sc["R_J"]),
            "R_full": float(sc["R_full"]), "D": int(sc["D_size"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cols", default="12,4,9,15,8,13")
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--tag", default="sweep")
    args = ap.parse_args()
    t0 = time.time()
    cols = [int(x) for x in args.cols.split(",")]
    outdir = OUT / "enum"; outdir.mkdir(parents=True, exist_ok=True)
    print("[sweep] building baseline E tables / feasible structures", flush=True)
    R0, piv0 = L.rref_mod7(L.K27)
    bad, E, meta = L.hit_tables_restricted(R0, piv0)
    assert bad == 0
    tasks = []
    col_info = {}
    for j in cols:
        st = L.feasible_column_structure(E[j], 9)
        vs = []
        for v, y in L.enum_feasible_columns(st, 9):
            if np.any(v):
                vs.append([int(x) for x in v])
        col_info[j] = {"E_size": int(len(E[j]["A"])), "total": int(st["total"]),
                       "nonzero": len(vs), "Y": len(st["Y"]), "basis_r": st["r"]}
        tasks.extend([(j, v) for v in vs])
        print(f"[sweep] col {j}: E={len(E[j]['A'])} total={st['total']} nonzero={len(vs)}", flush=True)
    total = len(tasks)
    L.save_json(outdir / f"{args.tag}_plan.json",
                {"cols": cols, "col_info": col_info, "total": total})
    print(f"[sweep] {total} candidates, {args.workers} workers", flush=True)
    qf = (outdir / f"queue_{args.tag}.jsonl").open("w")
    base_R = None
    top = []
    counts = {"done": 0, "rank_fail": 0, "errors": 0}
    tlast = time.time()
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers, initializer=init_worker) as pool:
        for rec in pool.imap_unordered(worker, tasks, chunksize=4):
            qf.write(json.dumps(rec) + "\n")
            counts["done"] += 1
            if not rec.get("rank_ok"):
                counts["rank_fail"] += 1
            elif "error" in rec:
                counts["errors"] += 1
            else:
                top.append(rec)
                if len(top) > 400:
                    top.sort(key=lambda z: z["R_phi"]); top = top[:200]
                if time.time() - tlast > 10:
                    tlast = time.time()
                    print(f"[sweep] {counts['done']}/{total} t={time.time()-t0:.1f}s "
                          f"best={min((r['R_phi'] for r in top), default=None)}", flush=True)
    qf.close()
    top.sort(key=lambda z: z["R_phi"])
    # reconstruct full K rows for top 40
    import os
    os.makedirs(OUT / "candidates", exist_ok=True)
    out_top = []
    for rec in top[:40]:
        K2 = np.array(L.K27, dtype=np.int64)
        K2[:, rec["j"]] = (K2[:, rec["j"]] + np.array(rec["v"], dtype=np.int64)) % 7
        rr = L.rref_mod7(K2)
        R2, piv2 = rr
        sc = F.buildD_stats(R2, want_D=False)
        full = {"K_rows": R2.tolist(), "pivots": [int(x) for x in piv2],
                "stats": {k: float(sc[k]) for k in ("R_phi", "R2", "R_J", "R_full")},
                "D": int(sc["D_size"]), "source": f"enum_sweep j={rec['j']} v={rec['v']}"}
        out_top.append(full)
    summary = {"tag": args.tag, "cols": cols, "col_info": col_info,
               "total_tasks": total, "counts": counts,
               "elapsed_seconds": round(time.time() - t0, 1),
               "top20": top[:20], "best": top[0] if top else None,
               "top40_full_saved": len(out_top)}
    L.save_json(OUT / f"10_{args.tag}_summary.json", summary)
    L.save_json(OUT / "candidates" / f"{args.tag}_top40.json", out_top)
    print(f"[sweep] DONE total={total} counts={counts} elapsed={summary['elapsed_seconds']}s "
          f"best={top[0]['R_phi'] if top else None} D={top[0]['D'] if top else None}", flush=True)


if __name__ == "__main__":
    main()
