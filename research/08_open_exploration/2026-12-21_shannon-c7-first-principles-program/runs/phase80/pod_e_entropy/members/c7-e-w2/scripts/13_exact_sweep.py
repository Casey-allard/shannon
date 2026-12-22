#!/usr/bin/env python3
"""13_exact_sweep.py -- fast exact single-entry-edit + column-shear sweep
(no order polish unless a strict R_phi improvement is found). Independent of
08_single_sweep's slow polish path; screens with exact column_replace_bad
predictor and evaluates every feasible candidate with M.eval_K (rank7 RREF,
staged hitting, MITM D, stats).

Usage: python -B -W error scripts/13_exact_sweep.py --mode both --jrange 0:21 --tag all
Writes outputs/sweep13_<tag>.json and appends outputs/queue/sweep13_<tag>.jsonl.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M, n21_lib as L, p74_search_util as SU

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="both", choices=["single", "shear", "both"])
    ap.add_argument("--jrange", default="0:21")
    ap.add_argument("--tag", default="all")
    ap.add_argument("--candidate", default=str(OUT / "00_baseline_D7721.json"))
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--polish", action="store_true")
    args = ap.parse_args()
    j0, j1 = [int(x) for x in args.jrange.split(":")]
    t0 = time.time(); deadline = t0 + args.seconds
    with open(args.candidate) as f: obj = json.load(f)
    K0 = np.array(obj["K"] if isinstance(obj, dict) and "K" in obj else obj, dtype=np.int64) % 7
    rr = L.rref_mod7(K0); assert rr is not None; K0, piv0 = rr
    M.install_fast_buildD()
    base = M.eval_K(K0)
    E = L.near_bad_sets(K0)
    counts = {"proposals": 0, "infeasible": 0, "rank_fail": 0, "feasible": 0,
              "order_evals": 0, "improvements": 0}
    best = base; improved = []; records = []
    qf = open(OUT / "queue" / f"sweep13_{args.tag}.jsonl", "a")
    last_log = time.time()
    def process(K2, src):
        nonlocal best, last_log
        rr2 = L.rref_mod7(K2)
        if rr2 is None: counts["rank_fail"] += 1; return
        R2, piv2 = rr2
        rec = M.eval_K(R2, check_hitting=True)
        if rec is None: counts["rank_fail"] += 1; return
        counts["feasible"] += 1
        rec = dict(rec); rec["src"] = src
        qf.write(json.dumps(L.compact(rec)) + "\n"); qf.flush()
        records.append(rec)
        if rec["R_phi"] < best["R_phi"] - 1e-13:
            # strict float improvement: exact order polish if requested
            if args.polish:
                D2, wt2 = M.buildD_fast(R2)
                fo2 = M.FastOrderEval(D2, wt2)
                p2, v2 = SU.wide_descent(fo2, list(range(21)), tol=1e-13, max_sweeps=3, counts=counts)
                if v2 < rec["R_phi"] - 1e-13:
                    recc = M.order_record(R2, p2)
                    if recc is not None and recc["R_phi"] < rec["R_phi"] - 1e-13:
                        recc = dict(recc); recc["src"] = src + ":order"
                        qf.write(json.dumps(L.compact(recc)) + "\n"); qf.flush()
                        records.append(recc); improved.append(recc)
                        if recc["R_phi"] < best["R_phi"] - 1e-13: best = recc
            improved.append(rec)
            if rec["R_phi"] < best["R_phi"] - 1e-13:
                best = rec
                print(f"[s13:{args.tag}] *** NEW BEST *** {best['R_phi']!r} D {best['D']} piv {best.get('pivots')} from {src}", flush=True)
        if time.time() - last_log > 20:
            last_log = time.time()
            print(f"[s13:{args.tag}] {time.strftime('%H:%M:%S')} counts={counts} best={best['R_phi']!r} elapsed={time.time()-t0:.1f}", flush=True)
    modes = ["single", "shear"] if args.mode == "both" else [args.mode]
    done = {}
    if "single" in modes:
        c0 = counts["proposals"]
        for j in range(j0, j1):
            if time.time() >= deadline: break
            for i in range(7):
                for d in range(1, 7):
                    if time.time() >= deadline: break
                    counts["proposals"] += 1
                    v = np.zeros(7, dtype=np.int64); v[i] = d
                    if L.column_replace_bad(E[j], v) != 0:
                        counts["infeasible"] += 1; continue
                    K2 = K0.copy(); K2[i, j] = (K2[i, j] + d) % 7
                    process(K2, f"single i={i} j={j} d={d}")
        done["single_proposals"] = counts["proposals"] - c0
    if "shear" in modes and time.time() < deadline:
        c0 = counts["proposals"]
        for j in range(j0, j1):
            if time.time() >= deadline: break
            for k in range(21):
                if j == k: continue
                for a in range(1, 7):
                    if time.time() >= deadline: break
                    counts["proposals"] += 1
                    v = (a * K0[:, k]) % 7
                    if L.column_replace_bad(E[j], v) != 0:
                        counts["infeasible"] += 1; continue
                    K2 = K0.copy(); K2[:, j] = (K2[:, j] + a * K0[:, k]) % 7
                    process(K2, f"shear j={j} k={k} a={a}")
        done["shear_proposals"] = counts["proposals"] - c0
    qf.close()
    records.sort(key=lambda r: r["R_phi"])
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "tag": args.tag,
           "mode": args.mode, "jrange": args.jrange, "base_R_phi": base["R_phi"],
           "counts": counts, "done": done, "best": L.compact(best),
           "n_improved": len(improved), "elapsed_sec": round(time.time()-t0, 2),
           "top": [L.compact(r) for r in records[:30]]}
    with open(OUT / f"sweep13_{args.tag}.json", "w") as f: json.dump(out, f, indent=1)
    print(f"[s13:{args.tag}] DONE counts={counts} best={best['R_phi']!r} improved={len(improved)} elapsed={out['elapsed_sec']}s", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
