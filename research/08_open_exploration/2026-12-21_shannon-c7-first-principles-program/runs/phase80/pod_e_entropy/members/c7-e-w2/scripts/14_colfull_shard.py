#!/usr/bin/env python3
"""14_colfull_shard.py -- sharded exhaustive feasible single-column
replacement enumeration for selected columns. Each shard evaluates solutions
t with (t-1) % n == k for --shard k/n. Same exact evaluator as 09_colfull
(RREF rank7, staged hitting, MITM D, stats); order polish only on strict
improvement (unless --polish-near given).

Usage: python -B -W error scripts/14_colfull_shard.py --tag cf0a --cols 0 --shard 0/3
Writes outputs/colfull_shard_<tag>.json and outputs/queue/colfull_<tag>.jsonl.
"""
from __future__ import annotations
import argparse, importlib.util, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M, n21_lib as L, p74_search_util as SU
_spec = importlib.util.spec_from_file_location("cf09", str(HERE / "09_colfull.py"))
cf = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cf)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=str(OUT / "00_baseline_D7721.json"))
    ap.add_argument("--tag", required=True)
    ap.add_argument("--cols", required=True)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--polish-near", type=float, default=0.0)
    ap.add_argument("--tstart", type=int, default=0)
    ap.add_argument("--tend", type=int, default=0)
    args = ap.parse_args()
    k_sh, n_sh = [int(x) for x in args.shard.split("/")]
    cols = [int(x) for x in args.cols.split(",") if x.strip() != ""]
    t0 = time.time(); deadline = t0 + args.seconds
    with open(args.candidate) as f: obj = json.load(f)
    K0 = np.array(cf.extract_K(obj), dtype=np.int64) % 7
    rr = L.rref_mod7(K0); assert rr is not None; K0, piv0 = rr
    M.install_fast_buildD()
    best = M.eval_K(K0); base_R = best["R_phi"]
    E = L.near_bad_sets(K0)
    counts = {"proposals": 0, "feasible": 0, "rank_fail": 0, "order_evals": 0,
              "improvements": 0, "skipped_other_shards": 0}
    improved = []; records = []
    qf = open(OUT / "queue" / f"colfull_{args.tag}.jsonl", "a")
    done = {}
    last_log = time.time()
    for j in cols:
        st = cf.feasible_structure_fixed(E[j]["A"], E[j]["cj"])
        total = len(st["Y"]) * (7 ** (7 - st["r"])) - 1
        t = 0; tested = 0; complete = True; shard_total = 0
        for v in cf.enumerate_solutions(st):
            if not np.any(v): continue
            t += 1
            if t <= args.tstart: continue
            if args.tend and t > args.tend: break
            if (t - 1) % n_sh != k_sh:
                counts["skipped_other_shards"] += 1; continue
            shard_total += 1
            if time.time() >= deadline:
                complete = False; break
            counts["proposals"] += 1; tested += 1
            K2 = K0.copy(); K2[:, j] = (K2[:, j] + v) % 7
            rr2 = L.rref_mod7(K2)
            if rr2 is None: counts["rank_fail"] += 1; continue
            R2, piv2 = rr2
            rec = M.eval_K(R2, check_hitting=True)
            if rec is None: counts["rank_fail"] += 1; continue
            counts["feasible"] += 1
            rec = dict(rec); rec["src"] = f"colfull13 j={j} v={list(map(int,v))} shard={k_sh}/{n_sh}"
            records.append(rec)
            qf.write(json.dumps(L.compact(rec)) + "\n"); qf.flush()
            if (rec["R_phi"] < base_R - 1e-13) or (args.polish_near > 0 and rec["R_phi"] < base_R + args.polish_near):
                D2, wt2 = M.buildD_fast(R2); fo2 = M.FastOrderEval(D2, wt2)
                p2, v2 = SU.adj_descent(fo2, list(range(21)), tol=1e-13, max_sweeps=25, counts=counts)
                if rec["R_phi"] < base_R - 1e-13:
                    p2, v2 = SU.wide_descent(fo2, p2, tol=1e-13, max_sweeps=3, counts=counts)
                if v2 < rec["R_phi"] - 1e-12:
                    recc = M.order_record(R2, p2)
                    if recc is not None and recc["R_phi"] < rec["R_phi"] - 1e-12:
                        recc = dict(recc); recc["src"] = rec["src"] + ":order"
                        qf.write(json.dumps(L.compact(recc)) + "\n"); qf.flush()
                        records.append(recc); improved.append(recc); counts["improvements"] += 1
                        if recc["R_phi"] < best["R_phi"] - 1e-13: best = recc
            if rec["R_phi"] < best["R_phi"] - 1e-13:
                best = rec; improved.append(rec)
                print(f"[cf13:{args.tag}] *** NEW BEST *** {best['R_phi']!r} R2 {best['R2']!r} D {best['D']} piv {best['pivots']} from j={j}", flush=True)
            if time.time() - last_log > 20:
                last_log = time.time()
                print(f"[cf13:{args.tag}] {time.strftime('%H:%M:%S')} j={j} t={t}/{total} counts={counts} best={best['R_phi']!r} elapsed={time.time()-t0:.1f}", flush=True)
        done[str(j)] = {"total": int(total), "shard_total": int(shard_total), "tested": int(tested),
                        "shard": f"{k_sh}/{n_sh}", "complete_shard": bool(complete)}
        print(f"[cf13:{args.tag}] col {j} shard {k_sh}/{n_sh} tested {tested}/{shard_total} complete={complete}", flush=True)
    qf.close()
    records.sort(key=lambda r: r["R_phi"])
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "tag": args.tag,
           "base_R_phi": base_R, "cols": cols, "shard": args.shard,
           "coverage": done, "counts": counts, "elapsed_sec": round(time.time()-t0, 2),
           "best": L.compact(best), "n_improved": len(improved),
           "improved": [L.compact(r) for r in sorted(improved, key=lambda r: r["R_phi"])[:20]],
           "top": [L.compact(r) for r in records[:30]]}
    with open(OUT / f"colfull_shard_{args.tag}.json", "w") as f: json.dump(out, f, indent=1)
    print(f"[cf13:{args.tag}] DONE counts={counts} best={best['R_phi']!r} elapsed={out['elapsed_sec']}s", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
