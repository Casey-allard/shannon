#!/usr/bin/env python3
"""08_single_sweep.py -- exhaustive single-entry edit + column-shear sweep of
the current best ordered n21 code.

Moves (both exact-screened with near_bad_sets/column_replace_bad):
  single: K[i,j] += d for all i in 0..6, j in 0..20, d in 1..6 (882)
  shear : K[:,j] += a*K[:,k] for all j!=k, a in 1..6 (2520)
Every hitting candidate (rank 7) is exact-evaluated (MITM D + stats).
Promising candidates get C++ adjacent order descent and, if close to the best,
a wide descent; resulting order-optimised records are kept.
Writes outputs/queue/single_sweep.jsonl and outputs/single_sweep_results.json.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M  # noqa: E402
import n21_lib as L  # noqa: E402
import p74_search_util as SU  # noqa: E402


def extract_K(obj):
    if isinstance(obj, dict):
        if "K" in obj:
            return obj["K"]
        for k in ("best", "candidate"):
            if k in obj and isinstance(obj[k], dict):
                return extract_K(obj[k])
    raise SystemExit("no K")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=str(OUT / "best_overall.json"))
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--modes", default="both", choices=["single", "shear", "both"])
    ap.add_argument("--polish-thresh", type=float, default=0.0015)
    args = ap.parse_args()
    t0 = time.time(); deadline = t0 + args.seconds
    with open(args.candidate) as f:
        obj = json.load(f)
    K0 = np.array(extract_K(obj), dtype=np.int64) % 7
    rr = L.rref_mod7(K0)
    assert rr is not None
    K0, piv0 = rr
    best0 = M.eval_K(K0)
    best = best0
    print(f"[sweep] start K pivots {piv0} R_phi {best['R_phi']!r}", flush=True)
    E = L.near_bad_sets(K0)
    counts = {"proposals": 0, "infeasible": 0, "rank_fail": 0,
              "feasible": 0, "order_evals": 0, "improvements": 0}
    records = []
    qf = open(OUT / "queue" / "single_sweep.jsonl", "a")
    improved = []
    last_log = time.time()

    def process(K2, src):
        nonlocal best, last_log
        rr2 = L.rref_mod7(K2)
        if rr2 is None:
            counts["rank_fail"] += 1
            return
        R2, piv2 = rr2
        rec = M.eval_K(R2, check_hitting=True)
        if rec is None:
            counts["rank_fail"] += 1
            return
        counts["feasible"] += 1
        rec = dict(rec)
        rec["src"] = src
        records.append(rec)
        qf.write(json.dumps(L.compact(rec)) + "\n"); qf.flush()
        cand_best = rec
        if rec["R_phi"] < best["R_phi"] + args.polish_thresh and time.time() < deadline:
            D2, wt2 = M.buildD_fast(R2)
            fo2 = M.FastOrderEval(D2, wt2)
            p2, v2 = SU.adj_descent(fo2, list(range(21)), tol=1e-13,
                                    max_sweeps=25, counts=counts)
            if rec["R_phi"] < best["R_phi"] + 4e-4:
                p2, v2 = SU.wide_descent(fo2, p2, tol=1e-13, max_sweeps=3, counts=counts)
            if v2 < rec["R_phi"] - 1e-12:
                recc = M.order_record(R2, p2)
                if recc is not None and recc["R_phi"] < rec["R_phi"] - 1e-12:
                    recc = dict(recc); recc["src"] = src + ":order"
                    records.append(recc)
                    qf.write(json.dumps(L.compact(recc)) + "\n"); qf.flush()
                    cand_best = recc
                    improved.append(recc)
                    counts["improvements"] += 1
                    if recc["R_phi"] < best["R_phi"] - 1e-12:
                        best = recc
                        print(f"[sweep] *** NEW BEST *** {best['R_phi']!r} "
                              f"R2 {best['R2']!r} D {best['D']} piv {best['pivots']} from {src}", flush=True)
        if cand_best["R_phi"] < best["R_phi"] - 1e-12:
            best = cand_best
            print(f"[sweep] *** NEW BEST *** {best['R_phi']!r} R2 {best['R2']!r} "
                  f"D {best['D']} piv {best['pivots']} from {src}", flush=True)
        if time.time() - last_log > 20:
            last_log = time.time()
            print(f"[sweep] {time.strftime('%H:%M:%S')} counts {counts} "
                  f"best {best['R_phi']!r} elapsed {time.time()-t0:.1f}", flush=True)

    modes = ["single", "shear"] if args.modes == "both" else [args.modes]
    if "single" in modes:
        for j in range(21):
            for i in range(7):
                for d in range(1, 7):
                    if time.time() >= deadline:
                        break
                    counts["proposals"] += 1
                    v = np.zeros(7, dtype=np.int64); v[i] = d
                    if L.column_replace_bad(E[j], v) != 0:
                        counts["infeasible"] += 1
                        continue
                    K2 = K0.copy(); K2[i, j] = (K2[i, j] + d) % 7
                    process(K2, f"single i={i} j={j} d={d}")
                if time.time() >= deadline: break
            if time.time() >= deadline: break
        print(f"[sweep] single done counts {counts}", flush=True)
    if "shear" in modes and time.time() < deadline:
        for j in range(21):
            for k in range(21):
                if j == k:
                    continue
                for a in range(1, 7):
                    if time.time() >= deadline:
                        break
                    counts["proposals"] += 1
                    v = (a * K0[:, k]) % 7
                    if L.column_replace_bad(E[j], v) != 0:
                        counts["infeasible"] += 1
                        continue
                    K2 = K0.copy(); K2[:, j] = (K2[:, j] + a * K0[:, k]) % 7
                    process(K2, f"shear j={j} k={k} a={a}")
                if time.time() >= deadline: break
            if time.time() >= deadline: break
        print(f"[sweep] shear done counts {counts}", flush=True)
    qf.close()
    records.sort(key=lambda r: r["R_phi"])
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "candidate_input": args.candidate,
           "base_R_phi": best0["R_phi"],
           "modes": modes,
           "counts": counts,
           "complete": bool(time.time() < deadline or
                            ("shear" in modes and counts["proposals"] >= 882 + 2520) or
                            ("single" in modes and args.modes == "single" and counts["proposals"] >= 882)),
           "elapsed_sec": round(time.time() - t0, 2),
           "best": L.compact(best),
           "n_improved": len(improved),
           "improved": [L.compact(r) for r in sorted(improved, key=lambda r: r["R_phi"])[:40]],
           "top": [L.compact(r) for r in records[:80]]}
    with open(OUT / "single_sweep_results.json", "w") as f:
        json.dump(out, f)
    print(f"[sweep] DONE counts {counts} best {best['R_phi']!r} elapsed {out['elapsed_sec']}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
