#!/usr/bin/env python3
"""09_colfull.py -- exhaustive feasible single-column replacement enumeration
for selected columns of the current best ordered n21 code.

Uses the CORRECTED feasible structure (allowed nonzero value of a.v is
1 if cj==3 else 6 for cj==4) and enumerates every nonzero feasible v in F7^7
for the columns given by --cols (or all columns with total <= --cap).
Each candidate K[:,j] += v is exact-evaluated (RREF rank7, staged hitting,
MITM D, stats); candidates close to the best get C++ adjacent/wide order
polish.  Writes outputs/queue/colfull_<tag>.jsonl and
outputs/colfull_<tag>.json.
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
import p76_lib as M  # noqa: E402
import n21_lib as L  # noqa: E402
import p74_search_util as SU  # noqa: E402
import search_util as U  # noqa: E402


def _rank(Mx):
    Mx = np.array(Mx, dtype=np.int64) % 7; nr, nc = Mx.shape; r = 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if Mx[i, c] % 7:
                p = i; break
        if p is None: continue
        if p != r: Mx[[r, p]] = Mx[[p, r]]
        inv = pow(int(Mx[r, c]), 5, 7); Mx[r] = (Mx[r] * inv) % 7
        for i in range(nr):
            if i != r and Mx[i, c] % 7:
                Mx[i] = (Mx[i] - int(Mx[i, c]) * Mx[r]) % 7
        r += 1
        if r == nr: break
    return r


def feasible_structure_fixed(A, cj):
    """Corrected solution structure of {v: a.v in {0, 3-cj, 4-cj} mod7}."""
    A = np.asarray(A, dtype=np.int64) % 7; cj = np.asarray(cj, dtype=np.int64)
    m = len(A)
    if m == 0:
        return {"r": 0, "B": np.zeros((0, 7), dtype=np.int64),
                "R": np.zeros((0, 7), dtype=np.int64),
                "pb": (), "inv": np.zeros((0, 0), dtype=np.int64),
                "Y": [np.zeros(0, dtype=np.int64)], "free": list(range(7)),
                "sel": [], "bval": np.zeros(0, dtype=np.int64)}
    B = []; sel = []
    for idx in range(m):
        if not B:
            if np.any(A[idx]):
                B.append(A[idx].copy()); sel.append(idx)
        else:
            cand = np.vstack([np.array(B), A[idx][None, :]])
            if _rank(cand) > len(B):
                B.append(A[idx].copy()); sel.append(idx)
    B = np.array(B, dtype=np.int64); r = len(B)
    R, pb = L.rref_mod7(B); pb = tuple(int(x) for x in pb)
    Bp = B[:, list(pb)] % 7
    inv = U.mat_inv_mod7(Bp)
    C = (A[:, list(pb)] @ inv) % 7
    assert np.array_equal((C @ B) % 7, A)
    bval = np.where(cj == 3, 1, 6).astype(np.int64)
    Y = []
    for mask in range(1 << r):
        y = np.zeros(r, dtype=np.int64)
        for t in range(r):
            if (mask >> t) & 1:
                y[t] = bval[sel[t]]
        vals = (C @ y) % 7
        ok = np.all((vals == 0) | (vals == bval))
        if ok and not any(np.array_equal(y, yy) for yy in Y):
            Y.append(y)
    free = [k for k in range(7) if k not in pb]
    return {"r": r, "B": B, "R": R, "pb": pb, "inv": inv, "Y": Y,
            "free": free, "sel": sel, "bval": bval}


def enumerate_solutions(st):
    r = st["r"]; Y = st["Y"]; free = st["free"]; R = st["R"]; pb = st["pb"]
    inv = st["inv"]
    if r == 0:
        for t in range(1, 7 ** 7):
            yield t
        return
    nfree = 7 - r
    per_y = 7 ** nfree
    total = len(Y) * per_y
    for t in range(1, total):
        y = Y[int(t // per_y)]
        z = t % per_y
        v = np.zeros(7, dtype=np.int64)
        for k, c in enumerate(free):
            v[c] = z % 7; z //= 7
        yv = (inv @ y) % 7
        if free:
            v[list(pb)] = (yv - (R[:, free] @ v[free])) % 7
        else:
            v[list(pb)] = yv % 7
        yield v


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
    ap.add_argument("--tag", required=True)
    ap.add_argument("--cols", default="")
    ap.add_argument("--cap", type=int, default=4000)
    ap.add_argument("--seconds", type=float, default=360.0)
    ap.add_argument("--polish-thresh", type=float, default=0.0012)
    ap.add_argument("--polish-above-thresh", type=float, default=0.0010)
    args = ap.parse_args()
    t0 = time.time(); deadline = t0 + args.seconds
    with open(args.candidate) as f:
        obj = json.load(f)
    K0 = np.array(extract_K(obj), dtype=np.int64) % 7
    rr = L.rref_mod7(K0)
    assert rr is not None
    K0, piv0 = rr
    best = M.eval_K(K0)
    print(f"[colfull:{args.tag}] start pivots {piv0} R_phi {best['R_phi']!r} cols={args.cols}", flush=True)
    E = L.near_bad_sets(K0)
    # decide columns
    totals = {}
    for j in range(21):
        st = feasible_structure_fixed(E[j]["A"], E[j]["cj"])
        totals[j] = (len(st["Y"]) * (7 ** (7 - st["r"])) - 1, st)
    if args.cols.strip():
        cols = [int(x) for x in args.cols.split(",") if x.strip() != ""]
    else:
        cols = [j for j in range(21) if totals[j][0] <= args.cap]
        cols.sort(key=lambda j: totals[j][0])
    print(f"[colfull:{args.tag}] selected cols {[(j, totals[j][0]) for j in cols]}", flush=True)
    counts = {"proposals": 0, "feasible": 0, "rank_fail": 0, "order_evals": 0,
              "improvements": 0}
    records = []
    improved = []
    done = {}
    qf = open(OUT / "queue" / f"colfull_{args.tag}.jsonl", "a")
    last_log = time.time()
    for j in cols:
        if time.time() >= deadline:
            break
        st = totals[j][1]
        nj = 0
        for v in enumerate_solutions(st):
            if time.time() >= deadline:
                break
            if not np.any(v):
                continue
            counts["proposals"] += 1; nj += 1
            K2 = K0.copy(); K2[:, j] = (K2[:, j] + v) % 7
            rr2 = L.rref_mod7(K2)
            if rr2 is None:
                counts["rank_fail"] += 1; continue
            R2, piv2 = rr2
            rec = M.eval_K(R2, check_hitting=True)
            if rec is None:
                counts["rank_fail"] += 1; continue
            counts["feasible"] += 1
            rec = dict(rec); rec["src"] = f"colfull j={j} v={list(map(int,v))}"
            records.append(rec)
            qf.write(json.dumps(L.compact(rec)) + "\n"); qf.flush()
            if rec["R_phi"] < best["R_phi"] + args.polish_thresh and time.time() < deadline:
                D2, wt2 = M.buildD_fast(R2)
                fo2 = M.FastOrderEval(D2, wt2)
                p2, v2 = SU.adj_descent(fo2, list(range(21)), tol=1e-13,
                                        max_sweeps=25, counts=counts)
                if rec["R_phi"] < best["R_phi"] + args.polish_above_thresh:
                    p2, v2 = SU.wide_descent(fo2, p2, tol=1e-13, max_sweeps=3, counts=counts)
                if v2 < rec["R_phi"] - 1e-12:
                    recc = M.order_record(R2, p2)
                    if recc is not None and recc["R_phi"] < rec["R_phi"] - 1e-12:
                        recc = dict(recc); recc["src"] = rec["src"] + ":order"
                        records.append(recc)
                        qf.write(json.dumps(L.compact(recc)) + "\n"); qf.flush()
                        improved.append(recc)
                        counts["improvements"] += 1
                        if recc["R_phi"] < best["R_phi"] - 1e-12:
                            best = recc
                            print(f"[colfull:{args.tag}] *** NEW BEST *** {best['R_phi']!r} "
                                  f"R2 {best['R2']!r} D {best['D']} piv {best['pivots']} from j={j}", flush=True)
            if rec["R_phi"] < best["R_phi"] - 1e-12:
                best = rec
                print(f"[colfull:{args.tag}] *** NEW BEST *** {best['R_phi']!r} R2 {best['R2']!r} "
                      f"D {best['D']} piv {best['pivots']} from j={j}", flush=True)
            if time.time() - last_log > 20:
                last_log = time.time()
                print(f"[colfull:{args.tag}] {time.strftime('%H:%M:%S')} j={j} nj={nj} "
                      f"counts={counts} best={best['R_phi']!r} elapsed={time.time()-t0:.1f}", flush=True)
        done[str(j)] = {"total": totals[j][0], "tested": nj,
                        "complete": nj == totals[j][0]}
        print(f"[colfull:{args.tag}] col {j} done tested {nj}/{totals[j][0]} counts {counts}", flush=True)
    qf.close()
    records.sort(key=lambda r: r["R_phi"])
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "tag": args.tag,
           "base_R_phi": best["R_phi"], "selected_cols": cols,
           "coverage": done, "counts": counts,
           "elapsed_sec": round(time.time() - t0, 2),
           "best": L.compact(best), "n_improved": len(improved),
           "improved": [L.compact(r) for r in sorted(improved, key=lambda r: r["R_phi"])[:40]],
           "top": [L.compact(r) for r in records[:60]]}
    with open(OUT / f"colfull_{args.tag}.json", "w") as f:
        json.dump(out, f)
    print(f"[colfull:{args.tag}] DONE counts {counts} best {best['R_phi']!r} elapsed {out['elapsed_sec']}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
