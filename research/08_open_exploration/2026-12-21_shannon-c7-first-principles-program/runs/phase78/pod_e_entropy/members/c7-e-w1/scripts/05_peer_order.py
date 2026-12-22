#!/usr/bin/env python3
"""05_peer_order.py -- coordinate-order optimisation of peer/own candidate
codes (polled w1 + pod_s + own structural archive).

For each distinct candidate with exact natural R_phi below --threshold, run
C++ FastOrderEval adjacent descent -> full wide descent (210 swaps + 420
insertions + reversals) -> multi-start ILS kicks with adjacent/wide polish.
Every improved order is converted to a canonical exact record
(M.order_record -> RREF -> exact stats) and written to
outputs/queue/peer_order.jsonl.

Writes outputs/peer_order_results.json.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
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

BASELINE = M.BASE_RPHI


def rand_kick(rng, o, k):
    n = len(o); oo = list(o)
    for _ in range(k):
        mode = int(rng.integers(0, 5))
        if mode == 0:
            a = int(rng.integers(0, n - 1)); oo[a], oo[a + 1] = oo[a + 1], oo[a]
        elif mode == 1:
            a, b = rng.choice(n, 2, replace=False); oo[int(a)], oo[int(b)] = oo[int(b)], oo[int(a)]
        elif mode == 2:
            a = int(rng.integers(0, n)); b = int(rng.integers(0, n))
            x = oo.pop(a); oo.insert(b, x)
        elif mode == 3:
            a = int(rng.integers(0, n - 1)); b = int(rng.integers(a + 1, n))
            oo[a:b + 1] = oo[a:b + 1][::-1]
        else:
            pts = sorted(rng.choice(np.arange(1, n), 3, replace=False).tolist())
            a, b, c = pts
            oo = oo[:a] + oo[c:] + oo[b:c] + oo[a:b]
    return oo


def load_candidates():
    out = []
    for fp in [OUT / "peer_poll/top_candidates.json", OUT / "top_candidates.json"]:
        if fp.exists():
            try:
                with open(fp) as f:
                    d = json.load(f)
            except Exception:
                continue
            for r in d.get("top", []):
                if "K" in r:
                    out.append(r)
    for fp in sorted(glob.glob(str(OUT / "peer_poll/candidates.jsonl"))):
        try:
            with open(fp) as _f:
                lines = _f.readlines()
            for ln in lines:
                try:
                    r = json.loads(ln)
                    if "K" in r:
                        out.append(r)
                except Exception:
                    pass
        except Exception:
            pass
    bp = OUT / "peer_poll/best_peer_candidate.json"
    if bp.exists():
        try:
            with open(bp) as f:
                d = json.load(f)
            if d.get("best"):
                out.append(d["best"])
        except Exception:
            pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threshold", type=float, default=0.9615)
    ap.add_argument("--per-cand-seconds", type=float, default=4.0)
    ap.add_argument("--max-cands", type=int, default=40)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--seed", type=int, default=76123)
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.seconds
    rng = np.random.default_rng(args.seed)
    raw = load_candidates()
    uniq = {}
    for r in raw:
        try:
            K = np.array(r["K"], dtype=np.int64) % 7
        except Exception:
            continue
        if K.shape != (7, 21):
            continue
        rr = L.rref_mod7(K)
        if rr is None:
            continue
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        rep = r.get("R_phi", r.get("reported_R_phi", None))
        if key not in uniq:
            uniq[key] = (float(rep) if isinstance(rep, (int, float)) else 1e9, K)
    cands = sorted(uniq.values(), key=lambda z: z[0])
    cands = [c for c in cands if c[0] < args.threshold][:args.max_cands]
    print(f"[peer_order] {len(uniq)} unique candidates, processing {len(cands)} "
          f"below {args.threshold}, per={args.per_cand_seconds}s", flush=True)
    records = []
    best = None
    processed = 0
    for idx, (rep, K) in enumerate(cands):
        if time.time() >= deadline:
            break
        rec0 = M.eval_K(K, check_hitting=True)
        if rec0 is None:
            continue
        R0 = np.array(rec0["K"], dtype=np.int64)
        D, wt = M.buildD_fast(R0)
        fo = M.FastOrderEval(D, wt)
        cand_deadline = min(deadline, time.time() + args.per_cand_seconds)
        counts = {"order_evals": 0}
        p, v = SU.adj_descent(fo, list(range(21)), tol=1e-13, max_sweeps=40, counts=counts)
        p, v = SU.wide_descent(fo, p, tol=1e-13, max_sweeps=4, counts=counts)
        bv = v; bp = list(p)
        # ILS kicks while budget remains
        kicks = 0
        while time.time() < cand_deadline:
            kicks += 1
            oo = rand_kick(rng, bp, int(rng.choice([2, 3, 4, 6, 8])))
            vv = fo.rphi(oo); counts["order_evals"] += 1
            if vv < bv + 0.004:
                oo, vv = SU.adj_descent(fo, oo, tol=1e-13, max_sweeps=12, counts=counts)
                if vv < bv - 1e-13:
                    oo2, vv2 = SU.wide_descent(fo, oo, tol=1e-13, max_sweeps=2, counts=counts)
                    if vv2 < vv:
                        oo, vv = oo2, vv2
                if vv < bv - 1e-13:
                    bv, bp = vv, list(oo)
        processed += 1
        if bv < rec0["R_phi"] - 1e-12:
            rec = M.order_record(R0, bp)
            if rec is not None:
                rec = dict(rec)
                rec["src"] = f"peer_order from Rphi={rec0['R_phi']:.15f}"
                rec["parent_natural_R_phi"] = rec0["R_phi"]
                records.append(rec)
                with open(OUT / "queue" / "peer_order.jsonl", "a") as f:
                    f.write(json.dumps(L.compact(rec)) + "\n")
                if best is None or rec["R_phi"] < best["R_phi"]:
                    best = rec
                print(f"[peer_order] {idx} {rec0['R_phi']:.12f} -> {rec['R_phi']:.15f} "
                      f"(fast {bv:.15f}) R2 {rec['R2']:.12f} evals={counts['order_evals']} "
                      f"kicks={kicks}", flush=True)
        else:
            print(f"[peer_order] {idx} no gain {rec0['R_phi']:.12f} (fast best {bv:.12f}) "
                  f"evals={counts['order_evals']} kicks={kicks}", flush=True)
    records.sort(key=lambda r: r["R_phi"])
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "n_candidates_processed": processed,
           "n_improved": len(records),
           "best": L.compact(best) if best else None,
           "improved": [L.compact(r) for r in records],
           "elapsed_sec": round(time.time() - t0, 2)}
    with open(OUT / "peer_order_results.json", "w") as f:
        json.dump(out, f)
    print(f"[peer_order] DONE processed={processed} improved={len(records)} "
          f"best={best['R_phi'] if best else None} elapsed={out['elapsed_sec']}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
