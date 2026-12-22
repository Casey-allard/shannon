#!/usr/bin/env python3
"""07_order_candidate.py -- deep coordinate-order optimization of one given
n21 candidate (e.g. a polled peer record), using the fast C++/Python exact
order evaluator.  Writes improved exact records to outputs/queue/<tag>.jsonl
and outputs/order_<tag>_best.json; checkpoint state to
outputs/states/state_<tag>.json."""
from __future__ import annotations
import argparse
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import p74_lib as M  # noqa: E402
import p74_search_util as SU  # noqa: E402


def extract(o):
    if isinstance(o, list):
        return o
    if "best" in o and isinstance(o["best"], dict):
        return extract(o["best"])
    if "candidate" in o and isinstance(o["candidate"], dict):
        return extract(o["candidate"])
    for key in ("K", "rows", "best_rows"):
        if key in o:
            return o[key]
    raise SystemExit("no K")


def full_descent(fo, perm, counts, deadline, max_steps=40):
    perm = list(perm)
    cur = fo.rphi(perm); counts["order_evals"] += 1
    for _ in range(max_steps):
        if time.time() >= deadline:
            break
        best_v = cur; best_q = None
        for i in range(21):
            for j in range(i + 1, 21):
                q = perm[:]; q[i], q[j] = q[j], q[i]
                v = fo.rphi(q); counts["order_evals"] += 1
                if v < best_v - 1e-13:
                    best_v = v; best_q = q
        if best_q is None:
            for i in range(21):
                for j in range(21):
                    if i == j:
                        continue
                    q = perm[:]; x = q.pop(i); q.insert(j, x)
                    v = fo.rphi(q); counts["order_evals"] += 1
                    if v < best_v - 1e-13:
                        best_v = v; best_q = q
        if best_q is None:
            break
        perm = best_q; cur = best_v
        counts["improvements"] += 1
    return perm, cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", required=True)
    args = ap.parse_args()
    M.install_fast_buildD()
    rng = np.random.default_rng(args.seed)
    K = np.array(extract(json.load(open(args.candidate))), dtype=np.int64) % 7
    rr = L.rref_mod7(K)
    K = rr[0]
    D, wt = M.buildD_fast(K)
    fo = M.FastOrderEval(D, wt)
    t0 = time.time(); deadline = t0 + args.seconds
    counts = {"order_evals": 0, "improvements": 0}
    best_perm = list(range(21))
    best_fast = fo.rphi(best_perm); counts["order_evals"] += 1
    queue = M.QueueWriter(args.tag)
    base_rec = M.eval_K(K)
    best_exact = base_rec
    log_path = OUT / "logs" / f"{args.tag}.log"
    def log(*a):
        s = f"[{time.strftime('%H:%M:%S')}][{args.tag}] " + " ".join(str(x) for x in a)
        print(s, flush=True)
        with open(log_path, "a") as f:
            f.write(s + "\n")
    log("START candidate", args.candidate, "D", len(D), "base_Rphi",
        repr(base_rec["R_phi"]), "fast", repr(best_fast))
    last_ck = time.time(); chains = 0
    try:
        while time.time() < deadline:
            chains += 1
            mode = rng.random()
            if mode < 0.45:
                # SA chain
                perm = list(best_perm) if rng.random() < 0.5 else rng.permutation(21).tolist()
                cur = fo.rphi(perm); counts["order_evals"] += 1
                bv = cur; bperm = perm[:]
                steps = int(rng.choice([1200, 2000, 3200, 4800]))
                T0 = float(rng.choice([0.001, 0.002, 0.004, 0.008, 0.016, 0.03]))
                for stp in range(steps):
                    if time.time() >= deadline:
                        break
                    q = SU.rand_move(rng, perm)
                    v = fo.rphi(q); counts["order_evals"] += 1
                    T = T0 * (1.0 - stp / max(1, steps)) + 1e-5
                    if v < cur or rng.random() < math.exp(-min((v - cur) / T, 60.0)):
                        perm = q; cur = v
                        if v < bv - 1e-13:
                            bv = v; bperm = q[:]
                if bv < best_fast - 1e-12:
                    p2, v2 = SU.adj_descent(fo, bperm, tol=1e-13, max_sweeps=80,
                                            counts=counts)
                    if v2 < bv:
                        bv, bperm = v2, p2
                    best_fast = bv; best_perm = list(bperm)
                    rec = M.order_record(K, best_perm)
                    if rec is not None:
                        queue.write(rec, args.tag + ":sa")
                        if rec["R_phi"] < best_exact["R_phi"] - 1e-15:
                            best_exact = L.compact(rec)
                            counts["improvements"] += 1
                            log("NEW BEST", repr(best_exact["R_phi"]),
                                "R2", repr(best_exact["R2"]), "D", best_exact["D"],
                                "fast", repr(best_fast), "perm", best_perm)
            elif mode < 0.8:
                # ILS full descent from kicked best or random permutation
                if rng.random() < 0.7:
                    perm = list(best_perm)
                    for _ in range(int(rng.integers(1, 5))):
                        perm = SU.rand_move(rng, perm)
                else:
                    perm = rng.permutation(21).tolist()
                perm, v = full_descent(fo, perm, counts, deadline, max_steps=30)
                if v < best_fast - 1e-12:
                    best_fast = v; best_perm = list(perm)
                    rec = M.order_record(K, best_perm)
                    if rec is not None:
                        queue.write(rec, args.tag + ":ils")
                        if rec["R_phi"] < best_exact["R_phi"] - 1e-15:
                            best_exact = L.compact(rec)
                            counts["improvements"] += 1
                            log("NEW BEST", repr(best_exact["R_phi"]),
                                "R2", repr(best_exact["R2"]), "D", best_exact["D"],
                                "fast", repr(best_fast), "perm", best_perm)
            else:
                # wide descent from kicked best
                perm = list(best_perm)
                for _ in range(int(rng.integers(1, 4))):
                    perm = SU.rand_move(rng, perm)
                o, v = SU.wide_descent(fo, perm, tol=1e-13, max_sweeps=6,
                                       counts=counts)
                oa, va = SU.adj_descent(fo, o, tol=1e-13, max_sweeps=80,
                                        counts=counts)
                if va < best_fast - 1e-12:
                    best_fast = va; best_perm = list(oa)
                    rec = M.order_record(K, best_perm)
                    if rec is not None:
                        queue.write(rec, args.tag + ":wide")
                        if rec["R_phi"] < best_exact["R_phi"] - 1e-15:
                            best_exact = L.compact(rec)
                            counts["improvements"] += 1
                            log("NEW BEST", repr(best_exact["R_phi"]),
                                "R2", repr(best_exact["R2"]), "D", best_exact["D"],
                                "fast", repr(best_fast), "perm", best_perm)
            now = time.time()
            if now - last_ck > 6.0:
                last_ck = now
                st = {"role": args.tag, "seed": args.seed, "tag": args.tag,
                      "best": best_exact, "best_perm": best_perm,
                      "best_fast": best_fast, "counts": counts,
                      "elapsed_sec": round(now - t0, 2),
                      "seconds_budget": args.seconds, "complete": False,
                      "archive": [], "archive_len": 0}
                L.save_json(STATES / f"state_{args.tag}.json", st)
                L.save_json(OUT / f"order_{args.tag}_best.json",
                            {"best": best_exact, "best_perm": best_perm,
                             "best_fast": best_fast, "counts": counts})
            if now - t0 > 15 and int(now - t0) % 30 < 1:
                log("progress", "chains", chains, "order_evals", counts["order_evals"],
                    "best_fast", repr(best_fast), "best_exact", repr(best_exact["R_phi"]))
    finally:
        queue.close()
        st = {"role": args.tag, "seed": args.seed, "tag": args.tag,
              "best": best_exact, "best_perm": best_perm,
              "best_fast": best_fast, "counts": counts,
              "elapsed_sec": round(time.time() - t0, 2),
              "seconds_budget": args.seconds, "complete": True,
              "archive": [], "archive_len": 0}
        L.save_json(STATES / f"state_{args.tag}.json", st)
        L.save_json(OUT / f"order_{args.tag}_best.json",
                    {"best": best_exact, "best_perm": best_perm,
                     "best_fast": best_fast, "counts": counts})
        log("DONE", "best_exact", repr(best_exact["R_phi"]),
            "R2", repr(best_exact["R2"]), "fast", repr(best_fast),
            "evals", counts["order_evals"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
