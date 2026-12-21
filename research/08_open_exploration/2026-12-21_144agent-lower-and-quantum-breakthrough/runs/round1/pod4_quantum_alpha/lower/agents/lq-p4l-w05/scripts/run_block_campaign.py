#!/usr/bin/env python3
"""run_block_campaign.py -- parallel driver for block_search.run_one jobs.

Reads a plan JSON (list of job dicts), executes them on a process pool
(default 8 CPU workers), writes one JSONL record per completed job and saves
the best Q,lam arrays per (r,K,real,init-kind-group) configuration into
outputs/arrays/.
"""
from __future__ import annotations
import argparse
import concurrent.futures as cf
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import block_search as bs

ROOT = os.path.dirname(HERE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--timeout", type=float, default=None)
    args = ap.parse_args()
    with open(args.plan) as fh:
        jobs = json.load(fh)
    outdir = os.path.join(ROOT, "outputs")
    arrdir = os.path.join(outdir, "arrays")
    os.makedirs(arrdir, exist_ok=True)
    jsonl = os.path.join(outdir, "runs", "block_%s.jsonl" % args.tag)
    os.makedirs(os.path.dirname(jsonl), exist_ok=True)
    best = {}
    bestfile = os.path.join(outdir, "runs", "block_%s_best.json" % args.tag)
    t0 = time.time()
    done = 0
    print("starting %d jobs tag=%s workers=%d" % (len(jobs), args.tag, args.workers), flush=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        fut2job = {ex.submit(bs.run_one, dict(j, save_arrays=True)): j for j in jobs}
        with open(jsonl, "a") as fh:
            for fut in cf.as_completed(fut2job, timeout=args.timeout):
                job = fut2job[fut]
                try:
                    rec = fut.result()
                except Exception as e:
                    rec = {"job": job, "error": repr(e)}
                    print("ERROR", job, repr(e), flush=True)
                    fh.write(json.dumps(rec) + "\n"); fh.flush()
                    continue
                arr = rec.pop("arrays", None)
                key = "%d_%d_%s" % (rec["r"], rec["K"], "real" if rec["real"] else "cplx")
                prev = best.get(key, {}).get("best_Fo", float("inf"))
                rec["is_config_best"] = bool(rec["best_Fo"] < prev)
                if rec["best_Fo"] < prev:
                    best[key] = {"best_Fo": rec["best_Fo"], "seed": rec["seed"],
                                 "init": rec["init"], "r": rec["r"], "K": rec["K"],
                                 "real": rec["real"], "verify": rec.get("verify")}
                    if arr is not None:
                        npz = os.path.join(arrdir, "best_block_%s.npz" % key)
                        np.savez(npz, Q=arr["Q"], lam=arr["lam"], r=rec["r"],
                                 K=rec["K"], real=rec["real"])
                        rec["saved_npz"] = os.path.abspath(npz)
                    with open(bestfile, "w") as bf:
                        json.dump(best, bf, indent=2)
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                done += 1
                print("[%d/%d %.1fs] r=%d K=%d %s %s seed=%d Fo=%.6g%s" % (
                    done, len(jobs), time.time() - t0, rec["r"], rec["K"],
                    "R" if rec["real"] else "C", rec["init"], rec["seed"],
                    rec["best_Fo"], " *BEST*" if rec["is_config_best"] else ""), flush=True)
    with open(bestfile, "w") as bf:
        json.dump(best, bf, indent=2)
    print("done in %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
