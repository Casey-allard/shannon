#!/usr/bin/env python3
"""Parallel driver for povm_search.run_one jobs (same output conventions as
run_block_campaign.py)."""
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
import povm_search as ps
ROOT = os.path.dirname(HERE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    with open(args.plan) as fh:
        jobs = json.load(fh)
    outdir = os.path.join(ROOT, "outputs")
    arrdir = os.path.join(outdir, "arrays"); os.makedirs(arrdir, exist_ok=True)
    jsonl = os.path.join(outdir, "runs", "povm_%s.jsonl" % args.tag)
    bestfile = os.path.join(outdir, "runs", "povm_%s_best.json" % args.tag)
    best = {}
    t0 = time.time()
    print("starting %d povm jobs tag=%s workers=%d" % (len(jobs), args.tag, args.workers), flush=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        fut2job = {ex.submit(ps.run_one, dict(j, save_arrays=True)): j for j in jobs}
        with open(jsonl, "a") as fh:
            done = 0
            for fut in cf.as_completed(fut2job):
                job = fut2job[fut]
                try:
                    rec = fut.result()
                except Exception as e:
                    rec = {"job": job, "error": repr(e)}
                    print("ERROR", job, repr(e), flush=True)
                    fh.write(json.dumps(rec) + "\n"); fh.flush(); continue
                arr = rec.pop("arrays", None)
                key = "%d_%s" % (rec["r"], "real" if rec["real"] else "cplx")
                prev = best.get(key, {}).get("best_O", float("inf"))
                rec["is_config_best"] = bool(rec["O_final"] < prev)
                if rec["O_final"] < prev:
                    best[key] = {"best_O": rec["O_final"], "seed": rec["seed"],
                                 "init": rec["init"], "r": rec["r"], "real": rec["real"],
                                 "verify": rec["verify"]}
                    if arr is not None:
                        npz = os.path.join(arrdir, "best_povm_%s.npz" % key)
                        np.savez(npz, A=arr["A"], lam=arr["lam"], r=rec["r"])
                        rec["saved_npz"] = os.path.abspath(npz)
                    with open(bestfile, "w") as bf:
                        json.dump(best, bf, indent=2)
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                done += 1
                print("[%d/%d %.1fs] r=%d %s %s seed=%d O=%.6g%s" % (
                    done, len(jobs), time.time()-t0, rec["r"], "R" if rec["real"] else "C",
                    rec["init"], rec["seed"], rec["O_final"],
                    " *BEST*" if rec["is_config_best"] else ""), flush=True)
    with open(bestfile, "w") as bf:
        json.dump(best, bf, indent=2)
    print("done in %.1fs" % (time.time()-t0), flush=True)


if __name__ == "__main__":
    main()
