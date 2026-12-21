#!/usr/bin/env python3
"""Parallel driver for r2_polish jobs. Saves best A,lam per group to
outputs/arrays/, raw records to outputs/runs/r2_polish_<tag>.jsonl, and best
records to outputs/runs/r2_polish_<tag>_best.json. No povm_code manifest is
written unless residuals <1e-12."""
from __future__ import annotations
import argparse
import concurrent.futures as cf
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import r2_polish as rp

OUT = os.path.join(ROOT, "outputs")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    with open(args.plan) as fh:
        jobs = json.load(fh)
    arrdir = os.path.join(OUT, "arrays"); os.makedirs(arrdir, exist_ok=True)
    jsonl = os.path.join(OUT, "runs", "r2_polish_%s.jsonl" % args.tag)
    bestfile = os.path.join(OUT, "runs", "r2_polish_%s_best.json" % args.tag)
    best = {}
    t0 = time.time()
    print("starting %d polish jobs tag=%s workers=%d" % (len(jobs), args.tag, args.workers), flush=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        fut2job = {ex.submit(rp.run_job, j): j for j in jobs}
        done = 0
        with open(jsonl, "a") as fh:
            for fut in cf.as_completed(fut2job):
                job = fut2job[fut]
                try:
                    rec = fut.result()
                except Exception as e:
                    import traceback
                    rec = {"job": job, "error": repr(e), "trace": traceback.format_exc()}
                    print("ERROR", job.get("name"), repr(e), flush=True)
                    fh.write(json.dumps(rec) + "\n"); fh.flush(); continue
                arr = rec.pop("arrays", None)
                alert = rec.pop("ALERT_feasible", False)
                if alert:
                    print("!!! FEASIBLE CANDIDATE !!!", rec["name"], rec["verify"], flush=True)
                    npz_alert = os.path.join(OUT, "candidates", "ALERT_%s.npz" % rec["name"])
                    os.makedirs(os.path.dirname(npz_alert), exist_ok=True)
                    np.savez(npz_alert, rho=rec.pop("rho"), betas=rec.pop("betas"),
                             A=arr["A"] if arr is not None else None, lam=arr["lam"] if arr is not None else None)
                key = "%d_%s" % (rec["r"], "real" if rec["real"] else "cplx")
                group = key + "_" + rec["name"].split("__")[0]
                prev = best.get(group, {}).get("O_final", float("inf"))
                rec["is_group_best"] = bool(rec["O_final"] < prev)
                if rec["O_final"] < prev:
                    best[group] = {"name": rec["name"], "r": rec["r"], "real": rec["real"],
                                   "O_final": rec["O_final"], "seed": rec["seed"],
                                   "init": rec["init"], "noise": rec["noise"],
                                   "source": rec["source"], "verify": rec["verify"]}
                    if arr is not None:
                        npz = os.path.join(arrdir, "r2_best_%s.npz" % group)
                        np.savez(npz, A=arr["A"], lam=arr["lam"], r=rec["r"])
                        rec["saved_npz"] = os.path.abspath(npz)
                    with open(bestfile, "w") as bf:
                        json.dump(best, bf, indent=2)
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                done += 1
                print("[%d/%d %.1fs] %s r=%d %s O0=%.6g O=%.6g res=%.4g nit=%d nfev=%d%s" % (
                    done, len(jobs), time.time()-t0, rec["name"], rec["r"],
                    "R" if rec["real"] else "C", rec["O0_packed"], rec["O_final"],
                    rec["verify"]["residual_metric"], rec["nit"], rec["nfev"],
                    " *BEST*" if rec["is_group_best"] else ""), flush=True)
    with open(bestfile, "w") as bf:
        json.dump(best, bf, indent=2)
    print("done in %.1fs" % (time.time()-t0), flush=True)


if __name__ == "__main__":
    main()
