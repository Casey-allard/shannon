#!/usr/bin/env python3
r"""02b_presweep_p76.py -- budgeted exhaustive small-neighbourhood sweeps of
the Phase76 starting n21 D7633 record:

  * single-entry edits K[i,j] += d (882 candidates)
  * single column scale flips K[:,j] *= a (105)
  * single column shears K[:,j] += a*K[:,k] (2520)

All candidates are screened with the exact incremental codeword-state overlay
(newbad exact), and every hitting candidate is evaluated exactly (RREF,
buildD_fast, stats_from_D) and appended to outputs/queue/presweep.jsonl.
Writes outputs/02b_presweep.json (even on partial completion).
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
import n21_lib as L  # noqa: E402
import p73_lib as P  # noqa: E402
import p74_lib as M  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=280.0)
    ap.add_argument("--seed", type=int, default=76002)
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--tag", default="presweep")
    ap.add_argument("--out", default="02b_presweep.json")
    ap.add_argument("--mode", default="all",
                    choices=["all", "single", "shear", "scale"])
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.seconds
    M.install_fast_buildD()
    rng = np.random.default_rng(args.seed)
    if args.candidate:
        with open(args.candidate) as _f:
            obj = json.load(_f)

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
            raise SystemExit("no K in candidate")
        K = np.array(extract(obj), dtype=np.int64) % 7
        rr0 = L.rref_mod7(K)
        K = rr0[0]
    else:
        K = M.ORDERED_BASELINE.copy()
    base_rec = M.eval_K(K)
    archive = M.Archive(cap=3, maxlen=100)
    archive.add(base_rec)
    best = base_rec
    queue = M.QueueWriter(args.tag)
    cs = P.CodeState(K)
    counts = {"single_tested": 0, "single_feasible": 0, "single_hit": 0,
              "shear_tested": 0, "shear_feasible": 0, "shear_hit": 0,
              "scale_tested": 0, "scale_feasible": 0, "scale_hit": 0,
              "feasible_evals": 0}
    assert cs.bad == 0

    def eval_Kmod(Kmod, src):
        nonlocal best
        rr = L.rref_mod7(Kmod)
        if rr is None:
            return None
        rec = M.eval_from_R(rr[0], rr[1], 0)
        counts["feasible_evals"] += 1
        queue.write(rec, src)
        archive.add(rec)
        if rec["R_phi"] < best["R_phi"] - 1e-15:
            bad = L.hitting_bad(rr[0])
            if bad == 0:
                best = L.compact(rec)
                counts["improved"] = counts.get("improved", 0) + 1
                print(f"[presweep] *** NEW BEST *** {src} Rphi={rec['R_phi']!r} "
                      f"R2={rec['R2']!r} D={rec['D']} K={rec['K']}", flush=True)
        return rec

    try:
        if args.mode in ("all", "single"):
            t = time.time()
            for i in range(7):
                for j in range(21):
                    for d in range(1, 7):
                        if time.time() >= deadline:
                            break
                        counts["single_tested"] += 1
                        ov = M.OverlayFast(cs)
                        tr = ov.trial_single(i, j, d, require_bad0=False)
                        if tr is None:
                            continue
                        if tr["newbad"] == 0:
                            counts["single_hit"] += 1
                            eval_Kmod(tr["Kmod"], f"single[{i},{j},{d}]")
                    if time.time() >= deadline:
                        break
                print(f"[presweep] single row {i} done tested={counts['single_tested']} "
                      f"hit={counts['single_hit']} best={best['R_phi']!r} "
                      f"elapsed={time.time()-t:.1f}s", flush=True)
                if time.time() >= deadline:
                    break
            counts["single_elapsed"] = round(time.time() - t, 2)
        if args.mode in ("all", "scale") and time.time() < deadline:
            t = time.time()
            for j in range(21):
                for a in range(2, 7):
                    if time.time() >= deadline:
                        break
                    counts["scale_tested"] += 1
                    K2 = K.copy()
                    K2[:, j] = (K2[:, j] * a) % 7
                    rr = L.rref_mod7(K2)
                    if rr is None:
                        continue
                    bad = L.hitting_bad(rr[0])
                    if bad == 0:
                        counts["scale_hit"] += 1
                        eval_Kmod(rr[0], f"scale[{j},{a}]")
                if time.time() >= deadline:
                    break
            counts["scale_elapsed"] = round(time.time() - t, 2)
        if args.mode in ("all", "shear") and time.time() < deadline:
            t = time.time()
            for j in range(21):
                for k in range(21):
                    if j == k:
                        continue
                    for a in range(1, 7):
                        if time.time() >= deadline:
                            break
                        counts["shear_tested"] += 1
                        ov = M.OverlayFast(cs)
                        tr = ov.trial_shear(j, k, a, require_bad0=False)
                        if tr is None:
                            continue
                        if tr["newbad"] == 0:
                            counts["shear_hit"] += 1
                            eval_Kmod(tr["Kmod"], f"shear[{j},{k},{a}]")
                    if time.time() >= deadline:
                        break
                print(f"[presweep] shear col {j} done tested={counts['shear_tested']} "
                      f"hit={counts['shear_hit']} best={best['R_phi']!r} "
                      f"elapsed={time.time()-t:.1f}s", flush=True)
                if time.time() >= deadline:
                    break
            counts["shear_elapsed"] = round(time.time() - t, 2)
    finally:
        queue.close()
        full = {
            "single": 882, "scale": 105, "shear": 2520,
        }
        out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
               "mode": args.mode,
               "baseline_R_phi": base_rec["R_phi"],
               "baseline_R2": base_rec["R2"],
               "baseline_D": base_rec["D"],
               "counts": counts,
               "best": best,
               "archive_top": archive.items[:30],
               "all_pass_no_improvement":
                   bool(best["R_phi"] >= base_rec["R_phi"] - 1e-15),
               "complete": {
                   "single": counts["single_tested"] == full["single"],
                   "scale": counts["scale_tested"] == full["scale"],
                   "shear": counts["shear_tested"] == full["shear"],
               },
               "elapsed_sec": round(time.time() - t0, 2)}
        out["tag"] = args.tag
        out["candidate_input"] = args.candidate
        L.save_json(OUT / args.out, out)
        print(f"DONE presweep elapsed={out['elapsed_sec']}s counts={counts} "
              f"best={best['R_phi']!r} R2={best['R2']!r} D={best['D']} "
              f"complete={out['complete']}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
