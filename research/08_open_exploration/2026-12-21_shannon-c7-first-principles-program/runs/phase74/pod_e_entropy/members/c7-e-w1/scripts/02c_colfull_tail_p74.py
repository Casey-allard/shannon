#!/usr/bin/env python3
r"""02c_colfull_tail_p74.py -- post-phase exhaustive feasible single-column
replacement enumeration for selected low-count columns of the ordered record,
with optional resume from an earlier partial worker's `tested` prefix.

Each worker processes `--cols` in order.  For a column j, the enumeration order
of `search_util.enumerate_feasible_columns(feasible_structure(E[j]))` is
deterministic; `--resume` reads tested counts from earlier state files
(default `colfull1`, `colfull2`) listed as role:col pairs.  Every nonzero
feasible replacement is evaluated exactly (RREF rank7, buildD_fast,
stats_from_D); progress is checkpointed to outputs/states/state_<role>.json and
hits are appended to outputs/queue/<role>.jsonl.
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
STATES = OUT / "states"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402
import p74_lib as M  # noqa: E402


def load_json(p, default=None):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--cols", required=True)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--resume", default=None,
                    help="comma list worker:col[:offset] e.g. colfull1:0")
    args = ap.parse_args()
    M.install_fast_buildD()
    t0 = time.time()
    deadline = t0 + args.seconds
    cols = [int(x) for x in args.cols.split(",") if x.strip()]
    resume = {}
    if args.resume:
        for item in args.resume.split(","):
            parts = item.split(":")
            if len(parts) < 3:
                continue
            w, col, off = parts[0], int(parts[1]), int(parts[2])
            resume[(w, col)] = off
    K = M.ORDERED_BASELINE.copy()
    E = L.near_bad_sets(K)
    baseline_rec = M.eval_K(K)
    archive = M.Archive(cap=3, maxlen=140)
    archive.add(baseline_rec)
    best = baseline_rec
    queue = M.QueueWriter(args.role)
    counts = {"proposals": 0, "feasible_evals": 0, "rankfail": 0}
    state = {"member": "c7-pod-e/p74-w1", "role": args.role,
             "started": time.strftime("%Y-%m-%d %H:%M:%S"),
             "started_epoch": t0, "seconds_budget": args.seconds,
             "colfull": {}, "complete": False}
    last_ck = time.time()

    def save():
        state["counts"] = counts
        state["best"] = best
        state["archive"] = archive.items[:60]
        state["archive_len"] = len(archive.items)
        state["elapsed_sec"] = round(time.time() - t0, 2)
        state["complete"] = bool(time.time() >= deadline)
        tmp = str(STATES / f"state_{args.role}.json") + ".tmp"
        with open(tmp, "w") as f:
            json.dump(state, f)
        import os
        os.replace(tmp, STATES / f"state_{args.role}.json")

    for j in cols:
        if time.time() >= deadline:
            break
        stj = U.feasible_structure(E[j])
        good = np.array(U.enumerate_feasible_columns(stj), dtype=np.int64)
        if len(good) <= 4000:
            okmask = L.bool_ok_column(E[j], good.astype(np.int16))
            assert bool(np.all(okmask)), f"feasible enumeration mismatch col {j}"
        skip = 0
        for (w, col), off in resume.items():
            if col == j:
                skip = max(skip, off)
        state["colfull"][str(j)] = {"feasible": int(len(good)),
                                     "skip_from_previous": int(skip),
                                     "tested": int(skip), "nonzero_eval": 0,
                                     "best_R_phi": None}
        # account for skipped prefix items (already evaluated by previous worker)
        n_skipped_nonzero = 0
        for idx in range(skip):
            if np.any(good[idx]):
                n_skipped_nonzero += 1
        for idx in range(skip, len(good)):
            if time.time() >= deadline:
                break
            v = good[idx]
            state["colfull"][str(j)]["tested"] += 1
            if not np.any(v):
                continue
            K2 = K.copy()
            K2[:, j] = (K2[:, j] + v.astype(np.int64)) % 7
            counts["proposals"] += 1
            rr = L.rref_mod7(K2)
            if rr is None:
                counts["rankfail"] += 1
                continue
            R2, piv2 = rr
            rec = M.eval_from_R(R2, piv2, 0)
            counts["feasible_evals"] += 1
            state["colfull"][str(j)]["nonzero_eval"] += 1
            queue.write(rec, args.role)
            archive.add(rec)
            bj = state["colfull"][str(j)]["best_R_phi"]
            if bj is None or rec["R_phi"] < bj:
                state["colfull"][str(j)]["best_R_phi"] = rec["R_phi"]
            if rec["R_phi"] < best["R_phi"] - 1e-15:
                rr2 = L.rref_mod7(np.array(rec["K"], dtype=np.int64))
                if rr2 is not None and L.hitting_bad(rr2[0]) == 0:
                    best = L.compact(rec)
                    counts["improved"] = counts.get("improved", 0) + 1
                    print(f"[{args.role}] *** NEW BEST *** col{j} Rphi={rec['R_phi']!r} "
                          f"R2={rec['R2']!r} D={rec['D']}", flush=True)
            now = time.time()
            if now - last_ck > 8.0:
                last_ck = now
                save()
        print(f"[{args.role}] column {j} feasible {len(good)} skip {skip} "
              f"tested {state['colfull'][str(j)]['tested']} "
              f"nonzero_eval {state['colfull'][str(j)]['nonzero_eval']} "
              f"best {state['colfull'][str(j)]['best_R_phi']} "
              f"global {best['R_phi']!r} elapsed {time.time()-t0:.1f}s", flush=True)
        save()
    state["colfull_complete"] = all(
        state["colfull"].get(str(j), {}).get("tested", 0) ==
        state["colfull"].get(str(j), {}).get("feasible", -1) for j in cols)
    save()
    queue.close()
    print(f"[{args.role}] DONE elapsed {time.time()-t0:.1f}s complete={state['colfull_complete']} "
          f"counts={counts} best={best['R_phi']!r}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
